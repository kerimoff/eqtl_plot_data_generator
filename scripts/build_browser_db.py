#!/usr/bin/env python3
"""Build the browser-ready data.sqlite from existing plotgen QTS*.sqlite outputs.

Two steps:
  1. For every dataset_id, pick the newest QTS*.sqlite (by file mtime) that contains it and
     write one enriched parquet per dataset to a cache. Cached datasets are reused when the
     source file, its metadata row and the enrichment logic are unchanged.
  2. Assemble all chosen datasets into <output-root>/<run-name>/data.sqlite with the indexes
     the browser uses, plus report.txt, manifest.tsv and a copy of the metadata files used.
  3. Put each dataset's plot file (<dataset_id>.sqlite, from the same run directory as the
     chosen QTS file) into <output-root>/<run-name>/plot_data/, hard-linked by default, so the
     build directory is everything the browser host needs. Datasets without a plot file are
     left out of the build.

Columns added or replaced compared to the pipeline's credible_set_table
(see the browser's DATA_PIPELINE.md):

  study_label    from dataset metadata (e.g. GTEx_v10 instead of stale GTEx)
  dataset_label  tissue_label, or tissue_label:condition_label for non-naive conditions
  sample_group   from dataset metadata
  OTAR_studyId   Open Targets studyId
  studyLocusId   Open Targets credible set id (md5), used in platform URLs

ID formulas follow gentropy (opentargets/gentropy @62b874e):
  datasource/eqtl_catalogue/finemapping.py, common/spark.py::clean_strings_from_symbols,
  dataset/dataset.py::generate_identifier.

Standalone tool: not part of the Nextflow pipeline.
"""

import argparse
import datetime
import fnmatch
import json
import os
import shutil
import sqlite3
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import duckdb

# Bump when the enrichment logic changes: invalidates every cached dataset parquet.
CACHE_FORMAT_VERSION = 2

# Columns of credible_set_table as written by bin/generate_credible_set_db.py (minus id)
BASE_COLUMNS = (
    ("study_id", "VARCHAR"),
    ("study_label", "VARCHAR"),
    ("dataset_id", "VARCHAR"),
    ("molecular_trait_id", "VARCHAR"),
    ("gene_id", "VARCHAR"),
    ("gene_name", "VARCHAR"),
    ("variant", "VARCHAR"),
    ("rsid", "VARCHAR"),
    ("quantification_method", "VARCHAR"),
    ("credible_set", "VARCHAR"),
    ("credible_set_size", "BIGINT"),
    ("pip", "DOUBLE"),
    ("pvalue", "DOUBLE"),
    ("beta", "DOUBLE"),
    ("se", "DOUBLE"),
    ("dataset_label", "VARCHAR"),
    ("plot_variant", "VARCHAR"),
)
ENRICHMENT_COLUMNS = ("sample_group", "OTAR_studyId", "studyLocusId")
OUTPUT_COLUMNS = tuple(name for name, _ in BASE_COLUMNS) + ENRICHMENT_COLUMNS
METADATA_COLUMNS = ("study_id", "dataset_id", "study_label", "sample_group", "tissue_label", "condition_label",
                    "quant_method", "dataset_label")

# Expressions are written against column names of credible_set_table / dataset metadata,
# so they can be reused when this logic moves into the pipeline.
DATASET_LABEL_SQL = """
    CASE WHEN condition_label IS NULL OR condition_label IN ('', 'naive')
         THEN tissue_label
         ELSE tissue_label || ':' || condition_label
    END
"""
# gentropy clean_strings_from_symbols(concat_ws('_', ...)): lower-case, then replace every
# run of characters outside [a-z0-9-_] with a single '_' ('-' is kept, '+', '.', ':' are not).
# Open Targets names some projects differently from the eQTL Catalogue study_label; the
# studyId is built from the Open Targets name (checked against the platform API, 2026-10-06:
# e.g. gtex-v10_ge_artery_tibial_ensg00000242086).
OT_STUDY_LABEL_OVERRIDES = {"GTEx_v10": "GTEx-v10"}
OT_STUDY_LABEL_SQL = (
    "CASE study_label "
    + " ".join(f"WHEN '{label}' THEN '{ot_label}'" for label, ot_label in OT_STUDY_LABEL_OVERRIDES.items())
    + " ELSE study_label END"
)
OTAR_STUDY_ID_SQL = f"""
    regexp_replace(
        lower(concat_ws('_', {OT_STUDY_LABEL_SQL}, quantification_method, sample_group, molecular_trait_id)),
        '[^a-z0-9_-]+', '_', 'g'
    )
"""
# gentropy generate_identifier(["studyId", "variantId", "finemappingMethod"]):
# md5 of the plain concatenation, NULL -> 'None'; variantId is the lead variant without 'chr'.
STUDY_LOCUS_ID_SQL = """
    md5(
        coalesce(OTAR_studyId, 'None')
        || coalesce(replace(plot_variant, 'chr', ''), 'None')
        || 'SuSie'
    )
"""

SQLITE_INDEXES = (
    "CREATE INDEX idx_molecular_trait_id ON credible_set_table(molecular_trait_id);",
    "CREATE INDEX idx_gene_name ON credible_set_table(gene_name);",
    "CREATE INDEX idx_credible_set ON credible_set_table(credible_set);",
    "CREATE INDEX idx_variant ON credible_set_table(variant);",
    "CREATE INDEX idx_rsid ON credible_set_table(rsid);",
    "CREATE INDEX idx_dataset ON credible_set_table(study_label);",
    "CREATE INDEX idx_for_plotting ON credible_set_table(dataset_id, gene_id, molecular_trait_id, variant);",
    "CREATE INDEX idx_study_locus_id ON credible_set_table(studyLocusId);",
)

NOT_NULL_COLUMNS = ("study_label", "dataset_label", "sample_group", "plot_variant", "OTAR_studyId", "studyLocusId")


class ValidationError(Exception):
    pass


def log(message: str) -> None:
    now = datetime.datetime.now().strftime("%H:%M:%S")
    print(f"[{now}] {message}", file=sys.stderr, flush=True)


def sql_str(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def format_mtime(mtime_ns: int) -> str:
    return datetime.datetime.fromtimestamp(mtime_ns / 1e9).strftime("%Y-%m-%d %H:%M:%S")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dirs", nargs="+", default=[],
                        help="Directories searched recursively for QTS*.sqlite files.")
    parser.add_argument("--exclude", nargs="+", default=[], metavar="PATTERN",
                        help="Skip input sqlite files whose full path matches a shell pattern, "
                             "e.g. '*/INTERVAL*' ('*' also matches '/').")
    parser.add_argument("--input-list",
                        help="Text file with one QTS sqlite path per line.")
    parser.add_argument("--dataset-metadata", required=True, nargs="+",
                        help="One or more dataset_metadata TSVs (local paths or http(s) URLs), e.g. "
                             "eQTL-Catalogue-resources/data_tables/dataset_metadata_r8.tsv and "
                             "dataset_metadata_upcoming.tsv")
    parser.add_argument("--output-root", required=True,
                        help="Each build is written to <output-root>/<run-name>/ (data.sqlite, report.txt, "
                             "manifest.tsv).")
    parser.add_argument("--run-name",
                        help="Name of the build directory (default: current date and time, e.g. 2026-10-05_14-30-00).")
    parser.add_argument("--cache-dir",
                        help="Per-dataset parquet cache (default: <output-root>/parquet_cache).")
    parser.add_argument("--overwrite", action="store_true", help="Replace the build directory if it exists.")
    parser.add_argument("--drop-missing-datasets", action="store_true",
                        help="Leave out datasets whose dataset_id is not in the metadata instead of failing.")
    parser.add_argument("--plot-files", choices=("hardlink", "symlink", "copy", "none"), default="hardlink",
                        help="How per-dataset plot sqlites are put into <run-name>/plot_data/ (default: hardlink; "
                             "uses no extra space and copies of the build directory contain real files).")
    parser.add_argument("--threads", type=int, help="DuckDB threads.")
    parser.add_argument("--memory-limit", help="DuckDB memory limit, e.g. 32GB.")
    args = parser.parse_args(argv)
    if not args.input_dirs and not args.input_list:
        parser.error("give --input-dirs and/or --input-list")
    return args


# ---------------------------------------------------------------- inputs

def collect_input_paths(input_dirs: Sequence[str], input_list: Optional[str],
                        exclude: Sequence[str] = ()) -> Tuple[List[Path], List[Path]]:
    """Returns the input files to use and the files skipped by the exclude patterns."""
    paths: List[Path] = []
    for directory in input_dirs:
        directory_path = Path(directory)
        if not directory_path.is_dir():
            raise ValidationError(f"Input directory does not exist: {directory_path}")
        found = sorted(p for p in directory_path.rglob("QTS*.sqlite") if p.is_file())
        if not found:
            raise ValidationError(f"No QTS*.sqlite files under: {directory_path}")
        paths.extend(found)
    if input_list:
        with open(input_list, encoding="utf-8") as handle:
            for line in handle:
                if line.strip():
                    paths.append(Path(line.strip()))

    unique_paths: List[Path] = []
    excluded: List[Path] = []
    seen = set()
    for path in paths:
        resolved = path.resolve()
        if not resolved.is_file():
            raise ValidationError(f"Input sqlite does not exist: {resolved}")
        if resolved in seen:
            continue
        seen.add(resolved)
        if any(fnmatch.fnmatch(str(resolved), pattern) for pattern in exclude):
            excluded.append(resolved)
        else:
            unique_paths.append(resolved)
    if not unique_paths:
        raise ValidationError("No input sqlite files left after --exclude")
    return unique_paths, excluded


def scan_qts_file(path: Path) -> List[dict]:
    """Per-dataset summary of one QTS sqlite."""
    conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    try:
        rows = conn.execute(
            """
            SELECT dataset_id, study_id, quantification_method, study_label, dataset_label, count(*)
            FROM credible_set_table GROUP BY 1, 2, 3, 4, 5;
            """
        ).fetchall()
    finally:
        conn.close()
    datasets: Dict[str, dict] = {}
    for dataset_id, study_id, quant_method, study_label, dataset_label, n_rows in rows:
        if dataset_id in datasets:
            raise ValidationError(
                f"{path}: dataset {dataset_id} has more than one study_id/quantification_method/label combination"
            )
        datasets[dataset_id] = {
            "dataset_id": dataset_id, "study_id": study_id, "quantification_method": quant_method,
            "study_label": study_label, "dataset_label": dataset_label, "n_rows": n_rows,
        }
    return list(datasets.values())


def load_inventory(cache_dir: Path, input_paths: Sequence[Path]) -> List[dict]:
    """Per (file, dataset) summaries. Results are cached by file path, size and mtime."""
    inventory_path = cache_dir / "inventory.json"
    cached = {}
    if inventory_path.is_file():
        cached = json.loads(inventory_path.read_text(encoding="utf-8"))

    entries = []
    updated = {}
    for number, path in enumerate(input_paths, start=1):
        stat = path.stat()
        previous = cached.get(str(path))
        if previous and previous["mtime_ns"] == stat.st_mtime_ns and previous["size"] == stat.st_size:
            datasets = previous["datasets"]
        else:
            log(f"Scanning {number}/{len(input_paths)}: {path}")
            datasets = scan_qts_file(path)
        updated[str(path)] = {"mtime_ns": stat.st_mtime_ns, "size": stat.st_size, "datasets": datasets}
        for dataset in datasets:
            entries.append({**dataset, "source": str(path), "mtime_ns": stat.st_mtime_ns, "size": stat.st_size})

    cached.update(updated)
    tmp_path = inventory_path.with_suffix(".json.tmp")
    tmp_path.write_text(json.dumps(cached, indent=1), encoding="utf-8")
    os.replace(tmp_path, inventory_path)
    return entries


def select_latest(entries: Sequence[dict]) -> Tuple[Dict[str, dict], Dict[str, List[dict]], List[str]]:
    """Newest file wins per dataset_id. Returns chosen entries, the copies not used, and warnings."""
    by_dataset: Dict[str, List[dict]] = defaultdict(list)
    for entry in entries:
        by_dataset[entry["dataset_id"]].append(entry)

    chosen, skipped, warnings = {}, {}, []
    for dataset_id, copies in sorted(by_dataset.items()):
        copies = sorted(copies, key=lambda e: (e["mtime_ns"], e["source"]), reverse=True)
        chosen[dataset_id] = copies[0]
        if len(copies) == 1:
            continue
        skipped[dataset_id] = copies[1:]
        if copies[0]["mtime_ns"] == copies[1]["mtime_ns"]:
            warnings.append(f"{dataset_id}: several copies with the same mtime, using {copies[0]['source']}")
        largest_older = max(c["n_rows"] for c in copies[1:])
        if copies[0]["n_rows"] < largest_older:
            warnings.append(
                f"{dataset_id}: newest copy {copies[0]['source']} has {copies[0]['n_rows']} rows, "
                f"an older copy has {largest_older} (incomplete rerun?)"
            )
    return chosen, skipped, warnings


def find_plot_files(chosen: Dict[str, dict]) -> Tuple[Dict[str, Path], List[str]]:
    """Plot sqlite per dataset, taken from the run that produced the chosen QTS file.

    The pipeline publishes <outdir>/<study_id>/<study_id>.sqlite and
    <outdir>/<dataset_id>_<qtl_group>_<quant_method>/<dataset_id>.sqlite.
    """
    plot_files, missing = {}, []
    for dataset_id, entry in sorted(chosen.items()):
        run_dir = Path(entry["source"]).parent.parent
        candidates = sorted(p for p in run_dir.glob(f"{dataset_id}_*/{dataset_id}.sqlite") if p.is_file())
        if len(candidates) > 1:
            raise ValidationError(f"{dataset_id}: several plot files in {run_dir}: {[str(c) for c in candidates]}")
        if candidates:
            plot_files[dataset_id] = candidates[0]
        else:
            missing.append(dataset_id)
    return plot_files, missing


def place_plot_files(plot_files: Dict[str, Path], target_dir: Path, mode: str) -> None:
    target_dir.mkdir()
    for number, (dataset_id, source) in enumerate(sorted(plot_files.items()), start=1):
        target = target_dir / f"{dataset_id}.sqlite"
        if mode == "hardlink":
            try:
                os.link(source, target)
            except OSError as error:
                raise ValidationError(
                    f"Cannot hard-link {source} into {target_dir} ({error}). "
                    "Use --plot-files symlink or --plot-files copy."
                )
        elif mode == "symlink":
            target.symlink_to(source)
        else:
            if number % 50 == 1:
                log(f"Copying plot files {number}/{len(plot_files)}")
            shutil.copy2(source, target)


# ---------------------------------------------------------------- metadata

def fetch_metadata(locations: Sequence[str], download_dir: Path) -> List[str]:
    local_paths = []
    for number, location in enumerate(locations):
        if not location.startswith(("http://", "https://")):
            if not Path(location).is_file():
                raise ValidationError(f"Dataset metadata file does not exist: {location}")
            local_paths.append(location)
            continue
        local_path = download_dir / f"dataset_metadata_{number}.tsv"
        log(f"Downloading dataset metadata from {location}")
        urllib.request.urlretrieve(location, local_path)
        local_paths.append(str(local_path))
    return local_paths


def load_metadata(con: duckdb.DuckDBPyConnection, metadata_paths: Sequence[str]) -> Dict[str, dict]:
    # The same dataset may appear in several metadata files (e.g. r8 and upcoming); that is fine
    # as long as the columns used here agree, otherwise it is reported as a conflict below.
    con.execute(
        f"""
        CREATE OR REPLACE TABLE meta AS
        SELECT DISTINCT
            study_id, dataset_id, study_label, sample_group, tissue_label, condition_label, quant_method,
            {DATASET_LABEL_SQL} AS dataset_label
        FROM read_csv(?, delim = '\t', header = true, all_varchar = true, union_by_name = true);
        """,
        [list(metadata_paths)],
    )
    conflicting = con.execute(
        "SELECT dataset_id FROM meta GROUP BY dataset_id HAVING count(*) > 1 ORDER BY 1;"
    ).fetchall()
    if conflicting:
        raise ValidationError(f"dataset_id with conflicting metadata: {[row[0] for row in conflicting]}")
    rows = con.execute(f"SELECT {', '.join(METADATA_COLUMNS)} FROM meta;").fetchall()
    return {row[1]: dict(zip(METADATA_COLUMNS, row)) for row in rows}


def check_against_metadata(chosen: Dict[str, dict], meta: Dict[str, dict], drop_missing: bool) -> List[str]:
    missing = sorted(d for d in chosen if d not in meta)
    if missing:
        listing = ", ".join(f"{d} ({chosen[d]['source']})" for d in missing)
        if not drop_missing:
            raise ValidationError(
                f"dataset_id not found in metadata: {listing}. "
                "Use an up-to-date metadata TSV or pass --drop-missing-datasets."
            )
        log(f"WARNING: leaving out datasets missing from metadata: {listing}")
        for dataset_id in missing:
            del chosen[dataset_id]

    conflicts = []
    for dataset_id, entry in chosen.items():
        row = meta[dataset_id]
        if entry["study_id"] != row["study_id"] or entry["quantification_method"] != row["quant_method"]:
            conflicts.append(
                f"  {dataset_id}: study_id {entry['study_id']} vs {row['study_id']}, "
                f"quant_method {entry['quantification_method']} vs {row['quant_method']} ({entry['source']})"
            )
    if conflicts:
        raise ValidationError("Input disagrees with metadata:\n" + "\n".join(conflicts))
    return [f"  {d}" for d in missing]


# ---------------------------------------------------------------- step 1: per-dataset parquet cache

def enriched_select(source_relation: str, dataset_id: str) -> str:
    return f"""
        WITH joined AS (
            SELECT src.* EXCLUDE (study_label, dataset_label),
                   meta.study_label, meta.dataset_label, meta.sample_group
            FROM {source_relation} AS src JOIN meta USING (dataset_id)
            WHERE src.dataset_id = {sql_str(dataset_id)}
        ), with_study_id AS (
            SELECT *, {OTAR_STUDY_ID_SQL} AS OTAR_studyId FROM joined
        )
        SELECT {", ".join(OUTPUT_COLUMNS[:-1])}, {STUDY_LOCUS_ID_SQL} AS studyLocusId
        FROM with_study_id
    """


def cache_key(entry: dict, meta_row: dict) -> dict:
    return {
        "format_version": CACHE_FORMAT_VERSION,
        "source": entry["source"],
        "source_mtime_ns": entry["mtime_ns"],
        "source_size": entry["size"],
        "metadata": meta_row,
    }


def update_cache(con: duckdb.DuckDBPyConnection, cache_dir: Path, chosen: Dict[str, dict],
                 meta: Dict[str, dict]) -> Dict[str, dict]:
    """Write <cache_dir>/datasets/<dataset_id>.parquet where needed. Returns cache info per dataset."""
    datasets_dir = cache_dir / "datasets"
    datasets_dir.mkdir(parents=True, exist_ok=True)

    info: Dict[str, dict] = {}
    pending: Dict[str, List[str]] = defaultdict(list)
    for dataset_id, entry in chosen.items():
        key = cache_key(entry, meta[dataset_id])
        info_path = datasets_dir / f"{dataset_id}.json"
        if info_path.is_file() and (datasets_dir / f"{dataset_id}.parquet").is_file():
            cached_info = json.loads(info_path.read_text(encoding="utf-8"))
            if cached_info.get("key") == key:
                info[dataset_id] = {**cached_info, "rebuilt": False}
                continue
        pending[entry["source"]].append(dataset_id)

    n_pending = sum(len(d) for d in pending.values())
    log(f"{len(chosen) - n_pending} datasets reused from cache, {n_pending} to (re)build "
        f"from {len(pending)} files")

    casted = ", ".join(f"CAST({name} AS {dtype}) AS {name}" for name, dtype in BASE_COLUMNS)
    for number, (source, dataset_ids) in enumerate(sorted(pending.items()), start=1):
        log(f"Reading {number}/{len(pending)}: {source} ({len(dataset_ids)} datasets)")
        # Exact duplicate rows inside a file are written once
        con.execute(
            f"""
            CREATE OR REPLACE TABLE src AS
            SELECT DISTINCT {casted}
            FROM sqlite_scan({sql_str(source)}, 'credible_set_table')
            WHERE list_contains(?, dataset_id);
            """,
            [dataset_ids],
        )
        for dataset_id in sorted(dataset_ids):
            parquet_path = datasets_dir / f"{dataset_id}.parquet"
            tmp_path = datasets_dir / f"{dataset_id}.parquet.tmp"
            con.execute(
                f"COPY ({enriched_select('src', dataset_id)}) TO {sql_str(str(tmp_path))} "
                "(FORMAT parquet, COMPRESSION zstd);"
            )
            n_rows = con.execute(f"SELECT count(*) FROM read_parquet({sql_str(str(tmp_path))});").fetchone()[0]
            os.replace(tmp_path, parquet_path)
            dataset_info = {"key": cache_key(chosen[dataset_id], meta[dataset_id]), "n_rows": n_rows}
            (datasets_dir / f"{dataset_id}.json").write_text(json.dumps(dataset_info, indent=1), encoding="utf-8")
            info[dataset_id] = {**dataset_info, "rebuilt": True}
        con.execute("DROP TABLE src;")
    return info


# ---------------------------------------------------------------- step 2: assemble data.sqlite

def validate_final(con: duckdb.DuckDBPyConnection) -> List[str]:
    """Raise on hard failures, return warnings."""
    errors = []
    null_counts = con.execute(
        "SELECT " + ", ".join(f"count(*) FILTER (WHERE {c} IS NULL)" for c in NOT_NULL_COLUMNS) + " FROM final;"
    ).fetchone()
    for column, n_null in zip(NOT_NULL_COLUMNS, null_counts):
        if n_null:
            errors.append(f"{n_null} rows with NULL {column}")

    inconsistent = con.execute(
        """
        SELECT dataset_id, credible_set FROM final GROUP BY 1, 2
        HAVING count(DISTINCT plot_variant) > 1 OR count(DISTINCT studyLocusId) > 1
        ORDER BY 1, 2;
        """
    ).fetchall()
    if inconsistent:
        examples = ", ".join(f"{d}/{cs}" for d, cs in inconsistent[:10])
        errors.append(
            f"{len(inconsistent)} credible sets with more than one plot_variant/studyLocusId (e.g. {examples})"
        )

    shared_ids = con.execute(
        """
        SELECT studyLocusId FROM final GROUP BY 1
        HAVING count(DISTINCT (dataset_id, credible_set)) > 1 LIMIT 10;
        """
    ).fetchall()
    if shared_ids:
        errors.append(f"studyLocusId shared by several credible sets: {[row[0] for row in shared_ids]}")

    if errors:
        raise ValidationError("Validation failed:\n  " + "\n  ".join(errors))

    warnings = []
    # One row per rsid of a variant is expected (as in SuSiE output), so rsid is part of the key.
    near_duplicates = con.execute(
        """
        SELECT count(*), sum(n) FROM (
            SELECT count(*) AS n FROM final
            GROUP BY dataset_id, molecular_trait_id, credible_set, variant, rsid HAVING count(*) > 1
        );
        """
    ).fetchone()
    if near_duplicates[0]:
        warnings.append(
            f"{near_duplicates[0]} (dataset_id, molecular_trait_id, credible_set, variant, rsid) keys appear in "
            f"{near_duplicates[1]} rows that differ in other columns"
        )
    return warnings


def write_sqlite(con: duckdb.DuckDBPyConnection, output_path: Path, sqlite_tmp_dir: Path) -> int:
    log(f"Writing {output_path}")
    sqlite_types = {"VARCHAR": "TEXT", "BIGINT": "INTEGER", "DOUBLE": "FLOAT"}
    column_defs = ",\n".join(
        [f"{name} {sqlite_types[dtype]}" for name, dtype in BASE_COLUMNS]
        + [f"{name} TEXT" for name in ENRICHMENT_COLUMNS]
    )
    # Create the table with sqlite3 so the declared schema is exactly the one the browser expects
    conn = sqlite3.connect(output_path)
    conn.execute(f"CREATE TABLE credible_set_table (\nid INTEGER PRIMARY KEY NOT NULL,\n{column_defs}\n);")
    conn.commit()
    conn.close()

    columns = ", ".join(OUTPUT_COLUMNS)
    con.execute(f"ATTACH {sql_str(str(output_path))} AS out_db (TYPE SQLITE);")
    con.execute(
        f"""
        INSERT INTO out_db.credible_set_table (id, {columns})
        SELECT row_number() OVER (ORDER BY dataset_id, credible_set, molecular_trait_id, variant, rsid), {columns}
        FROM final;
        """
    )
    con.execute("DETACH out_db;")

    os.environ["SQLITE_TMPDIR"] = str(sqlite_tmp_dir)
    conn = sqlite3.connect(output_path)
    for statement in SQLITE_INDEXES:
        log(statement)
        conn.execute(statement)
    conn.execute("ANALYZE;")
    conn.commit()
    n_rows = conn.execute("SELECT count(*) FROM credible_set_table;").fetchone()[0]
    conn.close()
    return n_rows


def write_manifest(path: Path, chosen: Dict[str, dict], skipped: Dict[str, List[dict]],
                   cache_info: Dict[str, dict], plot_files: Dict[str, Path]) -> None:
    lines = ["dataset_id\tstudy_id\tquantification_method\tsource_rows\toutput_rows\tsource\tsource_mtime"
             "\tfrom_cache\tplot_file\tolder_copies_not_used"]
    for dataset_id, entry in sorted(chosen.items()):
        older = ";".join(f"{c['source']} ({format_mtime(c['mtime_ns'])})" for c in skipped.get(dataset_id, []))
        lines.append("\t".join(str(v) for v in (
            dataset_id, entry["study_id"], entry["quantification_method"], entry["n_rows"],
            cache_info[dataset_id]["n_rows"], entry["source"], format_mtime(entry["mtime_ns"]),
            "no" if cache_info[dataset_id]["rebuilt"] else "yes", plot_files.get(dataset_id, ""), older,
        )))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_report(con: duckdb.DuckDBPyConnection, path: Path, args: argparse.Namespace, input_paths: Sequence[Path],
                 chosen: Dict[str, dict], skipped: Dict[str, List[dict]], meta: Dict[str, dict],
                 cache_info: Dict[str, dict], dropped: Sequence[str], warnings: Sequence[str], n_written: int,
                 plot_files: Dict[str, Path], missing_plots: Sequence[str], excluded_paths: Sequence[Path]) -> None:
    n_source_rows = sum(e["n_rows"] for e in chosen.values())
    n_rebuilt = sum(1 for i in cache_info.values() if i["rebuilt"])
    label_changes = [
        f"  {d}: {e['study_label']} -> {meta[d]['study_label']} | {e['dataset_label']} -> {meta[d]['dataset_label']}"
        for d, e in sorted(chosen.items())
        if e["study_label"] != meta[d]["study_label"] or e["dataset_label"] != meta[d]["dataset_label"]
    ]
    per_quant = con.execute(
        "SELECT study_label, quantification_method, count(DISTINCT dataset_id), count(*) "
        "FROM final GROUP BY ALL ORDER BY ALL;"
    ).fetchall()
    examples = con.execute(
        "SELECT dataset_id, credible_set, OTAR_studyId, plot_variant, studyLocusId "
        "FROM final USING SAMPLE 5 ROWS;"
    ).fetchall()

    lines = [
        "build_browser_db report",
        f"Generated: {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"Command: {' '.join(sys.argv)}",
        f"Dataset metadata: {' '.join(args.dataset_metadata)}",
        "",
        f"Input files: {len(input_paths)} ({len(excluded_paths)} excluded by --exclude {' '.join(args.exclude)})",
        f"Datasets: {len(chosen)} ({n_rebuilt} rebuilt, {len(chosen) - n_rebuilt} from cache)",
        f"Rows in chosen sources: {n_source_rows}",
        f"Rows written: {n_written} (exact duplicate rows removed: {n_source_rows - n_written})",
        f"Plot files in plot_data/ ({args.plot_files}): {len(plot_files)}, "
        f"{sum(p.stat().st_size for p in plot_files.values()) / 1e9:.1f} GB",
        "",
        "Warnings:",
        *([f"  {w}" for w in warnings] or ["  none"]),
        "",
        "Datasets found in several files (newest file used):",
        *([f"  {d}: used {chosen[d]['source']} ({format_mtime(chosen[d]['mtime_ns'])}); not used: "
           + "; ".join(f"{c['source']} ({format_mtime(c['mtime_ns'])})" for c in copies)
           for d, copies in sorted(skipped.items())] or ["  none"]),
        "",
        "Input files excluded:",
        *([f"  {p}" for p in excluded_paths] or ["  none"]),
        "",
        "Datasets left out (not in metadata):",
        *(dropped or ["  none"]),
        "",
        "Datasets left out (no plot file):",
        *([f"  {d}" for d in missing_plots] or ["  none"]),
        "",
        "Rows per study and quantification method (study_label, quant_method, datasets, rows):",
        *["  " + "\t".join(str(v) for v in row) for row in per_quant],
        "",
        "Label changes (dataset_id: study_label old -> new | dataset_label old -> new):",
        *(label_changes or ["  none"]),
        "",
        "Example Open Targets links:",
        *[f"  {d} {cs} {study} {variant}\n    https://platform.opentargets.org/credible-set/{slid}"
          for d, cs, study, variant, slid in examples],
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- main

def build(args: argparse.Namespace) -> Path:
    output_root = Path(args.output_root).resolve()
    run_name = args.run_name or datetime.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    output_dir = output_root / run_name
    if output_dir.exists() and not args.overwrite:
        raise ValidationError(f"Build directory exists (use --overwrite): {output_dir}")
    cache_dir = Path(args.cache_dir).resolve() if args.cache_dir else output_root / "parquet_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    # Everything is built in <run-name>.partial and renamed when complete
    partial_dir = output_root / f"{run_name}.partial"
    if partial_dir.exists():
        shutil.rmtree(partial_dir)
    work_dir = partial_dir / "work"
    work_dir.mkdir(parents=True)

    input_paths, excluded_paths = collect_input_paths(args.input_dirs, args.input_list, args.exclude)
    log(f"{len(input_paths)} input sqlite files ({len(excluded_paths)} excluded)")
    entries = load_inventory(cache_dir, input_paths)
    chosen, skipped, warnings = select_latest(entries)
    log(f"{len(chosen)} datasets, {len(skipped)} found in more than one file")

    con = duckdb.connect(str(work_dir / "work.duckdb"))
    try:
        if args.threads:
            con.execute(f"SET threads = {int(args.threads)};")
        if args.memory_limit:
            con.execute(f"SET memory_limit = {sql_str(args.memory_limit)};")
        con.execute(f"SET temp_directory = {sql_str(str(work_dir / 'duckdb_tmp'))};")
        con.execute("SET preserve_insertion_order = false;")
        con.execute("LOAD sqlite;")

        metadata_paths = fetch_metadata(args.dataset_metadata, work_dir)
        # Keep the metadata used for this build next to data.sqlite
        (partial_dir / "metadata").mkdir()
        for number, metadata_path in enumerate(metadata_paths):
            source_name = Path(args.dataset_metadata[number].rstrip("/")).name
            shutil.copyfile(metadata_path, partial_dir / "metadata" / f"{number}_{source_name}")
        meta = load_metadata(con, metadata_paths)
        dropped = check_against_metadata(chosen, meta, args.drop_missing_datasets)
        if not chosen:
            raise ValidationError("No datasets left to write")
        plot_files, missing_plots = ({}, []) if args.plot_files == "none" else find_plot_files(chosen)
        if missing_plots:
            log(f"WARNING: leaving out {len(missing_plots)} datasets without a plot file: {' '.join(missing_plots)}")
            for dataset_id in missing_plots:
                del chosen[dataset_id]
            if not chosen:
                raise ValidationError("No datasets left to write")
        cache_info = update_cache(con, cache_dir, chosen, meta)

        parquet_list = ", ".join(sql_str(str(cache_dir / "datasets" / f"{d}.parquet")) for d in sorted(chosen))
        con.execute(f"CREATE VIEW final AS SELECT * FROM read_parquet([{parquet_list}]);")
        log("Validating")
        warnings += validate_final(con)
        for warning in warnings:
            log(f"WARNING: {warning}")

        n_written = write_sqlite(con, partial_dir / "data.sqlite", work_dir)
        n_expected = sum(i["n_rows"] for i in cache_info.values())
        if n_written != n_expected:
            raise ValidationError(f"Wrote {n_written} rows, expected {n_expected}")
        if args.plot_files != "none":
            log(f"Placing {len(plot_files)} plot files in plot_data/ ({args.plot_files})")
            place_plot_files(plot_files, partial_dir / "plot_data", args.plot_files)
        write_manifest(partial_dir / "manifest.tsv", chosen, skipped, cache_info, plot_files)
        write_report(con, partial_dir / "report.txt", args, input_paths, chosen, skipped, meta, cache_info,
                     dropped, warnings, n_written, plot_files, missing_plots, excluded_paths)
    finally:
        con.close()

    shutil.rmtree(work_dir)
    if output_dir.exists():
        shutil.rmtree(output_dir)
    os.replace(partial_dir, output_dir)
    log(f"Wrote {n_written} rows")
    return output_dir


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    try:
        output_dir = build(args)
    except ValidationError as error:
        log(f"ERROR: {error}")
        return 1
    log(f"Done: {output_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
