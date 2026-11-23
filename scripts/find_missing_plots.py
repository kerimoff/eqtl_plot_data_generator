#!/usr/bin/env python3
"""Find credible sets whose browser plot is missing or incomplete in a merged browser release.

For every credible set in <release>/data.sqlite (credible_set_table) that has a plot_variant,
look up its plot row in <release>/plot_data/<dataset_id>.sqlite the same way the browser API
does: (gene_id, molecular_trait_id, variant = plot_variant). Then check the row's content.

Flags (a credible set can have several):
  no_plot_file      dataset has no plot_data/<dataset_id>.sqlite (or the file is empty/broken)
  no_plot_row       no row for (gene_id, molecular_trait_id, plot_variant) in the plot file
  empty_coverage    coverage_serialized is NULL or has 0 rows
  empty_boxplot     box_plot_df_serialized is NULL or has 0 rows (not flagged for ge, where it is expected)
  null_exon_cc      nom_exon_cc_serialized is NULL
  empty_exon_cc     nom_exon_cc_serialized has 0 rows

Outputs in --out-dir:
  missing_plots.tsv          one row per flagged credible set, with a 0/1 column per flag
  summary_by_dataset.tsv     per dataset: credible sets checked and count per flag
  summary.txt                totals per flag and quantification method, plus run info

Read-only: opens every SQLite file with mode=ro. Standalone tool, not part of the Nextflow pipeline.
"""

import argparse
import csv
import datetime
import io
import os
import sqlite3
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pyarrow.parquet as pq

FLAGS = (
    "no_plot_file",
    "no_plot_row",
    "empty_coverage",
    "empty_boxplot",
    "null_exon_cc",
    "empty_exon_cc",
)

# Quantification methods for which an empty box plot is expected (see check_plot_dbs.py notes).
NO_BOXPLOT_QUANTS = {"ge"}

CS_COLUMNS = ("dataset_id", "quantification_method", "credible_set", "gene_id", "gene_name",
              "molecular_trait_id", "plot_variant")


def log(msg):
    print(f"[{datetime.datetime.now():%H:%M:%S}] {msg}", file=sys.stderr, flush=True)


def ro_connect(path):
    con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    con.execute("PRAGMA query_only = 1")
    return con


def parquet_rows(blob):
    """Row count of a serialized parquet blob; None if NULL, -1 if it cannot be parsed."""
    if blob is None:
        return None
    try:
        return pq.ParquetFile(io.BytesIO(blob)).metadata.num_rows
    except Exception:
        return -1


def list_datasets(data_db):
    con = ro_connect(data_db)
    rows = [r[0] for r in con.execute(
        "SELECT DISTINCT dataset_id FROM credible_set_table WHERE dataset_id IS NOT NULL ORDER BY dataset_id")]
    con.close()
    return rows


def check_dataset(dataset_id, data_db, plot_dir):
    """Check every plotted credible set of one dataset. Returns (dataset_id, n_checked, flagged_rows, error)."""
    con = ro_connect(data_db)
    # idx_for_plotting(dataset_id, gene_id, molecular_trait_id, variant) serves the dataset_id filter.
    cs_rows = con.execute(
        """SELECT DISTINCT dataset_id, quantification_method, credible_set, gene_id, gene_name,
                  molecular_trait_id, plot_variant
           FROM credible_set_table
           WHERE dataset_id = ? AND plot_variant IS NOT NULL AND plot_variant != ''""",
        (dataset_id,)).fetchall()
    con.close()
    credible_sets = [dict(zip(CS_COLUMNS, r)) for r in cs_rows]

    plot_path = Path(plot_dir) / f"{dataset_id}.sqlite"
    plot_rows = None
    error = ""
    try:
        if plot_path.exists() and plot_path.stat().st_size > 0:
            pcon = ro_connect(plot_path)
            plot_rows = {}
            for (gene_id, trait_id, variant, cs_id, y_limit, cov, box, exon) in pcon.execute(
                    """SELECT gene_id, molecular_trait_id, variant, credible_set_id, y_limit,
                              coverage_serialized, box_plot_df_serialized, nom_exon_cc_serialized
                       FROM main"""):
                plot_rows[(gene_id, trait_id, variant)] = {
                    "plot_credible_set_id": cs_id,
                    "y_limit": y_limit,
                    "coverage_rows": parquet_rows(cov),
                    "boxplot_rows": parquet_rows(box),
                    "exon_cc_rows": parquet_rows(exon),
                }
            pcon.close()
    except (sqlite3.DatabaseError, OSError) as e:
        error = f"{type(e).__name__}: {e}"
        plot_rows = None

    flagged = []
    for cs in credible_sets:
        flags = dict.fromkeys(FLAGS, 0)
        info = {"plot_credible_set_id": "", "y_limit": "", "coverage_rows": "", "boxplot_rows": "",
                "exon_cc_rows": ""}
        if plot_rows is None:
            flags["no_plot_file"] = 1
        else:
            row = plot_rows.get((cs["gene_id"], cs["molecular_trait_id"], cs["plot_variant"]))
            if row is None:
                flags["no_plot_row"] = 1
            else:
                info = row
                if not row["coverage_rows"]:  # None, 0, or -1 (unparseable) all count as empty
                    flags["empty_coverage"] = 1
                if cs["quantification_method"] not in NO_BOXPLOT_QUANTS and not row["boxplot_rows"]:
                    flags["empty_boxplot"] = 1
                if row["exon_cc_rows"] is None:
                    flags["null_exon_cc"] = 1
                elif row["exon_cc_rows"] <= 0:
                    flags["empty_exon_cc"] = 1
        if any(flags.values()):
            flagged.append({**cs, **flags, **{k: ("" if v is None else v) for k, v in info.items()}})
    return dataset_id, len(credible_sets), flagged, error


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--release", required=True,
                   help="Merged release directory containing data.sqlite and plot_data/.")
    p.add_argument("--out-dir", required=True, help="Directory for the output TSVs (created if missing).")
    p.add_argument("--datasets", nargs="+", help="Only check these dataset_ids (for testing).")
    p.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 4)),
                   help="Parallel worker processes (default: $SLURM_CPUS_PER_TASK or 4).")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    release = Path(args.release)
    data_db = release / "data.sqlite"
    plot_dir = release / "plot_data"
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if not data_db.exists():
        sys.exit(f"Not found: {data_db}")

    t0 = time.time()
    datasets = args.datasets or list_datasets(data_db)
    log(f"Checking {len(datasets)} datasets with {args.workers} workers")

    results = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(check_dataset, d, str(data_db), str(plot_dir)): d
                   for d in datasets}
        for i, fut in enumerate(as_completed(futures), 1):
            d = futures[fut]
            try:
                results[d] = fut.result()
            except Exception as e:  # keep going; report the dataset as failed
                results[d] = (d, 0, [], f"{type(e).__name__}: {e}")
            _, n, flagged, err = results[d]
            log(f"{i}/{len(datasets)} {d}: {n} credible sets, {len(flagged)} flagged{' ERROR ' + err if err else ''}")

    # missing_plots.tsv
    detail_cols = list(CS_COLUMNS) + list(FLAGS) + ["plot_credible_set_id", "y_limit", "coverage_rows",
                                                     "boxplot_rows", "exon_cc_rows"]
    with open(out_dir / "missing_plots.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=detail_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for d in sorted(results):
            for row in results[d][2]:
                w.writerow(row)

    # summary_by_dataset.tsv
    totals = Counter()
    by_quant = defaultdict(Counter)
    errors = []
    with open(out_dir / "summary_by_dataset.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["dataset_id", "quantification_method", "credible_sets", "flagged"] + list(FLAGS) + ["error"])
        for d in sorted(results):
            _, n, flagged, err = results[d]
            counts = Counter()
            quants = Counter()
            for row in flagged:
                quants[row["quantification_method"]] += 1
                for f in FLAGS:
                    counts[f] += row[f]
            quant = quants.most_common(1)[0][0] if quants else ""
            w.writerow([d, quant, n, len(flagged)] + [counts[f] for f in FLAGS] + [err])
            totals["credible_sets"] += n
            totals["flagged"] += len(flagged)
            for f in FLAGS:
                totals[f] += counts[f]
            for row in flagged:
                for f in FLAGS:
                    by_quant[row["quantification_method"]][f] += row[f]
            if err:
                errors.append(f"{d}: {err}")

    with open(out_dir / "summary.txt", "w") as fh:
        fh.write(f"find_missing_plots report\nGenerated: {datetime.datetime.now():%Y-%m-%dT%H:%M:%S}\n")
        fh.write(f"Release: {release.resolve()}\nDatasets checked: {len(results)}\n")
        fh.write(f"Runtime: {time.time() - t0:.0f} s\n\n")
        fh.write(f"Credible sets with a plot_variant: {totals['credible_sets']}\n")
        fh.write(f"Credible sets with at least one flag: {totals['flagged']}\n\n")
        fh.write("Flag\tcredible_sets\n")
        for f in FLAGS:
            fh.write(f"{f}\t{totals[f]}\n")
        fh.write("\nPer quantification method (flagged credible sets per flag):\n")
        fh.write("quant\t" + "\t".join(FLAGS) + "\n")
        for q in sorted(by_quant):
            fh.write(q + "\t" + "\t".join(str(by_quant[q][f]) for f in FLAGS) + "\n")
        fh.write("\nErrors:\n" + ("\n".join(errors) if errors else "none") + "\n")

    log(f"Done in {time.time() - t0:.0f} s. Outputs in {out_dir}")
    sys.stdout.flush()
    os._exit(0)  # pyarrow can hang at interpreter shutdown


if __name__ == "__main__":
    main()
