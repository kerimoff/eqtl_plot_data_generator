#!/usr/bin/env python3
"""Tests for build_browser_db.py. Run: python3 -m unittest scripts/test_build_browser_db.py"""

import hashlib
import os
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

import duckdb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_browser_db as bdb  # noqa: E402

METADATA_HEADER = "study_id\tdataset_id\tstudy_label\tsample_group\ttissue_id\ttissue_label\tcondition_label\tsample_size\tquant_method\tpmid\tstudy_type\n"
METADATA_ROWS = [
    "QTS000015\tQTD000117\tGTEx_v10\tthyroid\tUBERON_0002046\tthyroid\tnaive\t650\texon\t1\tbulk\n",
    "QTS000015\tQTD000119\tGTEx_v10\tspleen\tUBERON_0002106\tspleen\t\t240\tleafcutter\t1\tbulk\n",
    "QTS000099\tQTD009999\tSomeStudy\tTcell_stim\tCL_1\tCD4+ T cell\tanti-CD3-CD28_4h\t100\tge\t1\tsingle-cell\n",
]
EXON_TRAIT = "ENSG00000112164.6_6_39065711_39065829"
LEAFCUTTER_TRAIT = "19:51235663:51239518:clu_93743_-"


def credible_set_row(dataset_id, quant_method, trait, variant, credible_set, pip, plot_variant,
                     study_id="QTS000015", study_label="GTEx", dataset_label="old_label"):
    return (study_id, study_label, dataset_id, trait, "ENSG00000112164", "GENE", variant, "rs1", quant_method,
            credible_set, 2, pip, 1e-10, 0.5, 0.1, dataset_label, plot_variant)


EXON_CS = [
    credible_set_row("QTD000117", "exon", EXON_TRAIT, "chr6_39042070_T_C", "QTD000117_cs1", 0.9, "chr6_39042070_T_C"),
    credible_set_row("QTD000117", "exon", EXON_TRAIT, "chr6_39042071_A_G", "QTD000117_cs1", 0.1, "chr6_39042070_T_C"),
]
LEAFCUTTER_CS = [
    credible_set_row("QTD000119", "leafcutter", LEAFCUTTER_TRAIT, "chr19_100_A_G", "QTD000119_cs1", 1.0,
                     "chr19_100_A_G"),
]


def write_qts_sqlite(path, rows, mtime=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.unlink(missing_ok=True)
    conn = sqlite3.connect(path)
    columns = ", ".join(f"{name} TEXT" for name, _ in bdb.BASE_COLUMNS)
    conn.execute(f"CREATE TABLE credible_set_table (id INTEGER PRIMARY KEY, {columns});")
    placeholders = ", ".join("?" for _ in bdb.BASE_COLUMNS)
    names = ", ".join(name for name, _ in bdb.BASE_COLUMNS)
    conn.executemany(f"INSERT INTO credible_set_table ({names}) VALUES ({placeholders});", rows)
    conn.commit()
    conn.close()
    if mtime is not None:
        os.utime(path, (mtime, mtime))


class FormulaTests(unittest.TestCase):
    def setUp(self):
        self.con = duckdb.connect()

    def study_id(self, study_label, quant, sample_group, trait):
        return self.con.execute(
            f"SELECT {bdb.OTAR_STUDY_ID_SQL} FROM (SELECT ? AS study_label, ? AS quantification_method, "
            "? AS sample_group, ? AS molecular_trait_id);",
            [study_label, quant, sample_group, trait],
        ).fetchone()[0]

    def study_locus_id(self, study_id, plot_variant):
        return self.con.execute(
            f"SELECT {bdb.STUDY_LOCUS_ID_SQL} FROM (SELECT ?::VARCHAR AS OTAR_studyId, ?::VARCHAR AS plot_variant);",
            [study_id, plot_variant],
        ).fetchone()[0]

    def dataset_label(self, tissue, condition):
        return self.con.execute(
            f"SELECT {bdb.DATASET_LABEL_SQL} FROM (SELECT ?::VARCHAR AS tissue_label, ?::VARCHAR AS condition_label);",
            [tissue, condition],
        ).fetchone()[0]

    def test_known_open_targets_case(self):
        study_id = self.study_id("GTEx", "exon", "thyroid", EXON_TRAIT)
        self.assertEqual(study_id, "gtex_exon_thyroid_ensg00000112164_6_6_39065711_39065829")
        self.assertEqual(self.study_locus_id(study_id, "chr6_39042070_T_C"), "d1a907f3092587ae9961b6a85ee4569f")

    def test_gtex_v10_uses_open_targets_project_name(self):
        # https://platform.opentargets.org/credible-set/94e08ead069c00665dafb8f918b49da3
        study_id = self.study_id("GTEx_v10", "ge", "artery_tibial", "ENSG00000242086")
        self.assertEqual(study_id, "gtex-v10_ge_artery_tibial_ensg00000242086")
        self.assertEqual(self.study_locus_id(study_id, "chr3_195608394_A_G"), "94e08ead069c00665dafb8f918b49da3")

    def test_other_labels_keep_underscores(self):
        # https://platform.opentargets.org/credible-set/d36c9bb7dca19fcf183f9d55153ac69d
        study_id = self.study_id("Alasoo_2018", "ge", "macrophage_naive", "ENSG00000198496")
        self.assertEqual(study_id, "alasoo_2018_ge_macrophage_naive_ensg00000198496")
        self.assertEqual(self.study_locus_id(study_id, "chr17_43202179_G_GAA"), "d36c9bb7dca19fcf183f9d55153ac69d")

    def test_leafcutter_plus_strand(self):
        self.assertEqual(
            self.study_id("GTEx_v10", "leafcutter", "spleen", "19:51235663:51239518:clu_93743_+"),
            "gtex-v10_leafcutter_spleen_19_51235663_51239518_clu_93743__",
        )

    def test_leafcutter_minus_strand_keeps_dash(self):
        self.assertEqual(
            self.study_id("GTEx_v10", "leafcutter", "spleen", LEAFCUTTER_TRAIT),
            "gtex-v10_leafcutter_spleen_19_51235663_51239518_clu_93743_-",
        )

    def test_null_plot_variant_hashes_as_none(self):
        self.assertEqual(self.study_locus_id("some_study", None), hashlib.md5(b"some_studyNoneSuSie").hexdigest())

    def test_dataset_label(self):
        self.assertEqual(self.dataset_label("thyroid", "naive"), "thyroid")
        self.assertEqual(self.dataset_label("spleen", None), "spleen")
        self.assertEqual(self.dataset_label("spleen", ""), "spleen")
        self.assertEqual(self.dataset_label("CD4+ T cell", "anti-CD3-CD28_4h"), "CD4+ T cell:anti-CD3-CD28_4h")


class EndToEndTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.metadata = self.dir / "meta.tsv"
        self.metadata.write_text(METADATA_HEADER + "".join(METADATA_ROWS), encoding="utf-8")
        self.inputs = self.dir / "coverage_plots"
        # Exon dataset duplicated within run1 and present again in the newer run2
        write_qts_sqlite(self.inputs / "run1" / "QTS000015" / "QTS000015.sqlite",
                         EXON_CS + EXON_CS + LEAFCUTTER_CS, mtime=1_000_000)
        write_qts_sqlite(self.inputs / "run2" / "QTS000015" / "QTS000015.sqlite", EXON_CS, mtime=2_000_000)
        # Plot files as published by the pipeline: <outdir>/<dataset_id>_<qtl_group>_<quant>/<dataset_id>.sqlite
        self.plot_sources = {
            ("run1", "QTD000117"): self.inputs / "run1" / "QTD000117_thyroid_exon" / "QTD000117.sqlite",
            ("run2", "QTD000117"): self.inputs / "run2" / "QTD000117_thyroid_exon" / "QTD000117.sqlite",
            ("run1", "QTD000119"): self.inputs / "run1" / "QTD000119_spleen_leafcutter" / "QTD000119.sqlite",
        }
        for (run, dataset_id), path in self.plot_sources.items():
            path.parent.mkdir(parents=True)
            path.write_text(f"{run} {dataset_id}")
        self.root = self.dir / "merged_versions"

    def tearDown(self):
        self.tmp.cleanup()

    def run_build(self, *extra, run_name="test_run"):
        argv = ["--input-dirs", str(self.inputs), "--output-root", str(self.root), "--run-name", run_name]
        if "--dataset-metadata" not in extra:
            argv += ["--dataset-metadata", str(self.metadata)]
        return bdb.main(argv + list(extra))

    def query(self, sql, run_name="test_run"):
        conn = sqlite3.connect(self.root / run_name / "data.sqlite")
        try:
            return conn.execute(sql).fetchall()
        finally:
            conn.close()

    def manifest(self, run_name="test_run"):
        lines = (self.root / run_name / "manifest.tsv").read_text().splitlines()
        header = lines[0].split("\t")
        return {row.split("\t")[0]: dict(zip(header, row.split("\t"))) for row in lines[1:]}

    def test_build(self):
        self.assertEqual(self.run_build(), 0)
        columns = [row[1] for row in self.query("PRAGMA table_info(credible_set_table);")]
        self.assertEqual(columns, ["id", *bdb.OUTPUT_COLUMNS])
        indexes = {row[1] for row in self.query("PRAGMA index_list(credible_set_table);")}
        self.assertIn("idx_study_locus_id", indexes)
        self.assertIn("idx_for_plotting", indexes)

        rows = self.query(
            "SELECT dataset_id, study_label, dataset_label, sample_group, OTAR_studyId, studyLocusId "
            "FROM credible_set_table ORDER BY id;"
        )
        self.assertEqual(len(rows), 3)  # exact duplicates written once
        self.assertEqual(rows[0][1:4], ("GTEx_v10", "thyroid", "thyroid"))
        self.assertEqual(rows[0][4], "gtex-v10_exon_thyroid_ensg00000112164_6_6_39065711_39065829")
        self.assertEqual(rows[0][5], rows[1][5])  # one studyLocusId per credible set
        self.assertEqual(rows[2][4], "gtex-v10_leafcutter_spleen_19_51235663_51239518_clu_93743_-")
        self.assertTrue((self.root / "test_run" / "report.txt").is_file())
        self.assertFalse((self.root / "test_run.partial").exists())
        self.assertEqual(len(list((self.root / "test_run" / "metadata").iterdir())), 1)

    def test_plot_files_hardlinked_from_chosen_run(self):
        self.assertEqual(self.run_build(), 0)
        plot_dir = self.root / "test_run" / "plot_data"
        self.assertEqual(sorted(p.name for p in plot_dir.iterdir()), ["QTD000117.sqlite", "QTD000119.sqlite"])
        exon_plot = plot_dir / "QTD000117.sqlite"
        self.assertEqual(exon_plot.read_text(), "run2 QTD000117")  # same run as the chosen QTS file
        self.assertFalse(exon_plot.is_symlink())
        self.assertEqual(exon_plot.stat().st_ino, self.plot_sources[("run2", "QTD000117")].stat().st_ino)
        self.assertTrue(self.manifest()["QTD000117"]["plot_file"].endswith("run2/QTD000117_thyroid_exon/QTD000117.sqlite"))

    def test_plot_file_modes(self):
        self.assertEqual(self.run_build("--plot-files", "symlink", run_name="symlinked"), 0)
        link = self.root / "symlinked" / "plot_data" / "QTD000117.sqlite"
        self.assertTrue(link.is_symlink())
        self.assertEqual(link.resolve(), self.plot_sources[("run2", "QTD000117")].resolve())

        self.assertEqual(self.run_build("--plot-files", "copy", run_name="copied"), 0)
        copied = self.root / "copied" / "plot_data" / "QTD000117.sqlite"
        self.assertEqual(copied.read_text(), "run2 QTD000117")
        self.assertNotEqual(copied.stat().st_ino, self.plot_sources[("run2", "QTD000117")].stat().st_ino)

        self.assertEqual(self.run_build("--plot-files", "none", run_name="without"), 0)
        self.assertFalse((self.root / "without" / "plot_data").exists())

    def test_dataset_without_plot_file_left_out(self):
        self.plot_sources[("run1", "QTD000119")].unlink()
        self.assertEqual(self.run_build(), 0)
        self.assertEqual([p.name for p in (self.root / "test_run" / "plot_data").iterdir()], ["QTD000117.sqlite"])
        self.assertEqual(self.query("SELECT DISTINCT dataset_id FROM credible_set_table;"), [("QTD000117",)])
        self.assertNotIn("QTD000119", self.manifest())
        report = (self.root / "test_run" / "report.txt").read_text()
        self.assertIn("Datasets left out (no plot file):\n  QTD000119", report)

    def test_exclude_pattern(self):
        self.assertEqual(self.run_build("--exclude", "*/run2/*"), 0)
        # QTD000117 now comes from run1, the only file left
        self.assertIn("/run1/", self.manifest()["QTD000117"]["source"])
        self.assertEqual(self.run_build("--overwrite", "--exclude", "*/run*"), 1)

    def test_newest_file_wins(self):
        changed = [row[:12] + (0.5,) + row[13:] for row in EXON_CS]  # different pvalue in the newer run
        write_qts_sqlite(self.inputs / "run2" / "QTS000015" / "QTS000015.sqlite", changed, mtime=2_000_000)
        self.assertEqual(self.run_build(), 0)
        pvalues = self.query("SELECT DISTINCT pvalue FROM credible_set_table WHERE dataset_id = 'QTD000117';")
        self.assertEqual(pvalues, [(0.5,)])
        manifest = self.manifest()
        self.assertIn("/run2/", manifest["QTD000117"]["source"])
        self.assertIn("/run1/", manifest["QTD000117"]["older_copies_not_used"])
        self.assertIn("/run1/", manifest["QTD000119"]["source"])

    def test_cache_reused_and_invalidated(self):
        self.assertEqual(self.run_build(run_name="first"), 0)
        self.assertEqual({r["from_cache"] for r in self.manifest("first").values()}, {"no"})
        self.assertEqual(self.run_build(run_name="second"), 0)
        self.assertEqual({r["from_cache"] for r in self.manifest("second").values()}, {"yes"})
        # Touching the newer file rebuilds only the dataset taken from it
        os.utime(self.inputs / "run2" / "QTS000015" / "QTS000015.sqlite", (3_000_000, 3_000_000))
        self.assertEqual(self.run_build(run_name="third"), 0)
        manifest = self.manifest("third")
        self.assertEqual(manifest["QTD000117"]["from_cache"], "no")
        self.assertEqual(manifest["QTD000119"]["from_cache"], "yes")
        # A metadata change rebuilds the affected dataset
        self.metadata.write_text(METADATA_HEADER + "".join(METADATA_ROWS).replace("\tspleen\t\t", "\tspleen\tstim\t"),
                                 encoding="utf-8")
        self.assertEqual(self.run_build(run_name="fourth"), 0)
        self.assertEqual(self.manifest("fourth")["QTD000119"]["from_cache"], "no")
        labels = self.query("SELECT DISTINCT dataset_label FROM credible_set_table WHERE dataset_id = 'QTD000119';",
                            run_name="fourth")
        self.assertEqual(labels, [("spleen:stim",)])

    def test_refuses_to_overwrite(self):
        self.assertEqual(self.run_build(), 0)
        self.assertEqual(self.run_build(), 1)
        self.assertEqual(self.run_build("--overwrite"), 0)

    def test_missing_dataset_fails(self):
        self.metadata.write_text(METADATA_HEADER + METADATA_ROWS[0], encoding="utf-8")
        self.assertEqual(self.run_build(), 1)
        self.assertFalse((self.root / "test_run").exists())
        self.assertEqual(self.run_build("--drop-missing-datasets"), 0)
        self.assertEqual(self.query("SELECT count(*) FROM credible_set_table;"), [(2,)])

    def test_multiple_metadata_files(self):
        released = self.dir / "released.tsv"
        released.write_text(METADATA_HEADER + "".join(METADATA_ROWS[:2]), encoding="utf-8")
        self.metadata.write_text(METADATA_HEADER + "".join(METADATA_ROWS[1:]), encoding="utf-8")
        self.assertEqual(self.run_build("--dataset-metadata", str(released), str(self.metadata)), 0)
        conflicting = self.dir / "conflicting.tsv"
        conflicting.write_text(METADATA_HEADER + METADATA_ROWS[0].replace("\tthyroid\tnaive", "\tthyroid\tstim"),
                               encoding="utf-8")
        self.assertEqual(self.run_build("--overwrite", "--dataset-metadata", str(released), str(conflicting)), 1)

    def test_conflicting_plot_variant_fails(self):
        conflicting = credible_set_row("QTD000117", "exon", EXON_TRAIT, "chr6_39042072_A_G", "QTD000117_cs1", 0.1,
                                       "chr6_39042072_A_G")
        write_qts_sqlite(self.inputs / "run2" / "QTS000015" / "QTS000015.sqlite", EXON_CS + [conflicting],
                         mtime=2_000_000)
        self.assertEqual(self.run_build(), 1)


if __name__ == "__main__":
    unittest.main()
