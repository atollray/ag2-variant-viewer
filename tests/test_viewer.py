import csv
import io
import json
import tempfile
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from ag2viewer.acquire import ALL, HITS, REVIEW, fetch_many, gene_details, genes_in_scope, selected_groups
from ag2viewer.cache import Cache, identity
from ag2viewer.predict import archive
from ag2viewer.run import EYE, GROUP, OUTPUTS, Request, read_run


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.writer(f, delimiter="\t")
        out.writerow(fields)
        out.writerows(rows)


class RunTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.win = "chr1:0-100:."
        self.manifest = dict(assembly="GRCh38", organism="HOMO_SAPIENS", model_version="ALL_FOLDS", window_bp=100)
        (self.root / "request.json").write_text(json.dumps(self.manifest))
        write_table(self.root / "variants.tsv", ["input_id", "chromosome", "position", "ref", "alt", "note"],
                    [["example", "chr1", 21, "at", "a", "two\nlines"], ["example", "chr1", 22, "C", "G", ""]])
        write_table(self.root / "rejected.tsv", ["line", "input_id"], [[4, "example"]])
        write_table(self.root / "requests.tsv", GROUP + ["requested_scorer", "status", "score_rows"], [
            ["example", EYE, self.win, "RNA_SEQ", "scored", 1],
            ["example", "other", self.win, "RNA_SEQ", "no_rows", 0],
            ["example", "failed", self.win, "RNA_SEQ", "api_error", 0]])
        self.summary = self.root / "summary"
        self.summary.mkdir()
        (self.summary / "summary.json").write_text(json.dumps({"source_request": self.manifest}))
        write_table(self.summary / "gene_conditions.tsv",
                    GROUP + ["gene_id", "gene_name", "rna_lfc", "splicing_observed", "review_reasons"],
                    [["example", EYE, self.win, "g", "example gene", -0.2, "", "rna"],
                     ["example", "other", self.win, "g", "example gene", "", "", ""]])
        write_table(self.summary / "review_pairs.tsv", ["input_id", "gene_id", "review_order", "within_limit"],
                    [["example", "g", 1, 1]])

    def test_run_only_preserves_scored_window_and_alleles(self):
        run = read_run(self.root)
        self.assertEqual(len(run.groups), 2)
        req = run.request("example", EYE, self.win)
        self.assertEqual((req.ref, req.alt, req.position, req.start, req.end), ("AT", "A", 21, 0, 100))
        self.assertIsNone(run.candidates)
        with self.assertRaises(ValueError):
            run.request("example", "failed", self.win)

    def test_export_targets_match_the_acquisition_request(self):
        from ag2viewer.sources import run_targets
        run = read_run(self.root, self.summary)
        targets = list(run_targets(run, "all"))
        self.assertEqual([t.condition for t in targets], [EYE, "other"])
        self.assertEqual(list(run_targets(run, "review")), targets[:1])
        self.assertEqual(list(run_targets(run, "hits")), targets[:1])
        self.assertEqual(targets[0].key, identity(run.request("example", EYE, self.win))[0])

    def test_review_is_condition_specific(self):
        run = read_run(self.root, self.summary)
        self.assertEqual(run.candidates.requested_condition.tolist(), [EYE])
        self.assertEqual(len(run.genes), 2)

    def test_overview_includes_unscored_genes_and_keeps_signed_peak(self):
        self.assertEqual(len(read_run(self.root).overview()), 2)
        run = read_run(self.root, self.summary)
        gene = run.genes.iloc[0].copy()
        gene.update({"gene_id": "g2", "gene_name": "other gene",
                     "rna_lfc": "0.1", "splicing_observed": "1.7"})
        run.genes.loc[len(run.genes)] = gene
        rows = run.overview()
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows.iloc[0].rna_gene, "example gene")
        self.assertEqual(rows.iloc[0].rna_lfc, -0.2)
        self.assertEqual(rows.iloc[0].splice_gene, "other gene")
        self.assertTrue(pd.isna(rows.iloc[1].rna_lfc))
        self.assertEqual(selected_groups(run.genes, [2, 0, 1]),
                         [("example", EYE, self.win), ("example", "other", self.win)])

    def test_selection_preserves_distinct_windows_and_ids(self):
        rows = pd.DataFrame([["a", EYE, self.win], ["b", EYE, self.win],
                             ["a", EYE, "chr1:10-110:."], ["a", EYE, self.win]], columns=GROUP)
        self.assertEqual(selected_groups(rows, []), [])
        self.assertEqual(selected_groups(rows, [1, 2, 0, 3]),
                         [("b", EYE, self.win), ("a", EYE, "chr1:10-110:."), ("a", EYE, self.win)])

    def test_candidate_scopes_keep_only_eligible_genes_and_one_row_per_request(self):
        write_table(self.summary / "gene_conditions.tsv",
                    GROUP + ["gene_id", "gene_name", "rna_lfc", "splicing_observed", "review_reasons"],
                    [["example", EYE, self.win, "a", "A", -0.8, "", "rna"],
                     ["example", EYE, self.win, "b", "B", 0.6, 1.2, "splicing"],
                     ["example", EYE, self.win, "c", "C", -1.1, 2.4, "rna"],
                     ["example", EYE, self.win, "d", "D", 0.1, 0.2, ""],
                     ["example", "other", self.win, "a", "A", -0.9, 4, "rna"]])
        write_table(self.summary / "review_pairs.tsv", ["input_id", "gene_id", "review_order", "within_limit"],
                    [["example", "a", 1, 1], ["example", "b", 2, 1], ["example", "c", 3, 0]])
        run = read_run(self.root, self.summary)
        for mode, count, rna, splice in [(REVIEW, 2, "A", "B"), (HITS, 3, "C", "C"), (ALL, 4, "C", "C")]:
            with self.subTest(mode=mode):
                genes = genes_in_scope(run, mode)
                rows = run.overview(None if mode == ALL else genes)
                self.assertEqual(len(rows), 2)
                self.assertEqual(rows.gene_count.tolist(), [count, 1])
                self.assertEqual((rows.iloc[0].rna_gene, rows.iloc[0].splice_gene), (rna, splice))
                self.assertLess(rows.iloc[0].rna_lfc, 0)
                details = gene_details(genes, selected_groups(rows, [0]))
                self.assertEqual(details.gene_id.tolist(), list("abcd")[:count])
                self.assertEqual(len(gene_details(genes, selected_groups(rows, [0, 1]))), count + 1)

    def test_missing_scores_and_empty_candidate_list(self):
        run = read_run(self.root, self.summary)
        rows = run.overview(run.candidates)
        self.assertTrue(pd.isna(rows.iloc[0].splice_gene))
        self.assertTrue(run.overview(run.candidates.iloc[:0]).empty)
        run.genes = run.genes.iloc[:0]
        self.assertEqual(run.overview().gene_count.tolist(), [0, 0])

    def test_batch_continues_and_retries_only_missing_outputs(self):
        run = read_run(self.root, self.summary)
        cache = Cache(self.root / "cache")
        targets = selected_groups(run.overview(), [0, 1])
        cache.ensure(run.request(*targets[0]), OUTPUTS[:1], lambda *_: {"RNA_SEQ": b"existing"})
        calls = []

        def fetch(req, names):
            calls.append((req.condition, names))
            if len(calls) == 1:
                raise RuntimeError("sensitive RPC details")
            return dict.fromkeys(names, b"stored")

        with patch("ag2viewer.acquire.fetch", fetch):
            results = list(fetch_many(run, cache, targets, OUTPUTS, None))
            self.assertEqual([row["結果"] for row in results], ["失敗", "取得済み"])
            self.assertNotIn("sensitive", str(results))
            self.assertEqual(len(cache.library()), 1)
            retry = list(fetch_many(run, cache, targets, OUTPUTS, None))
        self.assertEqual([row["結果"] for row in retry], ["取得済み", "再利用"])
        self.assertEqual(calls, [(EYE, OUTPUTS[1:]), ("other", OUTPUTS), (EYE, OUTPUTS[1:])])
        self.assertEqual(len(cache.library()), 2)
        self.assertEqual(list(cache.output_counts().values()), [(4, 0), (4, 0)])
        for key, variant, condition in cache.library():
            _, genes, _, _ = cache.saved((key, variant))
            self.assertEqual([row["requested_condition"] for row in genes], [condition])

    def test_wrong_summary(self):
        (self.summary / "summary.json").write_text('{"source_request": {}}')
        with self.assertRaises(ValueError):
            read_run(self.root, self.summary)


class CacheTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)
        self.cache = Cache(self.directory)
        self.q = Request("GRCh38", "HOMO_SAPIENS", "ALL_FOLDS", "chr1", 2, "A", "C", 0, 64, EYE)

    def test_cache_identity(self):
        for changes in (dict(alt="T"), dict(model="FOLD_1"), dict(condition="other"),
                        dict(start=1, end=65), dict(assembly="other"), dict(ref="AA")):
            self.assertNotEqual(identity(self.q), identity(replace(self.q, **changes)))

    def test_partial_restart_and_missing_output(self):
        calls = []
        def fetch(req, names):
            calls.append(names)
            return {name: None if name == OUTPUTS[-1] else b"stored" for name in names}
        self.cache.ensure(self.q, OUTPUTS[:1], fetch)
        fresh = Cache(self.directory)
        fresh.ensure(self.q, OUTPUTS, fetch)
        self.assertEqual(fresh.ensure(self.q, OUTPUTS, self.fail), ())
        self.assertEqual(calls, [OUTPUTS[:1], OUTPUTS[1:]])
        self.assertEqual(fresh.load(self.q, OUTPUTS[0]), b"stored")
        self.assertIsNone(fresh.load(self.q, OUTPUTS[-1]))

    def test_failure_is_retryable(self):
        def failed(req, names):
            raise RuntimeError("transient error")
        with self.assertRaises(RuntimeError):
            self.cache.ensure(self.q, OUTPUTS, failed)
        with self.assertRaises(ValueError):
            self.cache.ensure(self.q, OUTPUTS, lambda *_: {OUTPUTS[0]: b"incomplete"})
        self.assertFalse(self.cache.status(self.q))
        self.cache.ensure(self.q, OUTPUTS, lambda req, names: dict.fromkeys(names, b"retry"))
        self.assertEqual(set(self.cache.status(self.q)), set(OUTPUTS))

    def test_concurrent_clients_do_one_fetch(self):
        def fetch(req, names):
            time.sleep(0.08)
            return dict.fromkeys(names, b"prediction")
        def client(i):
            return Cache(self.directory).ensure(self.q, OUTPUTS, fetch)
        with ThreadPoolExecutor(max_workers=2) as pool:
            self.assertCountEqual(list(pool.map(client, range(2))), [(), OUTPUTS])

    def test_archive_keeps_full_track_and_native_junctions(self):
        values = np.arange(8, dtype="float32").reshape(4, 2)
        data = SimpleNamespace(values=values, metadata=pd.DataFrame({"name": ["a", "b"]}),
                               interval=SimpleNamespace(chromosome="chr1", start=0, end=4), resolution=1)
        with np.load(io.BytesIO(archive(self.q, "RNA_SEQ", data, data)), allow_pickle=False) as z:
            np.testing.assert_equal(z["ALT"], values)
            self.assertEqual(json.loads(str(z["metadata"]))["alleles"]["REF"]["resolution"], 1)
        data.junctions = [SimpleNamespace(chromosome="chr1", start=i, end=i + 2, strand="-") for i in range(4)]
        with np.load(io.BytesIO(archive(self.q, "SPLICE_JUNCTIONS", data, None)), allow_pickle=False) as z:
            np.testing.assert_equal(z["REF_end"], [2, 3, 4, 5])
            self.assertEqual(z["REF_strand"].tolist(), ["-"] * 4)
            self.assertNotIn("ALT", z.files)


if __name__ == "__main__":
    unittest.main()
