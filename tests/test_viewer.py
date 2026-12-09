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

import numpy as np
import pandas as pd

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

    def test_review_is_condition_specific(self):
        run = read_run(self.root, self.summary)
        self.assertEqual(run.candidates.requested_condition.tolist(), [EYE])
        self.assertEqual(len(run.genes), 2)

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
