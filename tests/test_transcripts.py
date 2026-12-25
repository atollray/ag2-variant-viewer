import tempfile
import unittest
from pathlib import Path

import pandas as pd
import pyarrow.feather as feather

from ag2viewer.detail import annotation
from ag2viewer.transcripts import CANONICAL, MANE, ordered_ids, recommend, representative_tags


class TranscriptTests(unittest.TestCase):
    item = {"kind": "SV_DUP", "start": 31, "end": 40, "strand": "-"}

    def test_tags_from_same_annotation_as_exons(self):
        rows = pd.DataFrame([
            ("gene", None, None), ("transcript", "a", "Ensembl_canonical_extended"),
            ("transcript", "b", "basic,Ensembl_canonical"),
            ("transcript", "c", "Ensembl_canonical,MANE_Select,CCDS"),
            ("exon", "c", None), ("exon", "d", "MANE_Select"),
        ], columns=["Feature", "transcript_id", "tag"])
        rows = rows.assign(Chromosome="chr1", gene_id_nopatch="gene1", Start=10, End=20, Strand="+")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "annotation.feather"
            feather.write_feather(rows, path)
            _, tx, tags = annotation(str(path), 1, "chr1", ("gene1",))
            self.assertEqual(tx["gene1"]["c"], [(11, 20)])
            self.assertEqual(tags, {"b": CANONICAL, "c": MANE})
            self.assertEqual(ordered_ids(["a", "c", "b"], tags), ["c", "b", "a"])
            self.assertEqual(ordered_ids(["a", "b"], tags), ["b", "a"])
        self.assertEqual(representative_tags(rows.drop(columns="tag")), {})

    def test_minus_strand_distinct_partners_outside_duplication(self):
        tx = {"a": [(32, 36), (50, 52)], "b": [(32, 36), (60, 62)],
              "c": [(32, 36), (70, 72)], "d": [(32, 36), (50, 55)],
              "outside": [(80, 83)]}
        result = recommend(tx, {"c": MANE}, self.item, (36, 70))
        self.assertEqual(result.recommended, ["c", "a", "b"])
        self.assertEqual(result.exact, {"c"})
        self.assertEqual(result.matches["a"], "Acceptor一致")

    def test_non_adjacent_endpoints_are_not_an_exact_match(self):
        tx = {"skip": [(10, 20), (60, 70)],
              "include": [(10, 20), (30, 50), (60, 70)]}
        choice = recommend(tx, {"include": MANE}, self.item, (20, 60))
        self.assertEqual(choice.recommended, ["include", "skip"])
        self.assertEqual(choice.exact, {"skip"})
        self.assertIn("別々", choice.matches["include"])
        self.assertFalse(recommend({"include": tx["include"]}, {}, self.item, (20, 60)).exact)

    def test_no_focus_keeps_exonic_and_intronic_examples(self):
        tx = {"exonic": [(10, 50)], "intronic": [(11, 14), (44, 49)], "outside": [(90, 95)]}
        choice = recommend(tx, {"intronic": CANONICAL}, self.item, None)
        self.assertEqual(choice.recommended, ["intronic", "exonic"])
        self.assertFalse(choice.matches)

    def test_insertion_uses_gap_and_preserves_boundary(self):
        tx = {"exonic": [(30, 40)], "boundary": [(10, 31), (40, 43)],
              "intronic": [(11, 20), (44, 49)], "outside": [(22, 31)]}
        result = recommend(tx, {}, dict(self.item, kind="INSERTION", end=31), None)
        self.assertCountEqual(result.recommended, ["exonic", "intronic", "boundary"])

    def test_missing_tags_and_stable_fallback(self):
        tx = {"a": [(1, 3)], "b": [(10, 20), (50, 60)]}
        result = recommend(tx, {}, dict(self.item, strand="+"), (20, 51))
        self.assertEqual(result.recommended, ["b"])
        self.assertEqual(result.matches["b"], "Donor一致")
        self.assertEqual(recommend({}, {}, self.item, None).recommended, [])
        self.assertEqual(recommend({"a": tx["a"]}, {}, self.item, None).recommended, ["a"])
