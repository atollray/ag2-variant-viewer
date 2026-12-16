import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from ag2viewer.cache import Cache
from ag2viewer.detail import Prediction, changed_alleles, display_bounds, extend_tracks, track_column, variant_span
from ag2viewer.predict import archive
from ag2viewer.run import EYE, Request


class DetailTests(unittest.TestCase):
    def setUp(self):
        self.req = Request("GRCh38","HOMO_SAPIENS","ALL_FOLDS","chr1",3,"ACT","A",0,10,EYE)

    def test_display_flanks_use_inclusive_length_and_round_up(self):
        for scope, length, margin in [
            ("gene", 100, 90), ("gene", 2001, 101),
            ("junction", 1, 250), ("junction", 1251, 251),
            ("variant", 74, 110), ("variant", 9919, 1984),
        ]:
            with self.subTest(scope=scope, length=length):
                start, end = 5000, 5000 + length - 1
                self.assertEqual(display_bounds(start, end, scope), (start - margin, end + margin))

    def test_saved_tracks_extend_without_overwriting_or_crossing_a_gap(self):
        main = pd.DataFrame({"value": [1, 2, 3]}, index=[5, 6, 7])
        adjacent = pd.DataFrame({"value": [4, 5]}, index=[8, 9])
        overlap = pd.DataFrame({"value": [0, 99]}, index=[4, 5])
        self.assertEqual(extend_tracks(main, adjacent).value.tolist(), [1, 2, 3, 4, 5])
        self.assertEqual(extend_tracks(main, overlap).value.tolist(), [0, 1, 2, 3])
        pd.testing.assert_frame_equal(extend_tracks(main, adjacent.iloc[1:]), main)

    def test_deletion_and_right_anchored_deletion(self):
        for req in [self.req, replace(self.req,position=4,ref="CTG",alt="G")]:
            edit = changed_alleles(req)
            self.assertEqual(variant_span(req,edit),("SV_DEL",4,5))
            _,alt,valid = edit.indices(np.arange(3,8),0,10)
            np.testing.assert_equal(alt[valid],[2,3,4])
            np.testing.assert_equal(valid,[True,False,False,True,True])

    def test_insertion_keeps_upstream_copy_and_masks_cropped_tail(self):
        req = replace(self.req,ref="A",alt="ACT")
        edit = changed_alleles(req)
        self.assertEqual(variant_span(req,edit),("INSERTION",3,3))
        _,alt,valid=edit.indices(np.array([2,3,4,8,9]),0,10)
        np.testing.assert_equal(alt[valid],[1,2,5,9])
        self.assertFalse(valid[-1])

    def test_tandem_source_requires_matching_reference(self):
        from pyfaidx import Fasta
        req = replace(self.req, ref="A", alt="ACA")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"ref.fa"
            path.write_text(">chr1\nACAGTTTTTT\n")
            with Fasta(str(path)):
                pass
            self.assertEqual(variant_span(req, changed_alleles(req), path), ("SV_DUP",2,3))
            mismatch = replace(req,alt="AAA")
            self.assertEqual(variant_span(mismatch, changed_alleles(mismatch), path), ("INSERTION",3,3))

    def test_track_selection_uses_strand_and_observation(self):
        tracks=[{"strand":s,"imputation_mode":mode} for s,mode in
                [("+","observed"),("-","observed"),("-","imputed_supported")]]
        self.assertEqual(track_column(tracks,{"strand":"-"}),1)
        self.assertIsNone(track_column(tracks,{"strand":"."}))

    def test_cached_alleles_and_junctions_reopen_without_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            cache = Cache(Path(tmp))
            req = self.req
            interval = SimpleNamespace(chromosome="chr1",start=0,end=10)
            meta = {"imputation_mode":"observed","data_source":"encode","Assay title":"total RNA-seq"}
            coverage = SimpleNamespace(interval=interval,resolution=1,values=np.arange(10).reshape(-1,1),
                metadata=pd.DataFrame([{**meta,"name":"rna","strand":"-","endedness":"paired"}]))
            junction = SimpleNamespace(interval=interval,values=np.array([[3.5]]),metadata=pd.DataFrame([meta]),
                junctions=[SimpleNamespace(chromosome="chr1",start=3,end=7,strand="-")])
            result = {"RNA_SEQ":archive(req,"RNA_SEQ",coverage,coverage),
                      "SPLICE_JUNCTIONS":archive(req,"SPLICE_JUNCTIONS",junction,None)}
            cache.ensure(req,result,lambda *_:result)
            rows=[dict(gene_id="g",gene_name="example",rna_lfc="-0.8")]
            entry=cache.register(req,"case",json.dumps(rows),0.5,None)
            cache.register(req,"case",None,None,None)
            pred=Prediction(Cache(Path(tmp)),entry)
            self.assertEqual(pred.threshold,0.5)
            self.assertEqual(pred.genes.iloc[0].rna_rank,1)
            bases=pred.coverage(np.arange(3,8),"-")
            np.testing.assert_equal(bases["rna_seq_ALT"],[2,np.nan,np.nan,3,4])
            np.testing.assert_equal(bases["rna_seq_REF"],[2,3,4,5,6])
            j=pred.junctions("-",1,10).iloc[0]
            self.assertEqual((j.donor,j.acceptor,j.REF),(8,3,3.5))
            self.assertTrue(np.isnan(j.ALT))
