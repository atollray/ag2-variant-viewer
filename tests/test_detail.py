import json
import tempfile
import unittest
from unittest.mock import patch
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from ag2viewer.axis import TrackAxis, variant_bounds
from ag2viewer.junctions import AUTO_HEIGHT, PEAK, layout_junctions
from ag2viewer.cache import Cache
from ag2viewer.splice_sites import change_card, layout_site, mark_changes, signed_lines, signed_stems, site_changes
from viewer_style import GAIN, LOSS
from ag2viewer.detail import Prediction, changed_alleles, display_bounds, extend_tracks, track_column, variant_span
from ag2viewer.predict import archive
from ag2viewer.run import EYE, Request


class SpliceSiteTests(unittest.TestCase):
    def setUp(self):
        self.frame = pd.DataFrame({
            "donor_REF": [0., .5, .9, .2, .9, .8],
            "donor_ALT": [1., .6, np.nan, .7, .1, .8],
            "acceptor_REF": [1., .3, .2, .1, .1, .1],
            "acceptor_ALT": [0., .1, np.nan, .9, .9, .5],
        }, index=range(11,17))

    def test_gene_only_ignores_padding_and_unpaired_bases(self):
        changes = site_changes(self.frame, 12, 16)
        self.assertEqual([c.position for c in changes], [14,15,14,12])
        self.assertEqual([c.signed for c in changes], ["+0.5000","−0.8000","+0.8000","−0.2000"])
        self.assertEqual([c.color for c in changes], [GAIN, LOSS, GAIN, LOSS])
        self.assertIn("chr1:15", change_card(changes[1],"chr1"))

    def test_absent_direction_is_distinct_from_missing_data(self):
        self.frame["acceptor_ALT"] = np.nan
        gain, loss, a_gain, a_loss = site_changes(self.frame, 12, 14)
        self.assertEqual(gain.position, 14)
        self.assertIsNone(loss.delta)
        self.assertIn("低下なし", change_card(loss, "chr1"))
        for event in (a_gain, a_loss):
            self.assertTrue(event.missing)
            self.assertIn("比較可能な塩基なし", change_card(event, "chr1"))
        self.assertTrue(all(c.missing for c in site_changes(self.frame, 13, 13)))
        self.assertTrue(all(c.position is None for c in site_changes(self.frame, 16, 16)))

    def test_marker_uses_expanded_position_but_keeps_reference_label(self):
        from plotly.subplots import make_subplots
        changes = site_changes(self.frame, 12, 16)
        fig = make_subplots()
        layout = layout_site(changes, "donor", TrackAxis(13,4), pd.Index([17,18]), "auto")
        mark_changes(fig, 1, layout)
        self.assertEqual(len(fig.data), 1)
        self.assertEqual(fig.data[0].x[0], 18)
        self.assertEqual(fig.data[0].marker.symbol, "triangle-up")
        self.assertIn(">14<", fig.layout.annotations[0].text)

    def test_extra_peaks_are_local_signed_and_inclusive(self):
        # The first/last samples are padding. Two equal samples make a plateau.
        frame = pd.DataFrame({
            "donor_REF": [.0, .2, .2, .2, .2, .2, .2, .2, .2, .2, .2],
            "donor_ALT": [1., .3, .2, .8, .8, .5, .2, .29999, .2, .21, 1.],
            "acceptor_REF": [.8, .8, .8, .8, .8, .8, .8, .8, .8, .8, .8],
            "acceptor_ALT": [1., .8, .4, .8, .7, np.nan, .1, .8, .8, .85, .8],
        }, index=range(10,21))
        changes = site_changes(frame, 11, 19, include_extra=True)
        self.assertEqual([c for c in changes if not c.additional], site_changes(frame, 11, 19))
        self.assertEqual([(c.site,c.direction,c.position) for c in changes if c.additional],
                         [("donor","gain",11),("acceptor","loss",12),("acceptor","loss",14)])
        self.assertEqual([c.position for c in changes if not c.additional], [13,None,19,16])

    def test_gaps_and_ties_do_not_merge_or_duplicate_extra_peaks(self):
        frame = self.frame.copy()
        frame["donor_REF"] = 0.
        frame["donor_ALT"] = [.6, .6, np.nan, .6, .1, .55]
        frame["acceptor_ALT"] = np.nan
        changes = site_changes(frame, 11, 16, include_extra=True)
        self.assertEqual([(c.position, c.additional) for c in changes if c.position is not None],
                         [(11,False), (14,True), (16,True)])
        close = layout_site(changes,"donor",TrackAxis(),pd.Index([11,14,15]),"auto")
        self.assertEqual([p[0].position for p in close.points], [11,14])
        self.assertTrue(all(p[2] for p in close.points))

    def test_dense_labels_keep_markers_and_recompute_on_zoom(self):
        from ag2viewer.splice_sites import SiteChange
        peaks = [SiteChange("donor","gain",500+2*k,0.,.9-.01*k,additional=k>0)
                 for k in range(12)]
        def draw(mode, start=1, end=10000):
            return layout_site(peaks, "donor", TrackAxis(), pd.RangeIndex(start,end+1), mode)
        auto, full = draw("auto"), draw("all")
        self.assertEqual([p[:2] for p in auto.points], [p[:2] for p in full.points])
        self.assertEqual(len(auto.points), len(peaks))
        self.assertTrue(all(p[2] for p in auto.points[:2]))
        self.assertTrue(any(p[2] is None for p in auto.points))
        self.assertTrue(all(p[2] for p in full.points))
        self.assertGreater(full.height,auto.height)
        self.assertEqual(draw("none").points, [])
        zoom = draw("auto",501,506)
        self.assertEqual([p[1] for p in zoom.points], [502,504,506])
        self.assertTrue(all(p[2] and p[0].additional for p in zoom.points))

    def test_signed_tracks_preserve_gaps_and_split_at_zero(self):
        x, y = [1,2,3,4,5,6], np.array([1.,-3.,np.nan,0.,2.,0.])
        gain, loss = signed_lines(x,y)
        np.testing.assert_equal(gain[0], [1,1.25,2,3,4,5,6])
        np.testing.assert_equal(gain[1], [1,0,np.nan,np.nan,0,2,0])
        np.testing.assert_equal(loss[1], [np.nan,0,-3,np.nan,np.nan,np.nan,np.nan])
        up, down = signed_stems(x,y)
        np.testing.assert_equal(up[0], [1,1,np.nan,5,5,np.nan])
        np.testing.assert_equal(down[1], [0,-3,np.nan])
        self.assertEqual((up[2],down[2]),(GAIN,LOSS))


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

    def test_expanded_insertion_and_dup_use_native_alt_only(self):
        req = replace(self.req, ref="A", alt="ACA")
        interval = SimpleNamespace(chromosome="chr1", start=0, end=10)
        observed = {"imputation_mode":"observed", "strand":"-"}
        def track(**fields):
            return SimpleNamespace(interval=interval, resolution=1, values=np.arange(10).reshape(-1,1),
                                   metadata=pd.DataFrame([{**observed, **fields}]))
        rna = track(data_source="encode", endedness="paired", **{"Assay title":"total RNA-seq"})
        site = track(splice_site_type="donor")
        with tempfile.TemporaryDirectory() as tmp:
            cache = Cache(Path(tmp))
            data = {name: archive(req,name,t,t) for name,t in [("RNA_SEQ",rna),("SPLICE_SITES",site)]}
            cache.ensure(req,data,lambda *_:data)
            pred = Prediction(cache,cache.register(req,"fixture",None,None,None))
            for kind, start in [("INSERTION",3), ("SV_DUP",2)]:
                item = dict(kind=kind, start=start, end=3, prediction=pred, strand="-")
                frame = pred.splice_frame(item,(2,10))
                axis = TrackAxis.for_view(item,frame)
                result = axis.expand(frame,item,"-")
                self.assertEqual(result.index.tolist(), list(range(2,13)))
                for key in ["donor","rna_seq"]:
                    np.testing.assert_equal(result[key+"_ALT"].to_numpy(), [*range(1,10),np.nan,np.nan])
                    np.testing.assert_equal(result[key+"_REF"].to_numpy(), [1,2,np.nan,np.nan,*range(3,10)])
                self.assertTrue(result.acceptor_ALT.isna().all())
                self.assertEqual(axis.parts(2,5),[(2,3),(6,7)])
                self.assertEqual([axis.label(x) for x in (3,4,5,6)],["3","INS+1","INS+2","4"])
                raw = axis.export(result)
                self.assertEqual(raw.position_1based.dropna().tolist(),list(range(2,11)))
                self.assertEqual(raw.insertion_offset_1based.dropna().tolist(),[1,2])
                self.assertFalse((raw.position_1based.notna() == raw.insertion_offset_1based.notna()).any())
                self.assertEqual(TrackAxis.for_view(item,frame.loc[4:]).size,0)
                cov = axis.expand(frame[["rna_seq_REF","rna_seq_ALT"]],item,"-",window_start=0)
                pd.testing.assert_series_equal(cov.rna_seq_ALT,result.rna_seq_ALT)

    def test_legacy_dup_keeps_absent_splice_values_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            np.savez(path/"observed-rna.npz", **{"ALT+":np.arange(8)})
            item = dict(kind="SV_DUP", start=3, end=4, directory=path)
            frame = pd.DataFrame({"donor_ALT":[2.,3.,6.],"rna_seq_ALT":[2.,3.,6.]},index=[3,4,5])
            axis = TrackAxis.for_view(item,frame)
            expanded = axis.expand(frame,item,"+",window_start=0)
            self.assertEqual(expanded.rna_seq_ALT.tolist(),[2,3,4,5,6])
            self.assertTrue(expanded.loc[5:6,"donor_ALT"].isna().all())

    def test_insertion_uses_inserted_length_for_flanks(self):
        item = dict(kind="INSERTION", start=9000, end=9000,
                    prediction=SimpleNamespace(edit=SimpleNamespace(alt_size=1001)))
        self.assertEqual(variant_bounds(item), (8799,9201))

    def test_shared_upward_log_scale_and_independent_captions(self):
        axis = TrackAxis(100,20)
        junctions = [dict(donor=100-i,acceptor=200+i,REF=0.5+i,ALT=12.5-i) for i in range(13)]
        rows, height, _, shown, total = layout_junctions(junctions,axis,1,300,12.5,"all")
        self.assertEqual((shown, total), (13, 13))
        arcs, captions = rows["REF"]
        self.assertEqual(len(arcs),13)
        self.assertEqual(len(captions),13)
        self.assertEqual(arcs[0][:2],(100,220))
        self.assertAlmostEqual(arcs[-1][2],PEAK)
        self.assertAlmostEqual(arcs[0][2],PEAK*np.log1p(.5)/np.log1p(12.5))
        self.assertEqual([a[2] for a in arcs], [a[2] for a in reversed(rows["ALT"][0])])
        self.assertEqual(len(set((x,y) for *_,x,y in captions)),13)
        self.assertGreater(height,max(c[-1] for c in captions)+16)
        zoom,_,_,_,_ = layout_junctions(junctions,axis,80,240,12.5,"none")
        self.assertEqual(zoom["REF"],(arcs,[]))

    def test_auto_recomputes_for_scope_and_keeps_all_arcs(self):
        junctions = [dict(donor=100+i*5, acceptor=104+i*5, REF=12., ALT=11.) for i in range(12)]
        def layout(mode, end):
            return layout_junctions(junctions, TrackAxis(), 95, end, 12., mode)

        auto, height, _, shown, total = layout("auto", 10000)
        full, _, _, count, _ = layout("all", 10000)
        off, _, _, _, _ = layout("none", 10000)
        self.assertEqual(count, total)
        self.assertEqual(total, 12)
        self.assertLess(shown, total)
        self.assertLessEqual(height, AUTO_HEIGHT)
        for allele in ("REF","ALT"):
            self.assertEqual(full[allele][0], auto[allele][0])
            self.assertEqual(off[allele], (full[allele][0], []))
            self.assertEqual(len(full[allele][1]), total)
            self.assertEqual(len(auto[allele][1]), shown)
        self.assertEqual(layout("auto", 165), layout("all", 165))
        self.assertEqual(layout("auto", 165)[3], total)
        self.assertEqual(layout("auto", 10000)[0], auto)

    def test_dense_auto_prioritizes_focus_then_difference_and_keeps_pairs(self):
        junctions = [dict(donor=100+i, acceptor=200-i, REF=10., ALT=10.+i/10) for i in range(10)]
        rows, _, _, shown, _ = layout_junctions(junctions, TrackAxis(), 1, 300, 11., "auto",
                                               focus=(101,199))
        self.assertEqual(shown, 2)
        self.assertEqual([c[2] for c in rows["ALT"][1]], ["10.10", "10.90"])
        self.assertEqual(len(rows["REF"][1]), shown)

    def test_auto_preserves_missing_allele_and_small_partner(self):
        junctions = [dict(donor=40+i,acceptor=100-i,REF=4.,ALT=4.) for i in range(12)]
        junctions.extend([dict(donor=300,acceptor=310,REF=None,ALT=2.),
                          dict(donor=490,acceptor=510,REF=2.,ALT=.02)])
        rows, height, _, shown, total = layout_junctions(junctions, TrackAxis(), 1, 600, 4., "auto")
        self.assertLess(shown, total)
        self.assertLessEqual(height, AUTO_HEIGHT)
        self.assertFalse(any(c[0]==305 for c in rows["REF"][1]))
        self.assertTrue(any(c[0]==305 and c[2]=="2.00" for c in rows["ALT"][1]))
        self.assertTrue(any(c[0]==500 and c[2]=="0.020000" and c[4]<0 for c in rows["ALT"][1]))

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
            with patch.object(pred.cache, "load", wraps=pred.cache.load) as load:
                bases=pred.coverage(np.arange(3,8),"-")
                pred.splice_signals(np.arange(2, 7), "-")
                native = pred.coverage(np.arange(1, 4), "-", inserted=True)
                np.testing.assert_equal(native["rna_seq_ALT"], [0, 1, 2])
                self.assertTrue(np.isnan(native["rna_seq_REF"]).all())
                self.assertEqual(load.call_count, 1)
            np.testing.assert_equal(bases["rna_seq_ALT"],[2,np.nan,np.nan,3,4])
            np.testing.assert_equal(bases["rna_seq_REF"],[2,3,4,5,6])
            j=pred.junctions("-",1,10).iloc[0]
            self.assertEqual((j.donor,j.acceptor,j.REF),(8,3,3.5))
            self.assertTrue(np.isnan(j.ALT))

class AnnotationTests(unittest.TestCase):
    def test_gene_across_batches_and_chromosomes(self):
        import pyarrow as pa
        from ag2viewer.detail import annotation
        from ag2viewer.transcripts import MANE

        rows = pa.table(dict(gene_id_nopatch=["x", "g", "g", "g", "g"],
                             Chromosome=["2", "1", "1", "1", "2"],
                             Feature=["gene", "gene", "transcript", "exon", "exon"],
                             Start=[2, 10, 10, 11, 1], End=[3, 30, 30, 19, 3],
                             Strand=["+"] * 5, transcript_id=["", "", "t.1", "t.1", "t.1"],
                             tag=["", "", "MANE_Select", "", ""]))
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "a.feather")
            with pa.OSFile(path, "wb") as sink, pa.ipc.new_file(sink, rows.schema) as writer:
                writer.write_table(rows, max_chunksize=1)
            loci, tx, tags = annotation(path, 1, "1", ("g",))
            self.assertEqual(loci.loc["g"].start1, 11)
            self.assertEqual(tx["g"]["t.1"], [(12, 19)])
            self.assertEqual(tags, {"t.1": MANE})
