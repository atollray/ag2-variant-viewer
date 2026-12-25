"""Offline export tests using small synthetic cases and an in-process PNG stub."""

import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from ag2viewer.cache import Cache, identity
from ag2viewer.export import export
from ag2viewer.figures import Options
from ag2viewer.render import Renderer
from ag2viewer.run import EYE, Request
from ag2viewer.sources import Target
from ag2viewer.splicing import TRACKS

PNG = b"\x89PNG\r\n\x1a\nstub"


def example(folder):
    (folder / "gene-loci.tsv").write_text("gene_id\tchromosome\tstart1\tend1\tstrand\ng\tchr1\t15\t50\t+\n")
    (folder / "transcripts.json").write_text(json.dumps({"g": {"tx.1": [[15, 20], [40, 50]]}}))
    (folder / "junctions.json").write_text(
        json.dumps([dict(left=20, right=40, donor=20, acceptor=40, REF=1.0, ALT=3.0)])
    )
    pos = np.arange(1, 65)
    np.savez(
        folder / "tracks.npz",
        pos=pos,
        **{name + "_" + allele: np.zeros(64) for name in TRACKS for allele in ("REF", "ALT")},
    )
    scores = folder / "scores.tsv"
    scores.write_text(
        "input_id\trequested_condition\tscored_interval\tgene_id\tgene_name\trna_lfc\trna_rank\n"
        f"id\t{EYE}\tchr1:0-64:.\tg\tGene\t0.2\t1\n"
    )
    np.savez(folder / "observed-rna.npz", **{"REF+": pos, "ALT+": pos})
    return dict(
        case="id",
        kind="SV_DEL",
        start=22,
        end=24,
        chromosome="chr1",
        strand="+",
        condition_id=EYE,
        condition_label="eye",
        model="ALL_FOLDS",
        min_rna_abs_lfc=0.5,
        splice_id="g",
        splice_gene="Gene",
        directory=folder,
        tracks_directory=folder,
        scores_file=scores,
    )


class ExportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.root = self.folder / "out"
        self.target = Target("id", EYE, prepared=example(self.folder))
        patcher = patch.object(Renderer, "png", return_value=PNG)
        self.png = patcher.start()
        self.addCleanup(patcher.stop)

    def run_batch(self, options=Options(), targets=None, **kwargs):
        return export(None, targets or [self.target], options, self.root, **kwargs)

    def test_delta_panel_preserves_rna_values_and_allele_gaps(self):
        from ag2viewer.splicing import prepare_region, prepare_splicing, splicing_figure
        from viewer_style import ALLELE_LINES

        data = prepare_splicing(self.target.prepared)
        region = prepare_region(data, "遺伝子全体")
        region.draw = region.draw.copy()
        region.draw["rna_seq_REF"] = 11.0
        region.draw["rna_seq_ALT"] = 3.5
        region.draw.loc[22:24, "rna_seq_ALT"] = np.nan
        region.draw.loc[30, "rna_seq_REF"] = np.nan
        for delta in (True, False):
            fig, _, _ = splicing_figure(data, region, delta=delta)
            rna = [t for t in fig.data if t.yaxis == "y7"]
            self.assertEqual([t.name for t in rna], ["ALT", "REF"])
            for line in rna:
                np.testing.assert_equal(line.y, region.draw["rna_seq_" + line.name].to_numpy())
                self.assertEqual(line.line.dash, ALLELE_LINES[line.name]["dash"])
                self.assertEqual(line.line.color, ALLELE_LINES[line.name]["color"])
                self.assertFalse(line.connectgaps)
            for axis in ("y4", "y5", "y6"):
                names = {t.name for t in fig.data if t.yaxis == axis}
                self.assertEqual("ALT − REF" in names, delta)

    def test_only_splicing_delta_requires_reexport(self):
        opts = Options(("splicing", "coverage"), ("gene",), ("delta", "alleles"))
        with patch("ag2viewer.export.DELTA_VERSION", 2):
            self.run_batch(opts)
        self.assertEqual([r["status"] for r in self.run_batch(opts)], ["written", "reused", "reused"])

    def test_regions_share_one_selection_and_one_preparation(self):
        from ag2viewer.figures import prepare_splicing

        opts = Options(
            ("splicing", "coverage", "rna"), ("gene", "variant", "focus"), ("delta", "alleles"), workers=2
        )
        with patch("ag2viewer.figures.prepare_splicing", wraps=prepare_splicing) as prepare:
            rows = self.run_batch(opts)
            self.assertEqual(prepare.call_count, 1)
        self.assertEqual(len(rows), 9)
        self.assertEqual(rows[6]["status"], "skipped")
        images = [r for r in rows if r["status"] == "written"]
        self.assertEqual(len({r["file"] for r in images}), 8)
        self.assertTrue(all(r["transcripts"] == "tx.1" for r in images))
        self.assertEqual(len((self.root / "errors.tsv").read_text().splitlines()), 1)
        self.assertIn("tx.1", (self.root / "index.html").read_text(encoding="utf-8"))

    def test_resume_skip_without_preparation_repair_and_invalidate(self):
        (row,) = self.run_batch()
        with patch.object(Target, "item", side_effect=AssertionError):
            (again,) = self.run_batch()
        self.assertEqual(again["status"], "reused")
        self.assertEqual(self.png.call_count, 1)
        (self.root / row["file"]).write_bytes(b"truncated")
        self.assertEqual(self.run_batch()[0]["status"], "written")
        self.assertEqual(self.run_batch(Options(resume=False))[0]["status"], "written")
        self.assertNotEqual(self.run_batch(Options(scale=1))[0]["file"], row["file"])
        self.target.prepared["splice_gene"] = "Updated"
        self.assertNotEqual(self.run_batch()[0]["file"], row["file"])

    def test_plotly_defaults_cannot_change_exported_layout(self):
        from plotly.io import templates

        from ag2viewer.figures import Figures, Panel

        figures = Figures(self.target.prepared)
        previous = templates.default
        try:
            for panel in (Panel("splicing", "gene", "delta"), Panel("coverage", "gene")):
                specs = []
                for template in ("plotly", "none"):
                    templates.default = template
                    specs.append(figures.build(panel, "auto")[0])
                self.assertEqual(specs[0], specs[1])
        finally:
            templates.default = previous

    def test_interrupt_reuses_only_committed_png(self):
        def interrupt(*args):
            raise KeyboardInterrupt

        opts = Options(regions=("gene", "variant"))
        with self.assertRaises(KeyboardInterrupt):
            self.run_batch(opts, progress=interrupt)
        self.assertEqual([r["status"] for r in self.run_batch(opts)], ["reused", "written"])

    def test_continues_after_renderer_failure_and_sanitizes(self):
        self.png.side_effect = [RuntimeError("sensitive"), PNG]
        target = replace(self.target, case="../../<bad>")
        rows = self.run_batch(Options(modes=("delta", "alleles")), [target])
        self.assertEqual([r["status"] for r in rows], ["error", "written"])
        self.assertNotIn("sensitive", (self.root / "errors.tsv").read_text())
        self.assertNotIn("<bad>", (self.root / "index.html").read_text(encoding="utf-8"))
        self.assertTrue((self.root / rows[1]["file"]).resolve().is_relative_to(self.root))

    def test_protect_non_export_directory_and_empty_selection(self):
        self.root.mkdir()
        file = self.root / "index.html"
        file.write_text("existing")
        with self.assertRaises(ValueError):
            self.run_batch()
        self.assertEqual(file.read_text(), "existing")
        with self.assertRaises(ValueError):
            self.run_batch(Options(plots=()))

    def test_saved_output_and_metadata_change_revision(self):
        cache = Cache(self.folder / "cache")
        req = Request("GRCh38", "HOMO_SAPIENS", "ALL_FOLDS", "chr1", 10, "A", "G", 0, 64, EYE)
        target = Target("id", EYE, identity(req)[0])
        missing = export(cache, [target], Options(), self.root)
        self.assertEqual(missing[0]["status"], "error")
        cache.ensure(req, ["RNA_SEQ"], lambda *_: {"RNA_SEQ": b"one"})
        cache.register(req, "id", "[]", 0.5, None)
        first = target.metadata(Cache(self.folder / "cache", read_only=True))
        self.assertEqual(first["window"], "chr1:0-64:.")
        cache.ensure(req, ["SPLICE_SITES"], lambda *_: {"SPLICE_SITES": None})
        second = target.metadata(cache)
        self.assertNotEqual(first["revision"], second["revision"])
        cache.register(req, "id", "[]", 0.4, None)
        self.assertNotEqual(second["revision"], target.metadata(cache)["revision"])
