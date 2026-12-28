"""One variant at a time, with shared preparation across requested panels."""

from dataclasses import dataclass
from functools import cached_property

from .coverage import (
    NoCoverage,
    coverage_figure,
    gene_transcripts,
    overview_png,
    ranking,
)
from .detail import transcript_tags
from .splicing import (
    MODES,
    REGIONS,
    NoTrackData,
    prepare_region,
    prepare_splicing,
    splicing_figure,
)
from .transcripts import ordered_ids


@dataclass(frozen=True)
class Panel:
    kind: str
    region: str = ""
    mode: str = ""

    @property
    def name(self):
        return "_".join(filter(None, (self.kind, self.region, self.mode)))


@dataclass(frozen=True)
class Options:
    plots: tuple = ("splicing",)
    regions: tuple = ("gene",)
    modes: tuple = ("delta",)
    labels: str = "auto"
    scale: int = 2
    workers: int = 1
    resume: bool = True

    def panels(self):
        if (
            set(self.plots) - {"splicing", "rna", "coverage"}
            or set(self.regions) - REGIONS.keys()
            or set(self.modes) - MODES.keys()
            or self.labels not in ("auto", "all", "none")
            or self.scale not in (1, 2, 3)
            or self.workers not in range(1, 5)
        ):
            raise ValueError("出力設定を確認してください。")
        result = []
        if "splicing" in self.plots:
            if not self.regions or not self.modes:
                raise ValueError("Splicing の表示範囲と表示モードを選択してください。")
            result.extend(Panel("splicing", region, mode) for region in self.regions for mode in self.modes)
        if "rna" in self.plots:
            result.append(Panel("rna"))
        if "coverage" in self.plots:
            if not set(self.regions).intersection(("gene", "variant")):
                raise ValueError("RNA 被覆には遺伝子全体または変異周辺を選択してください。")
            result.extend(Panel("coverage", region) for region in self.regions if region != "focus")
        if not result:
            raise ValueError("出力する図を選択してください。")
        return list(dict.fromkeys(result))


class NoPassingGenes(ValueError):
    pass


class Figures:
    def __init__(self, item):
        self.item = item
        self._region = None
        self._view = None

    @cached_property
    def splicing(self):
        if "splice_id" not in self.item:
            raise NoTrackData("統合図にはスプライシングスコアと遺伝子注釈が必要です。")
        pred = self.item.get("prediction")
        if pred and not any(
            pred.status.get(k, (False,))[0] for k in ("SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS")
        ):
            raise NoTrackData("スプライシング出力がありません。")
        return prepare_splicing(self.item)

    @cached_property
    def scores(self):
        scores = ranking(self.item)
        if scores[0].empty:
            raise NoCoverage("RNA スコアがありません。")
        return scores

    def build(self, panel, labels):
        """Return a Plotly JSON string or PNG bytes, gene and ordered transcript IDs."""
        if panel.kind == "splicing":
            data = self.splicing
            if panel.region != self._region:
                self._view = prepare_region(data, REGIONS[panel.region])
                self._region = panel.region
            fig, _, _ = splicing_figure(data, self._view, panel.mode == "delta", labels)
            return fig.to_json(), self.item["splice_gene"], data.selection.recommended
        genes, passing, loci = self.scores
        if panel.kind == "rna":
            if self.item["min_rna_abs_lfc"] is None:
                raise NoCoverage("RNA 閾値が未設定です。")
            if passing.empty:
                raise NoPassingGenes("RNA 閾値通過遺伝子がありません。")
            if not passing.gene_id.isin(loci.index).all():
                raise NoCoverage("閾値通過遺伝子の注釈が不足しています。")
            return (
                overview_png(self.item, genes, passing, loci),
                ", ".join(passing.gene_name.fillna(passing.gene_id)),
                [],
            )
        gene = genes.iloc[0]
        transcripts = gene_transcripts(self.item, gene)
        if gene.gene_id not in loci.index or not transcripts:
            raise NoCoverage("RNA 首位遺伝子の注釈がありません。")
        tags = transcript_tags(self.item, gene.gene_id)
        tx = ordered_ids(transcripts, tags)[0]
        (window,) = genes.scored_interval.unique()
        fig, *_ = coverage_figure(
            self.item, gene, loci.loc[gene.gene_id], window, transcripts, tx, tags, REGIONS[panel.region]
        )
        return fig.to_json(), str(gene.gene_name), [tx]
