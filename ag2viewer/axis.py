"""Map reference features and native ALT bases to a shared plotting axis."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .detail import display_bounds
from viewer_style import BAND, MUTED

INSERT_BAND = "#FFE3C4"


def variant_bounds(item):
    length = item["prediction"].edit.alt_size if item["kind"] == "INSERTION" else None
    return display_bounds(item["start"], item["end"], "variant", span=length)


@dataclass(frozen=True)
class TrackAxis:
    anchor: int = 0
    size: int = 0

    @classmethod
    def for_view(cls, item, view):
        if item["kind"] == "SV_DUP":
            anchor = item["end"]
            size = anchor - item["start"] + 1
        elif item["kind"] == "INSERTION":
            edit = item["prediction"].edit
            anchor, size = edit.first - 1, edit.alt_size
        else:
            return cls()
        if max(1, anchor) not in view.index:
            return cls()
        return cls(anchor, size)

    @property
    def inserted(self):
        return np.arange(self.anchor + 1, self.anchor + self.size + 1, dtype=np.int64)

    def x(self, ref):
        return ref + (ref > self.anchor) * self.size

    def parts(self, start, end):
        """Keep reference transcripts and exons out of the ALT-only region."""
        if self.size and start <= self.anchor < end:
            return [(start, self.anchor), (self.x(self.anchor+1), self.x(end))]
        return [(self.x(start), self.x(end))]

    def label(self, x):
        if self.anchor < x <= self.anchor + self.size:
            return f"INS+{x-self.anchor:,.0f}"
        pos = x - self.size if x > self.anchor else x
        return f"{pos:,.0f}"

    def expand(self, view, item, strand, *, window_start=None):
        if not self.size:
            return view
        pos = self.inserted
        pred = item.get("prediction")
        if pred:
            reader = pred.coverage if window_start is not None else pred.splice_signals
            extra = reader(pos, strand, inserted=True)
        else:
            # Prepared splice tracks have already lost the inserted bases. Only
            # the separately saved, native RNA-seq array still contains them.
            if window_start is None:
                scores = pd.read_csv(item["scores_file"], sep="\t", dtype={"input_id":str},
                                     usecols=["input_id","requested_condition","scored_interval"])
                windows = scores.loc[(scores.input_id == item["case"]) &
                                     (scores.requested_condition == item["condition_id"]), "scored_interval"]
                window, = windows.unique()
                window_start = int(window.split(":")[1].split("-")[0])
            with np.load(item["directory"] / "observed-rna.npz") as data:
                native = data["ALT"+strand]
                idx = pos - window_start - 1
                valid = (idx >= 0) & (idx < len(native))
                alt = np.full(self.size, np.nan)
                alt[valid] = native[idx[valid]]
                extra = {"rna_seq_ALT": alt}
        gap = pd.DataFrame(extra, index=pd.Index(pos, name=view.index.name), columns=view.columns)
        shifted = view.set_axis(self.x(view.index))
        return pd.concat([shifted.loc[:self.anchor], gap, shifted.loc[self.anchor+self.size+1:]])

    def export(self, frame):
        """Never export projected x coordinates as genomic positions."""
        if not self.size:
            return frame
        x = frame.index
        inside = (x > self.anchor) & (x <= self.anchor + self.size)
        result = frame.reset_index(drop=True)
        result.insert(0, "insertion_offset_1based", pd.Series(x-self.anchor, dtype="Int64").where(inside))
        result.insert(0, "position_1based", pd.Series(x-(x > self.anchor)*self.size, dtype="Int64").mask(inside))
        return result

    def decorate(self, fig, item, first, last, rows):
        bands = []
        if item["kind"] != "INSERTION":
            bands.append((item["start"], item["end"], BAND))
        if self.size:
            bands.append((self.anchor+1, self.anchor+self.size, INSERT_BAND))
        for a, b, color in bands:
            if first <= b and last >= a:
                fig.add_vrect(x0=a-.5, x1=b+.5, line_width=0, fillcolor=color,
                              opacity=.8, layer="below", row="all", col=1,
                              exclude_empty_subplots=False)
        title = f"{item['chromosome']}  ·  GRCh38  ·  1-based (bp)"
        if self.size:
            # The numeric plot positions after the gap are not GRCh38 positions.
            ticks = np.unique(np.rint(np.linspace(first, last, 7)).astype(int))
            fig.update_xaxes(tickmode="array", tickvals=ticks, ticktext=[self.label(t) for t in ticks])
            copy = "Duplicated copy" if item["kind"] == "SV_DUP" else "Insertion"
            source = " · Blue: original copy" if item["kind"] == "SV_DUP" else ""
            title += f"{source} · Orange: {copy} (INS+1–{self.size:,})"
        fig.update_xaxes(range=[first,last], showgrid=False, tickformat=",.0f",
                         showexponent="none", tickfont=dict(size=11,color=MUTED))
        fig.update_xaxes(title_text=title, title_font_size=12, row=rows, col=1)
