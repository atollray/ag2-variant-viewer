"""Shared, full-resolution splicing preparation and Plotly rendering."""
import json
from dataclasses import dataclass
from functools import lru_cache
from html import escape

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from viewer_style import (
    ALLELE_LINES,
    ALT,
    GAIN,
    GRID,
    INK,
    KINDS,
    LOSS,
    MUTED,
    REF,
    variant_label,
)

from .axis import TrackAxis, variant_bounds
from .detail import display_bounds, extend_tracks, transcript_tags
from .junctions import MIN_SIGNAL, draw_junctions, layout_junctions
from .splice_sites import (
    EXTRA_PEAK_MIN,
    layout_site,
    mark_changes,
    signed_lines,
    signed_stems,
    site_changes,
)
from .transcripts import MANE, Selection, recommend

REGIONS = {"gene": "遺伝子全体", "focus": "注目部位周辺", "variant": "変異周辺"}
MODES = {"delta": "ALT − REF", "alleles": "REF / ALT"}


class NoTrackData(ValueError):
    pass


TRACKS = {"donor": "Donor probability", "acceptor": "Acceptor probability",
          "splice_site_usage": "Splice site usage", "rna_seq": "RNA-seq coverage"}


def tracks_figure(bases, annotation, delta, label_mode, item, donor, acceptor, axis, maximum, changes):
    first, last = int(bases.index.min()), int(bases.index.max())
    chrom, gene, strand = item["chromosome"], item["splice_gene"], item["strand"]
    start1, end1 = item["start"], item["end"]
    condition_label = item["condition_label"]
    band = variant_label(KINDS[item["kind"]])
    rows, row_height, below, labeled, total = layout_junctions(
        annotation["junctions"], axis, first, last, maximum, label_mode, focus=(donor, acceptor))
    sites = ("donor", "acceptor")
    layouts = {key: layout_site(changes, key, axis, bases.index, label_mode) for key in sites} if delta else {}
    site_heights = [layouts[key].height for key in sites] if delta else [60, 60]
    transcripts = annotation["transcripts"]
    tags = annotation.get("tags", {})
    heights = [20 * (1 + len(transcripts)), row_height, row_height, *site_heights, 70, 85]
    plot_height = sum(heights) + 6*14
    fig = make_subplots(rows=7, cols=1, shared_xaxes=True, vertical_spacing=14/plot_height,
                        row_heights=heights)

    def mark(row, x, y, message, **style):
        fig.add_annotation(row=row, col=1, x=x, y=y, text=message, showarrow=False, **style)

    def row_title(row, title):
        suffix = "" if row == 1 else str(row)
        fig.add_annotation(xref="paper", x=-.018, yref=f"y{suffix} domain", y=.55,
                           text=title, xanchor="right", showarrow=False, align="right",
                           font=dict(size=13, color=INK))

    heading = "GENCODE v46"
    if any(tags.get(t) == MANE for t in transcripts):
        heading += " · ★ MANE"
    fig.add_annotation(xref="paper", x=0, xanchor="right", xshift=-8, yref="y", y=2,
                       text=heading, showarrow=False, font=dict(size=11, color=MUTED))
    for i, (name, exons) in enumerate(transcripts.items()):
        y = 1-i
        prefix = "★ " if tags.get(name) == MANE else ""
        fig.add_annotation(xref="paper", x=0, xanchor="right", xshift=-8, yref="y", y=y,
                           text=prefix + escape(name), showarrow=False, font=dict(size=11, color=INK))
        for a,b in axis.parts(exons[0][0], exons[-1][1]):
            fig.add_trace(go.Scatter(x=[a,b], y=[y,y], mode="lines",
                                     line=dict(color=MUTED, width=1), hoverinfo="skip"), row=1, col=1)
        for start, end in exons:
            for a,b in axis.parts(start,end):
                fig.add_trace(go.Scatter(x=[a-.5,b+.5], y=[y,y], mode="lines",
                                         line=dict(color=INK, width=8), name=name,
                                         hovertemplate=f"{name}<br>exon {start:,}–{end:,}<extra></extra>"),
                              row=1, col=1)
    fig.update_yaxes(range=[1.5-len(transcripts),2.5], visible=False, row=1, col=1)
    draw_junctions(fig, rows, axis, row_height, below, row_title)
    locations = [axis.label(x) for x in bases.index] if axis.size else None
    coordinate = "%{customdata}" if axis.size else "%{x:,.0f}"
    for row,(key,title) in enumerate(TRACKS.items(),4):
        is_site = key in sites
        if delta and is_site:
            title = f"{key.title()} gain / loss"
        row_title(row, title)
        ref, alt = bases[key+"_REF"], bases[key+"_ALT"]
        points = {"splice_site_usage":[donor,acceptor]}
        if delta:
            diff = alt - ref
            segments = signed_lines if key == 'rna_seq' else signed_stems
            for x, y, color in segments(bases.index, diff):
                fig.add_trace(go.Scatter(x=x, y=y, mode="lines", line=dict(color=color,width=2),
                                         connectgaps=False, hoverinfo="skip"), row=row, col=1)
            # Hover only at real bases, never on interpolated zero crossings or stem bases.
            fig.add_trace(go.Scatter(x=bases.index, y=diff, mode="markers", marker=dict(opacity=0),
                          customdata=locations, name="ALT − REF",
                          hovertemplate=f"{title} · ALT − REF<br>{chrom}:{coordinate}<br>%{{y:+.6f}}<extra></extra>"),
                          row=row,col=1)
            if is_site:
                mark_changes(fig, row, layouts[key])
        else:
            points.update(donor=[donor], acceptor=[acceptor])
            for name, line in ALLELE_LINES.items():
                fig.add_trace(go.Scatter(x=bases.index, y=bases[f"{key}_{name}"], mode="lines", name=name,
                              line=line, connectgaps=False, customdata=locations,
                              hovertemplate=f"{title} · {name}<br>{chrom}:{coordinate}<br>%{{y:.6f}}<extra></extra>"),
                              row=row,col=1)
        for pos in points.get(key,[]) if label_mode != "none" else []:
            if pos is None:
                continue
            pos = axis.x(pos)
            if pos not in bases.index or not np.isfinite(alt[pos]) or not np.isfinite(ref[pos]):
                continue
            y = alt[pos]-ref[pos] if delta else ref[pos]
            s = f"{y:+.3f}" if delta else f"{ref[pos]:.3f} → {alt[pos]:.3f}"
            color = (GAIN if y > 0 else LOSS if y < 0 else MUTED) if delta else REF
            fig.add_trace(go.Scatter(x=[pos], y=[y], mode="markers", marker=dict(
                          color=color,size=6), hoverinfo="skip"),row=row,col=1)
            is_donor = donor is not None and pos == axis.x(donor)
            mark(row,pos,y,s,xanchor="right" if is_donor else "left",
                 xshift=-6 if is_donor else 6, yanchor="bottom",
                 font=dict(color=color if delta else INK,size=11), bgcolor="rgba(255,255,255,.85)")
        if key!="rna_seq" and not (delta and is_site):
            fig.update_yaxes(range=[-1.22,1.22] if delta else [-.05,1.28],
                             tickvals=[-1,0,1] if delta else [0,1],row=row,col=1)
    fig.update_yaxes(showgrid=True,gridcolor=GRID,zerolinecolor="#CFD3DB",
                     tickfont=dict(size=10,color=MUTED),fixedrange=True)
    axis.decorate(fig, item, first, last, 7)
    extra = [label for layout in layouts.values() for change, _, label in layout.points if change.additional]
    title = f"{gene} · Allele-specific tracks"
    if extra:
        printed = sum(label is not None for label in extra)
        title += f"   ·   ○ Additional site peaks |Δ| ≥ {EXTRA_PEAK_MIN:.2f} ({printed}/{len(extra)} labeled)"
    fig.update_layout(height=plot_height+115,margin=dict(l=145,r=26,t=60,b=55),showlegend=False,
                      title=dict(text=title,x=.012,xanchor="left",y=.99,
                                 font=dict(size=14,color=MUTED)),
                      font=dict(family="Arial, sans-serif",color=INK),
                      plot_bgcolor="white",paper_bgcolor="white",dragmode="zoom",
                      hovermode="closest")
    ref_line = "━" if delta else "┄"
    legend = (f'<span style="color:{REF}"><b>{ref_line} REF</b></span>   '
              f'<span style="color:{ALT}"><b>━ ALT</b></span>   '
              f'■ {band} {start1:,}–{end1:,} · {condition_label} ({strand})')
    if delta:
        legend += (f'   ALT − REF   <span style="color:{GAIN}"><b>▲ Gain</b></span>'
                   f'   <span style="color:{LOSS}"><b>▼ Loss</b></span>')
    if axis.size:
        note = "○ ALT anchor · internal junction position unresolved"
        if not item.get("prediction"):
            note += "   |   Inserted copy: RNA-seq only"
        fig.add_annotation(xref="paper",yref="paper",x=1,y=1,xanchor="right",yanchor="bottom",
                           yshift=30,text=note,showarrow=False,font=dict(size=11,color=MUTED))
    fig.add_annotation(xref="paper",yref="paper",x=0,y=1,xanchor="left",yanchor="bottom",
                       yshift=9,text=legend,showarrow=False,font=dict(size=12,color=MUTED))
    if labeled < total:
        fig.add_annotation(xref="paper", yref="paper", x=1, y=1, xanchor="right", yanchor="bottom",
                           yshift=9, text=f"Junction labels: {labeled} of {total} · all eligible arcs shown",
                           showarrow=False, font=dict(size=11, color=MUTED))
    fig.update_layout(template='none')
    return fig, labeled, total


def read_joint(src):
    stamps = tuple((src / name).stat().st_mtime_ns for name in ("tracks.npz", "junctions.json"))
    return _read_joint(src, stamps)


@lru_cache(maxsize=2)
def _read_joint(src, stamps):
    with np.load(src/"tracks.npz") as data:
        frame = pd.DataFrame({k:data[k] for k in data.files if k!="pos"},index=data["pos"])
    frame.index.name="position_1based"
    junctions=pd.DataFrame(json.loads((src/"junctions.json").read_text(encoding="utf-8-sig")),
                           columns=["left","right","donor","acceptor","REF","ALT"]).astype(
                               {"left":"int64","right":"int64","donor":"int64","acceptor":"int64","REF":"float64","ALT":"float64"})
    junctions["ALT − REF"]=junctions.ALT-junctions.REF
    return frame,junctions


def display_points(frame, anchors, axis):
    # Keep actual genomic positions, including extrema of each basewise track
    # and of its signed change. The full-resolution table is used for export.
    if len(frame)<=8000:
        return frame
    values=frame.copy()
    for key in TRACKS:
        values[key+"_delta"]=values[key+"_ALT"]-values[key+"_REF"]
    bins=np.arange(len(frame))//int(np.ceil(len(frame)/400))
    if axis.size:
        bins = bins*3 + np.searchsorted([axis.anchor, axis.anchor+axis.size], frame.index)
    # An all-missing bin keeps a missing point from the original frame.
    minima=values.fillna(np.inf).groupby(bins).idxmin()
    maxima=values.fillna(-np.inf).groupby(bins).idxmax()
    indices=np.concatenate([minima.to_numpy().ravel(),maxima.to_numpy().ravel()])
    keep=set(indices[np.isfinite(indices)].astype(int))
    keep.update(v for v in anchors if v in frame.index)
    keep.update([frame.index[0],frame.index[-1]])
    return frame.loc[sorted(keep)]


@dataclass
class SplicingData:
    item: dict
    frame: pd.DataFrame
    junctions: pd.DataFrame
    variant_frame: pd.DataFrame | None
    tx: dict
    tags: dict
    selection: Selection
    changes: list
    partial: bool
    focus: pd.Series | None
    donor: int | None
    acceptor: int | None
    scopes: dict
    maximum: float


@dataclass
class Region:
    view: pd.DataFrame
    junctions: pd.DataFrame
    axis: TrackAxis
    expanded: pd.DataFrame
    draw: pd.DataFrame
    annotation: dict


def prepare_splicing(item):
    """Select the focus, transcripts and common scale once for every region."""
    pred=item.get("prediction")
    if pred:
        locus = pred.loci.loc[item["splice_id"]]
        tx = pred.transcripts.get(item["splice_id"], {})
    else:
        loci = pd.read_csv(item["directory"]/"gene-loci.tsv", sep="\t").set_index("gene_id")
        locus = loci.loc[item["splice_id"]]
        tx=json.loads((item["directory"]/"transcripts.json").read_text(encoding="utf-8-sig")).get(item["splice_id"], {})
    gene_bounds = display_bounds(locus.start1, locus.end1, "gene")
    variant_frame = None
    if pred:
        frame = pred.splice_frame(item, gene_bounds)
        junctions = pred.junctions(item["strand"], pred.req.start+1, pred.req.end)
    else:
        frame, junctions = read_joint(item["tracks_directory"])
        local = item["tracks_directory"]/"sv-region"
        if (local/"tracks.npz").is_file():
            variant_frame, regional = read_joint(local)
            junctions = pd.concat([junctions, regional], ignore_index=True).drop_duplicates(subset=["left","right"])
    if frame.empty:
        raise NoTrackData("この遺伝子は予測窓の範囲外です。")
    changes = site_changes(frame, int(locus.start1), int(locus.end1), include_extra=True)
    partial = frame.index[0] > locus.start1 or frame.index[-1] < locus.end1
    # Keep the focus anchored to the original gene neighborhood as the display expands.
    focus_lo, focus_hi = int(locus.start1) - 90, int(locus.end1) + 90
    paired = junctions.loc[(junctions.left >= focus_lo) & (junctions.right <= focus_hi)].dropna(subset=["ALT − REF"])
    # Choose the largest paired absolute change; a missing junction has no delta.
    focus=paired.loc[paired["ALT − REF"].abs().idxmax()] if len(paired) else None
    donor=int(focus.donor) if focus is not None else None
    acceptor=int(focus.acceptor) if focus is not None else None
    tags = transcript_tags(item, item["splice_id"])
    pair = (int(focus.left), int(focus.right)) if focus is not None else None
    if focus is not None:
        left, right = int(focus.left), int(focus.right)
    else:
        core = frame.loc[focus_lo:focus_hi]
        if core.empty:
            core = frame
        diff = (core.splice_site_usage_ALT - core.splice_site_usage_REF).abs().dropna()
        left = right = int(diff.idxmax()) if len(diff) else int(core.index[len(core)//2])
    scopes = {"遺伝子全体": gene_bounds, "変異周辺": variant_bounds(item),
              "注目部位周辺": display_bounds(left, right, "junction")}
    # Fix one scale across the union of all selectable regions and both alleles.
    eligible = np.logical_or.reduce([(junctions.right >= a) & (junctions.left <= b)
                                     for a,b in scopes.values()])
    maximum = junctions.loc[eligible, ["REF","ALT"]].fillna(0).to_numpy().max(initial=0)
    return SplicingData(item, frame, junctions, variant_frame, tx, tags,
                        recommend(tx, tags, item, pair), changes, partial, focus,
                        donor, acceptor, scopes, maximum)


def prepare_region(data, scope, transcripts=None):
    """Retain the full table for downloads and separate display points for both modes."""
    item, frame, junctions = data.item, data.frame, data.junctions
    tx, tags, variant_frame = data.tx, data.tags, data.variant_frame
    donor, acceptor, focus = data.donor, data.acceptor, data.focus
    pred, strand, changes = item.get("prediction"), item["strand"], data.changes
    if transcripts is None:
        transcripts = data.selection.recommended
    lo, hi = data.scopes[scope]
    if pred:
        lo, hi = max(lo, pred.req.start + 1), min(hi, pred.req.end)
    if lo < frame.index[0] or hi > frame.index[-1]:
        if pred:
            frame = pred.splice_frame(item, (lo, hi))
        elif variant_frame is not None:
            if scope == "変異周辺":
                frame = extend_tracks(variant_frame, frame)
            else:
                frame = extend_tracks(frame, variant_frame)
    view = frame.loc[lo:hi]
    if view.empty:
        raise NoTrackData("この範囲の塩基別予測は保存されていません。")
    jview=junctions[(junctions.right>=view.index.min())&(junctions.left<=view.index.max())]
    shown=jview.loc[jview[["REF","ALT"]].ge(MIN_SIGNAL).any(axis=1)]
    if focus is not None:
        matching=jview[(jview.donor==donor)&(jview.acceptor==acceptor)]
        shown=pd.concat([shown,matching]).drop_duplicates(subset=["left","right"])
    annot={"transcripts":{t:tx[t] for t in transcripts}, "tags":tags,
           "junctions":shown.astype(object).where(shown.notna(),None).to_dict("records")}
    start,end=item["start"],item["end"]
    axis = TrackAxis.for_view(item, view)
    expanded = axis.expand(view, item, strand)
    anchors = [axis.x(p) for p in [donor,acceptor,start-1,start,end,end+1] if p is not None]
    anchors.extend(axis.x(c.position) for c in changes if c.position is not None)
    if axis.size:
        anchors.extend([axis.anchor, axis.anchor+1, axis.anchor+axis.size, axis.x(axis.anchor+1)])
    draw = display_points(expanded, anchors, axis)
    return Region(view, jview, axis, expanded, draw, annot)


def splicing_figure(data, region, delta=True, labels="auto"):
    return tracks_figure(region.draw, region.annotation, delta, labels, data.item,
                         data.donor, data.acceptor, region.axis, data.maximum, data.changes)
