"""RNA-seq score and coverage figures for interactive and batch use."""
import json
import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from ag2viewer.axis import TrackAxis, variant_bounds
from ag2viewer.detail import display_bounds
from ag2viewer.transcripts import transcript_label
from rna_threshold_figure import threshold_png
from viewer_style import (
    ALLELE_LINES,
    GAIN,
    GRID,
    INK,
    KINDS,
    LOSS,
    MUTED,
)


def coverage_chart(view, exons, transcript, item, symbol, strand, bounds, axis):
    fig = make_subplots(rows=3, cols=1, shared_xaxes=True, vertical_spacing=.065,
                        row_heights=[.11,.55,.34])
    lo, hi = bounds
    for a,b in axis.parts(exons[0][0], exons[-1][1]):
        fig.add_trace(go.Scatter(x=[a,b], y=[0,0], mode="lines",
                                 line=dict(color=INK,width=1), hoverinfo="skip",showlegend=False),row=1,col=1)
    for number,(start,end) in enumerate(exons,1):
        label = f"E{number if strand=='+' else len(exons)+1-number}"
        for a,b in axis.parts(start,end):
            fig.add_trace(go.Scatter(x=[a-.5,b+.5],y=[0,0],mode="lines",line=dict(color=INK,width=12),
                                     hovertemplate=f"{label}　{start:,}–{end:,}<extra></extra>",
                                     showlegend=False),row=1,col=1)
            if min(b,hi)-max(a,lo) > (hi-lo)*.035:
                fig.add_annotation(x=(max(a,lo)+min(b,hi))/2,y=0,text=label,
                                   showarrow=False,font=dict(color="white",size=10),row=1,col=1)
    locations = [axis.label(x) for x in view.index] if axis.size else None
    location = "%{customdata} · " if axis.size else ""
    for name, line in ALLELE_LINES.items():
        fig.add_trace(go.Scatter(x=view.index,y=view["rna_seq_"+name],name=name,mode="lines",
                                 line=line, legendrank=0 if name=="REF" else 1, connectgaps=False,
                                 customdata=locations, hovertemplate=f"{location}{name}　%{{y:.5f}}<extra></extra>"),row=2,col=1)
    delta = view.rna_seq_ALT-view.rna_seq_REF
    # Plotly closes filled polygons across gaps. Draw each retained span separately.
    for _, span in delta.dropna().groupby(delta.isna().cumsum()):
        for diff,color in [(span.clip(lower=0),GAIN),(span.clip(upper=0),LOSS)]:
            fig.add_trace(go.Scatter(x=span.index,y=diff,mode="lines",line=dict(color=color,width=1.2),
                                     fill="tozeroy",showlegend=False,hoverinfo="skip"),row=3,col=1)
    fig.add_trace(go.Scatter(x=view.index,y=delta,mode="lines",line=dict(width=1,color=INK),
                             name="ALT − REF",showlegend=False,connectgaps=False,
                             customdata=locations, hovertemplate=location+"ALT − REF　%{y:+.5f}<extra></extra>"),row=3,col=1)
    axis.decorate(fig, item, lo, hi, 3)
    fig.update_xaxes(ticks="outside")
    fig.update_yaxes(fixedrange=True,gridcolor=GRID,zerolinecolor="#CFD3DB")
    fig.update_yaxes(visible=False,range=[-1,1],row=1,col=1)
    fig.update_yaxes(title_text="Coverage",rangemode="tozero",row=2,col=1)
    fig.update_yaxes(title_text="ALT − REF",row=3,col=1)
    if delta.isna().all():
        fig.add_annotation(x=(lo+hi)/2,y=0,text="No paired bases in this interval",
                           showarrow=False,row=3,col=1)
    fig.update_layout(title=dict(text=f"{symbol} · RNA-seq coverage · {transcript} ({strand})",
                                 x=.012,font=dict(size=13,color=MUTED)),height=390,margin=dict(l=78,r=25,t=54,b=50),
                      legend=dict(orientation="h",y=1.02,yanchor="bottom",x=1,xanchor="right"),
                      hovermode="closest" if axis.size else "x unified",paper_bgcolor="white",plot_bgcolor="white",
                      font=dict(family="Arial, sans-serif",color=INK))
    fig.update_layout(template='none')
    return fig


class NoCoverage(ValueError):
    pass


def ranking(item):
    case = item["case"]
    pred = item.get("prediction")
    if pred:
        region = pred.genes
    else:
        summary = pd.read_csv(item["scores_file"], sep="\t", dtype={"input_id": str})
        region = summary.loc[(summary.input_id == case) & (summary.requested_condition == item["condition_id"])]
    region = region.dropna(subset=["rna_lfc"]).sort_values("rna_rank")
    loci = pred.loci if pred else pd.read_csv(item["directory"]/"gene-loci.tsv",sep="\t").set_index("gene_id")
    threshold = item["min_rna_abs_lfc"]
    passing = region.loc[region.rna_lfc.abs() >= threshold] if threshold is not None else region.iloc[:0]
    return region, passing, loci


def overview_png(item, region, passing, loci):
    return threshold_png(passing.join(loci, on="gene_id", validate="one_to_one"),
                         item["chromosome"], (item["start"], item["end"]), item["min_rna_abs_lfc"],
                         len(region), KINDS[item["kind"]], item["condition_label"])


def gene_transcripts(item, gene):
    pred = item.get("prediction")
    transcripts = (pred.transcripts if pred else json.loads(
        (item["directory"]/"transcripts.json").read_text(encoding="utf-8-sig"))).get(gene.gene_id, {})
    return transcripts


def coverage_figure(item, gene, locus, window, transcripts, tx, tags, scope):
    pred = item.get("prediction")
    variant_type = KINDS[item["kind"]]
    deletion = item["start"], item["end"]
    exons = transcripts[tx]
    window_start, window_end = map(int, window.split(":")[1].split("-"))
    lo, hi = display_bounds(locus.start1, locus.end1, "gene")
    lo, hi = max(window_start+1, lo), min(window_end, hi)
    left,right = deletion
    gene_lo,gene_hi=lo,hi
    if scope=="変異周辺":
        plot_lo, plot_hi = variant_bounds(item)
        plot_lo, plot_hi = max(window_start+1, plot_lo), min(window_end, plot_hi)
        lo,hi=min(lo,plot_lo),max(hi,plot_hi)
    else:
        plot_lo,plot_hi=lo,hi
    pos = np.arange(lo,hi+1)
    # Both allele arrays start at the same reference base. After the SV, ALT
    # offsets advance by the inserted length or retreat by the deleted length.
    is_dup = variant_type=="タンデム重複"
    if pred:
        bases = pd.DataFrame(pred.coverage(pos,locus.strand),index=pos)
        if bases.isna().all().all():
            raise NoCoverage("この条件・鎖に対応する observed ENCODE total RNA-seq paired-end トラックはありません。")
    else:
        ref_index = pos-1-window_start
        changed = (left<=pos)&(pos<=right)
        size = right-left+1
        alt_index = ref_index+(pos>right)*(size if is_dup else -size)
        with np.load(item["directory"]/"observed-rna.npz") as saved:
            ref = saved["REF"+locus.strand][ref_index]
            native = saved["ALT"+locus.strand]
            valid = (alt_index>=0)&(alt_index<len(native))
            if not is_dup:
                valid &= ~changed
            alt = np.full(len(pos),np.nan)
            alt[valid] = native[alt_index[valid]]
        bases = pd.DataFrame({"rna_seq_REF":ref,"rna_seq_ALT":alt},index=pos)
    # Bin only the figure, preserving deletion boundaries and full-resolution table values.
    view=bases.loc[plot_lo:plot_hi]
    if view.empty:
        raise NoCoverage("この範囲は予測窓外です。")
    axis = TrackAxis.for_view(item, view)
    view = axis.expand(view, item, locus.strand, window_start=window_start)
    plot_lo, plot_hi = int(view.index[0]), int(view.index[-1])
    width = math.ceil(len(view)/2400)
    x = view.index.to_numpy()
    # Never average an inserted base with a reference base, even in a wide view.
    cuts = [left, right+1]
    if axis.size:
        cuts += [axis.anchor+1, axis.anchor+axis.size+1]
    segment = np.searchsorted(sorted(cuts), x, side="right")
    chart = view.assign(position=x).groupby([segment,(x-plot_lo)//width]).mean().set_index("position")
    bases=bases.loc[gene_lo:gene_hi]
    figure = coverage_chart(chart, exons, transcript_label(tx, tags), item, gene.gene_name,
                            locus.strand, (plot_lo, plot_hi), axis)
    return figure, bases, width, axis
