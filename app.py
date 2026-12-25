"""Browse prepared allele-specific RNA and splicing predictions."""
from html import escape
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

from ag2viewer.axis import TrackAxis, variant_bounds
from ag2viewer.junctions import MIN_SIGNAL, PNG_WIDTH, draw_junctions, layout_junctions
from ag2viewer.cache import Cache, cache_directory
from ag2viewer.splice_sites import (EXTRA_PEAK_MIN, change_card, layout_site, mark_changes,
                                    signed_lines, signed_stems, site_changes)
from ag2viewer.detail import Prediction, display_bounds, extend_tracks, transcript_tags
from ag2viewer.transcripts import MANE, ordered_ids, recommend, transcript_label
from ag2viewer.acquire import acquire, raw_panel
from ag2viewer.run import OUTPUTS
from viewer_style import KINDS, variant_label
from rna import show_rna
from viewer_style import ALLELE_LINES, REF, ALT, INK, MUTED, GAIN, LOSS, GRID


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
    return fig, labeled, total


st.set_page_config(page_title="SV詳細 | アレル別トラック", layout="wide")
st.html("""<style>
header[data-testid="stHeader"]{background:white}
.stMainBlockContainer{max-width:1290px;padding:4.4rem 3.4rem 3rem}
.mast{border-top:1px solid #e6e8ee;padding-top:8px;color:#676c78;font:500 12px/1.45 Arial,sans-serif}
.hero{display:flex;align-items:baseline;gap:10px;flex-wrap:wrap;margin:2px 0}
.symbol,.variant{font:600 18px/1.4 Arial,Meiryo,sans-serif;color:#31333f}
.meta,.summary small{color:#656a76;font-size:12px}
.summaries,.site-cards{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px 0}
.summary{padding:0 14px;color:#31333f;font-size:13px;line-height:1.55;font-variant-numeric:tabular-nums}
.summary+.summary{border-left:1px solid #e6e8ef}
.summary:first-child{padding-left:0}.summary:last-child{padding-right:0}
.summary strong{font:600 16px/1.4 Arial,sans-serif}
.splice-head,.site-title{display:flex;align-items:baseline;justify-content:space-between;gap:4px 12px;flex-wrap:wrap}
.splice-head strong{font-size:19px}
.splice-score{display:flex;align-items:baseline;gap:3px 18px;flex-wrap:wrap;font-size:15px;color:#525764;font-variant-numeric:tabular-nums}
.splice-score span{white-space:nowrap}
.splice-score .total{color:#31333f;font-weight:600;border-right:1px solid #d6dae2;padding-right:18px}
.splice-score b{font-size:16px;font-weight:500;color:#31333f;margin-left:4px}
.splice-score .total b{font-size:20px;font-weight:700}
.site-title{margin:10px 0 5px;font-size:12px;font-weight:400;color:#656a76}
@media(max-width:500px){.splice-score{column-gap:12px}.splice-score .total{width:100%;border:0}}
.site-cards{grid-template-columns:repeat(4,minmax(0,1fr));margin-top:8px}
.site-card{display:grid;grid-template-columns:auto auto;justify-content:space-between;align-items:baseline;gap:2px 6px}
.site-card b{font:500 13px Arial,sans-serif}
.site-values{display:contents}
.site-values strong,.site-card small{text-align:right}
.site-values span{font-size:12px;color:#525764}
.ref{color:#0068c9}.alt{color:#c22929}.arrow{color:#858994;font-size:13px;margin:0 6px}
@media(max-width:1090px){
.site-cards{grid-template-columns:repeat(2,minmax(0,1fr))}
.site-card:nth-child(odd){border-left:0;padding-left:0}.site-card:nth-child(even){padding-right:0}
}
@media(max-width:530px){.site-cards{grid-template-columns:1fr}.site-cards .site-card{border:0;padding:0}}
.stMain h3{font-size:1.1rem;font-weight:600}.stMain [data-testid="stCaptionContainer"] p{color:#656a76;font-size:.78rem;line-height:1.45}
@media(max-width:750px){.stMainBlockContainer{padding:4rem .9rem 1.5rem}.summaries{grid-template-columns:1fr;gap:6px}.summaries .summary{border:0;padding:0}}
</style>""")
def splicing_page():
    pred = current.get("prediction")
    if pred and not any(pred.status.get(n,(False,))[0] for n in OUTPUTS[1:]):
        raw_panel(pred, OUTPUTS[1:])
        return
    if pred and "splice_id" not in current:
        st.info("遺伝子別の統合図には、スプライシングスコアを含む summary と対応する GENCODE v46 注釈が必要です。")
    else:
        show_joint_tracks(current)
    if pred:
        raw_panel(pred, OUTPUTS[1:])


def rna_page():
    show_rna(current)
    if "prediction" in current:
        raw_panel(current["prediction"], ["RNA_SEQ"])




@st.cache_data
def read_joint(src):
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


def junction_card(label, ref, alt, location, *, usage=False):
    def render(value, allele):
        if pd.isna(value):
            return "欠測"
        if usage:
            return f"{value:.2%}"
        return f"{value:.6f}" if allele=="ALT" or abs(value)<.01 else f"{value:.3f}"

    change=""
    if pd.notna(ref) and pd.notna(alt):
        if usage:
            change=f"　·　{(alt-ref)*100:+.2f} ポイント"
        elif ref>0:
            change=f"　·　{(alt/ref-1):+.3%}"
    return (f'<div class="summary">{label}<br><strong><span class="ref">{render(ref,"REF")}</span>'
            f'<span class="arrow">→</span><span class="alt">{render(alt,"ALT")}</span></strong>'
            f'<br><small>{location}{change}</small></div>')


def reset_transcripts(key, recommended):
    st.session_state[key] = recommended


def select_transcripts(item, tx, tags, focus, case):
    if not tx:
        st.caption("GENCODE v46 の転写産物の注釈がありません。")
        return []
    selection = recommend(tx, tags, item, focus)
    key = f"splice_tx_multi_{case}_{item['splice_id']}"
    if key not in st.session_state or not set(st.session_state[key]).issubset(tx):
        reset_transcripts(key, selection.recommended)
    selected = st.session_state[key]
    summary = f"転写産物（GENCODE v46）　{len(selected)} / {len(tx)} 本を表示"
    if focus is not None:
        if not selection.exact:
            summary += "　·　注目接合に一致する注釈なし"
        elif selection.exact.intersection(selected):
            summary += "　·　注目接合に一致"
        else:
            summary += "　·　注目接合に一致する転写産物は未選択"
    options = list(dict.fromkeys(selection.recommended + ordered_ids(tx, tags)))
    with st.expander(summary, type="compact", key=f"{key}_panel"):
        with st.container(horizontal=True, vertical_alignment="center"):
            chosen = st.multiselect("転写産物（GENCODE v46）", options, key=key,
                                    format_func=lambda t: transcript_label(t, tags, selection.matches.get(t)),
                                    label_visibility="collapsed", placeholder="転写産物を選択")
            st.button("推奨に戻す", key=f"{key}_reset", on_click=reset_transcripts,
                      args=(key, selection.recommended), disabled=selected == selection.recommended)
        st.caption("MANE Select（なければ Ensembl Canonical）を優先し、注目接合とその接合相手、"
                   "変異とエクソンの位置関係が異なるものを追加します。"
                   "接合の一致は隣接エクソンの両端で判定します。")
    return chosen


def show_joint_tracks(item):
    case=item.get("widget_id",item["case"])
    pred=item.get("prediction")
    if pred:
        locus = pred.loci.loc[item["splice_id"]]
        tx = pred.transcripts.get(item["splice_id"], {})
    else:
        loci = pd.read_csv(item["directory"]/"gene-loci.tsv", sep="\t").set_index("gene_id")
        locus = loci.loc[item["splice_id"]]
        tx=json.loads((item["directory"]/"transcripts.json").read_text(encoding="utf-8-sig")).get(item["splice_id"], {})
    gene_bounds = display_bounds(locus.start1, locus.end1, "gene")
    if pred:
        frame = pred.splice_frame(item, gene_bounds)
        junctions = pred.junctions(item["strand"], pred.req.start+1, pred.req.end)
    else:
        frame, junctions = read_joint(item["tracks_directory"])
        local = item["tracks_directory"]/"sv-region"
        variant_frame = None
        if (local/"tracks.npz").is_file():
            variant_frame, regional = read_joint(local)
            junctions = pd.concat([junctions, regional], ignore_index=True).drop_duplicates(subset=["left","right"])
    if frame.empty:
        st.info("この遺伝子は予測窓の範囲外です。")
        return
    missing = [name for name in TRACKS if frame[[name+"_REF",name+"_ALT"]].isna().all().all()]
    if missing:
        st.caption("対応する observed トラックが未取得または欠測です（"+", ".join(missing)+"）。")
    chrom,strand=item["chromosome"],item["strand"]
    gene=item["splice_gene"]
    sites, usage, junc = item["components"]
    changes = site_changes(frame, int(locus.start1), int(locus.end1), include_extra=True)
    partial = frame.index[0] > locus.start1 or frame.index[-1] < locus.end1
    extent = "遺伝子内の保存範囲のみ" if partial else "遺伝子内"
    st.html(
        f'<div class="splice-head"><strong>{escape(gene)}　スプライシング予測</strong>'
        f'<div class="splice-score"><span class="total">統合スコア <b>{item["splice"]:.3f}</b></span>'
        f'<span>部位 <b>{sites:.3f}</b></span><span>使用率 <b>{usage:.3f}</b></span>'
        f'<span>接合 <b>{junc:.3f}</b></span></div></div>'
        f'<div class="meta">{escape(chrom)}:{item["start"]:,}–{item["end"]:,}　·　GRCh38　·　'
        f'{escape(item["condition_label"])}　·　{escape(strand)} 鎖</div>'
        f'<div class="site-title"><span>部位確率の最大変化（{extent}）</span>'
        '<span>ALT − REF　·　両アレルを比較できる塩基のみ</span></div>'
        '<div class="site-cards">'+''.join(change_card(c, chrom) for c in changes if not c.additional)+'</div>')
    # Keep the focus anchored to the original gene neighborhood as the display expands.
    focus_lo, focus_hi = int(locus.start1) - 90, int(locus.end1) + 90
    paired = junctions.loc[(junctions.left >= focus_lo) & (junctions.right <= focus_hi)].dropna(subset=["ALT − REF"])
    # Choose the largest paired absolute change; a missing junction has no delta.
    focus=paired.loc[paired["ALT − REF"].abs().idxmax()] if len(paired) else None
    donor=int(focus.donor) if focus is not None else None
    acceptor=int(focus.acceptor) if focus is not None else None
    with st.expander("注目接合のシグナル・使用率", type="compact"):
        if focus is not None:
            cards=[junction_card("注目接合のシグナル",focus.REF,focus.ALT,"REF → ALT")]
            for label,pos in [("Donor 使用率",donor),("Acceptor 使用率",acceptor)]:
                cards.append(junction_card(label,frame.at[pos,"splice_site_usage_REF"],
                                           frame.at[pos,"splice_site_usage_ALT"],f"{chrom}:{pos:,}",usage=True))
            st.html('<div class="summaries">'+"".join(cards)+'</div>')
        else:
            st.caption("両アレルで比較できる接合がありません。")
        st.caption("注目接合は接合シグナルの絶対差で選ぶため、部位確率の最大変化点と一致しない場合があります。"
                   "統合スコア = 部位 + 使用率 + 接合 / 5。")
    tags = transcript_tags(item, item["splice_id"])
    pair = (int(focus.left), int(focus.right)) if focus is not None else None
    transcripts = select_transcripts(item, tx, tags, pair, case)
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        scope=st.radio("表示範囲",["遺伝子全体","注目部位周辺","変異周辺"],horizontal=True,key=f"splice_scope_{case}")
        mode = st.segmented_control("塩基別トラック", ["REF / ALT", "ALT − REF"],
                                    default="ALT − REF", required=True, key="splice_joint_mode")
        label_modes = {"自動": "auto", "すべて": "all", "なし": "none"}
        label_choice = st.segmented_control("数値表示", list(label_modes), default="自動", required=True,
                                            key="splice_joint_label_mode",
                                            help="自動では表示範囲ごとに配置を計算し、密集時だけ接合と追加ピークの数値を絞ります。弧とピークの印は残ります。")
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
    lo, hi = scopes[scope]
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
        st.info("この範囲の塩基別予測は保存されていません。")
        return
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
    fig, labeled, total = tracks_figure(draw, annot, mode=="ALT − REF", label_modes[label_choice],
                                        item, donor, acceptor, axis, maximum, changes)
    st.plotly_chart(fig,theme=None,width="stretch",config={"displaylogo":False,
                    "toImageButtonOptions":{"filename":f"{item['case']}_{gene}_splicing",
                                            "width":PNG_WIDTH,"height":fig.layout.height,"scale":2}})
    if mode == "ALT − REF":
        st.caption("青緑は増加、紫は低下。▲▼は遺伝子内の最大変化点。"
                   f"○はそれ以外で |ALT − REF| ≥ {EXTRA_PEAK_MIN:.2f} の局所ピークです（表示用の基準）。"
                   "Gain は部位確率の上昇を示し、新しい接合の成立を意味しません。")
    if labeled < total:
        st.caption(f"接合の数値は {total} 組中 {labeled} 組を表示。注目接合と、REF・ALTの差が大きい接合を優先しています。")
    st.caption("弧の高さは log(1 + シグナル)。REF・ALTと3つの表示範囲で尺度を共通にし、数値は元の値を表示。"
               "表示範囲に重なる接合のうち、各アレルのシグナルが0.5以上の弧をすべて表示。"
               "弧の下の数値は0.5未満の値。注目接合は、遺伝子範囲±90 bp内に両端があり、両アレルに値がある接合のうち絶対差最大の1組。"
               "表示は保存範囲内。広域描画では区画ごとに極値を保持。")
    if axis.size:
        source = "水色は重複元。" if item["kind"]=="SV_DUP" else ""
        st.caption(f"{source}オレンジは挿入された {axis.size:,} bp。REFと差分は欠測。"
                   "挿入内の接合端は参照座標に集約されるため、ALT弧の白丸は挿入点を示し、内部の位置は特定できません。")
        if not pred:
            st.caption("旧形式の保存データでは、追加コピー内はRNA-seq被覆のみ保存されています。")
    elif item["kind"]=="SV_DEL":
        st.caption("欠失区間に対応するALTの塩基別値は欠測。")
    panel=st.expander("接合の数値・塩基別予測の保存",key=f"splice_values_{case}",on_change="rerun")
    if panel.open:
        with panel:
            key = f"splice_position_{case}_{scope}"
            if axis.size and st.toggle("挿入配列内の位置を指定", key=key+"_inside"):
                pos = axis.anchor + st.number_input("挿入配列内（INS+、1-based）", min_value=1,
                                                    max_value=axis.size, step=1, key=key+"_offset")
            else:
                ref_pos = st.number_input(f"参照座標（{chrom}、1-based）",min_value=int(view.index.min()),
                                          max_value=int(view.index.max()),value=donor if donor in view.index else int(view.index.min()),
                                          step=1,key=key)
                pos = axis.x(ref_pos)
            values=pd.DataFrame({a:[expanded.at[pos,k+"_"+a] for k in TRACKS] for a in ["REF","ALT"]},
                                index=list(TRACKS.values()))
            values["ALT − REF"]=values.ALT-values.REF
            st.dataframe(values.style.format("{:.6f}",na_rep="欠測"))
            st.caption("座標は1-basedのエクソン側の端。空欄は該当アレルの接合値が返っていないもの。")
            st.dataframe(jview.sort_values("ALT − REF",key=lambda s:s.abs(),ascending=False),hide_index=True)
            st.download_button("表示範囲の接合表を保存",jview.to_csv(sep="\t",index=False,na_rep="NA"),
                               file_name=f"{item['case']}_{gene}_junctions.tsv")
            st.download_button("表示範囲の1 bpデータを保存",axis.export(expanded).to_csv(sep="\t",na_rep="NA",index=not axis.size),
                               file_name=f"{item['case']}_{gene}_tracks.tsv")


cache = Cache(cache_directory())
def get_page():
    acquire(cache, rna, splice)

get = st.Page(get_page, title="Get prediction", default=True)
rna = st.Page(rna_page, title="RNA_SEQ gene", url_path="rna")
splice = st.Page(splicing_page, title="Splicing", url_path="splicing")
page = st.navigation([get,rna,splice], position="top")
if page.url_path == get.url_path:
    page.run()
    st.stop()

catalog_path = os.getenv("AG2_VIEWER_CATALOG")
catalog = {}
try:
    path = Path(catalog_path).expanduser() if catalog_path else None
    archive = json.loads(path.read_text(encoding="utf-8-sig")) if path else {"variants": []}
    for entry in archive["variants"]:
        case = entry["case"]
        if case in catalog or entry["kind"] not in ("SV_DEL", "SV_DUP"):
            raise ValueError("変異 ID の重複、または未対応の変異種別です。")
        item = dict(entry)
        for field in ("directory", "tracks_directory", "scores_file"):
            item[field] = path.parent / entry[field]
        for field in ("condition_id", "condition_label", "model", "min_rna_abs_lfc"):
            item[field] = archive[field]
        catalog[case] = item
except (OSError, ValueError, KeyError, TypeError) as exc:
    st.error(f"カタログを読み込めませんでした。{exc}")
for key, variant, condition in cache.library():
    catalog[key, variant] = {"label": f"{variant}　·　{condition}　·　取得済み ({key[:8]})"}
if not catalog:
    st.info("表示対象の変異がありません。Get prediction で予測を取得するか、保存済みカタログを設定してください。")
    st.stop()


def case_label(case):
    item=catalog[case]
    if "label" in item:
        return item["label"]
    kind="重複" if item["kind"]=="SV_DUP" else "欠失"
    return (f"{item['splice_gene']}　·　{kind} {item['end']-item['start']+1:,} bp　·　"
            f"Splicing {item['splice']:.2f}　／　RNA {item['top_gene']} {item['lfc']:+.2f}　·　{case}")


requested = st.session_state.pop("open_entry",None)
desired = requested or st.session_state.get("last_entry")
if desired in catalog and (requested or "joint_sv" not in st.session_state):
    st.session_state.joint_sv = desired
selected=st.selectbox("表示するSV（両画面共通）",list(catalog),format_func=case_label,key="joint_sv")
st.session_state.last_entry = selected
try:
    current = Prediction(cache,selected).item() if isinstance(selected,tuple) else catalog[selected]
    page.run()
except (OSError, KeyError, ValueError, IndexError) as exc:
    st.error(f"保存済みデータを確認してください。{exc}")
