"""RNA-seq score and coverage views for prepared structural variants."""
import math
import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st
from ag2viewer.detail import display_bounds, transcript_tags
from ag2viewer.transcripts import ordered_ids, transcript_label
from ag2viewer.axis import TrackAxis, variant_bounds
from rna_threshold_figure import threshold_png
from viewer_style import ALLELE_LINES, KINDS, REF, ALT, INK, MUTED, GAIN, LOSS, GRID, variant_label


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
    return fig


def show_gene_position(gene, locus, deletion, variant_type="欠失"):
    start, end = int(locus.start1), int(locus.end1)
    left, right = deletion
    overlap = min(right, end) - max(left, start) + 1
    if variant_type == "挿入点":
        relation = "挿入点は遺伝子内" if start <= left < end else "挿入点は遺伝子端または範囲外"
    elif overlap > 0:
        relation = f"遺伝子範囲と {overlap:,} bp 重複"
    else:
        gap = max(start - right, left - end)
        relation = f"最寄りの遺伝子端との座標差 {gap:,} bp"

    st.markdown(f"**{gene.gene_name} と{variant_type}の位置関係**　·　{relation}")
    st.caption(f"{locus.chromosome}:{start:,}–{end:,}（{locus.strand} 鎖）　／　"
               f"{variant_type} {left:,}–{right:,}　／　GENCODE v46 · GRCh38 · 1-based")
    fig = go.Figure()
    variant_en = variant_label(variant_type)
    for y, name, a, b, color in [(1, variant_en, left, right, ALT),
                                  (0, gene.gene_name, start, end, REF)]:
        fig.add_trace(go.Scatter(x=[a,b], y=[y,y], mode="lines",
                                 line=dict(color=color,width=8), name=name,
                                 hovertemplate=f"{name}　{a:,}–{b:,}<extra></extra>"))
    # A point keeps a short variant visible at the scale of distant genes.
    fig.add_trace(go.Scatter(x=[(left+right)/2], y=[1], mode="markers",
                             marker=dict(color=ALT,size=9,symbol="diamond"), hoverinfo="skip"))
    forward = locus.strand == "+"
    fig.add_trace(go.Scatter(x=[end if forward else start], y=[0], mode="markers",
                             marker=dict(color=REF,size=15,symbol="triangle-right" if forward else "triangle-left"),
                             hovertemplate=f"Transcription direction · {locus.strand} strand<extra></extra>"))
    lo, hi = min(start,left), max(end,right)
    pad = max(20, (hi-lo)*.055)
    fig.update_xaxes(range=[lo-pad,hi+pad], tickformat=",.0f", nticks=6, showgrid=True,
                     gridcolor=GRID, fixedrange=True)
    fig.update_yaxes(range=[-.55,1.55], tickvals=[0,1],ticktext=["Gene",variant_en],
                     fixedrange=True, showgrid=False,zeroline=False)
    fig.update_layout(height=125,margin=dict(l=112,r=22,t=5,b=28),showlegend=False,
                      plot_bgcolor="white",paper_bgcolor="white", font=dict(color=INK))
    st.plotly_chart(fig,theme=None,width="stretch",config={"displayModeBar":False})


def show_rna(item):
    st.html('<div class="mast">AlphaGenome 2　/　変異詳細</div>'
            '<div class="hero"><span class="symbol">RNA_SEQ</span><span class="variant">遺伝子別スコア</span></div>')
    case = item["case"]
    pred = item.get("prediction")
    if pred:
        region = pred.genes
    else:
        summary = pd.read_csv(item["scores_file"], sep="\t", dtype={"input_id": str})
        region = summary.loc[(summary.input_id == case) & (summary.requested_condition == item["condition_id"])]
    region = region.dropna(subset=["rna_lfc"]).sort_values("rna_rank")
    if region.empty:
        st.info("この変異・条件の RNA_SEQ スコアはありません。順位表には scorer の遺伝子別 summary が必要です。")
        return
    window, = region.scored_interval.unique()
    deletion = (item["start"],item["end"])
    chromosome = item["chromosome"]
    variant_type = KINDS[item["kind"]]
    st.caption(f"{chromosome}:{deletion[0]:,}–{deletion[1]:,}　·　{variant_type}　·　GRCh38　／　{item['condition_label']}")
    threshold = item["min_rna_abs_lfc"]
    loci = pred.loci if pred else pd.read_csv(item["directory"]/"gene-loci.tsv",sep="\t").set_index("gene_id")
    ui_key = item.get("widget_id",case)
    passing = region.loc[region.rna_lfc.abs() >= threshold] if threshold is not None else region.iloc[:0]
    cutoff_label = f"閾値通過（{len(passing)}件）"
    mode = None if threshold is None else st.radio("順位表の表示対象",[cutoff_label, f"全遺伝子（{len(region)}件）"],
                    index=int(passing.empty),
                    horizontal=True,key=f"rna_rank_mode_{ui_key}")
    filtered = mode==cutoff_label
    shown = passing if filtered else region
    if filtered and passing.gene_id.isin(loci.index).all():
        if passing.empty:
            st.info(f"{item['condition_label']} の {len(region)} 遺伝子のうち、|RNA_SEQ LFC| ≥ {threshold:g} の遺伝子は0件です。")
            return
        image_data = threshold_png(passing.join(loci,on="gene_id",validate="one_to_one"),
                                   chromosome,deletion,threshold,len(region),variant_type,item["condition_label"])
        st.image(image_data,width="stretch")
        st.download_button("一覧と位置図をPNGで保存",image_data,
                           file_name=f"{case}_RNA_SEQ_absLFC_ge_{threshold:g}.png",mime="image/png")
    elif filtered:
        st.caption("位置図には閾値通過遺伝子すべての GENCODE v46 注釈が必要です。")
    ranked = shown[["rna_rank", "gene_name", "gene_id", "rna_lfc"]]
    st.caption(f"{len(ranked)} 遺伝子　·　同じ変異・予測窓・{item['condition_label']} の observed トラック　·　符号付き LFC の絶対値順")
    st.caption(f"行をクリックすると、その遺伝子と{variant_type}の位置を下に表示します。")
    selected_default = 0
    event = st.dataframe(ranked, hide_index=True, height=min(375,38+35*len(ranked)), key=f"rna_gene_ranking_{ui_key}_{filtered}",
                         on_select="rerun", selection_mode="single-cell",
                         selection_default={"selection":{"cells":[[selected_default,"gene_name"]]}}, column_config={
        "rna_rank": st.column_config.NumberColumn("順位", format="%d"),
        "gene_name": "遺伝子名", "gene_id": "Ensembl ID",
        "rna_lfc": st.column_config.NumberColumn("RNA_SEQ LFC", format="%+.6f"),
    })
    gene = shown.iloc[selected_default]
    if event.selection.cells:
        row, _ = event.selection.cells[0]
        gene = shown.iloc[row]
    if gene.gene_id in loci.index:
        show_gene_position(gene,loci.loc[gene.gene_id],deletion,variant_type)
    else:
        st.caption("選択遺伝子の位置を表示するには対応する GENCODE v46 注釈が必要です。")
    st.download_button("遺伝子別スコアをTSVで保存", ranked.to_csv(index=False, sep="\t"),
                       file_name=f"{case}_RNA_SEQ_{'threshold' if filtered else 'all'}_scores.tsv", mime="text/tab-separated-values")
    panel = st.expander(f"{gene.gene_name} の詳細 · RNA-seq 予測被覆",key=f"coverage_{ui_key}_{gene.gene_id}",on_change="rerun")
    if panel.open:
        with panel:
            if pred and (gene.gene_id not in pred.transcripts or gene.gene_id not in loci.index):
                st.info("エクソン別の被覆には転写産物の注釈が必要です。")
            elif pred and not pred.status.get("RNA_SEQ",(False,))[0]:
                st.info("Get prediction で RNA_SEQ を追加取得してください。")
            else:
                show_region_coverage(item, gene, loci.loc[gene.gene_id], deletion, window, case, variant_type, len(region), item["condition_label"])
    with st.expander(f"スコアの計算方法・{gene.gene_name} の元レコード"):
        st.markdown("RNA_SEQ は、遺伝子のエクソンを対象にした符号付きスコアです。"
                    "公式の定義は $\\ln(\\mathrm{mean}(ALT)+0.001)-\\ln(\\mathrm{mean}(REF)+0.001)$ です。"
                    "被覆図は predict_variant の予測を表示し、挿入部分には挿入配列内の座標を使います。"
                    "[公式のスコア定義](https://www.alphagenomedocs.com/variant_scoring.html)")
        if pd.notna(gene.rna_record) and "rna_track" in gene:
            st.code(f"{gene.gene_id}  /  {gene.rna_track}\n{window}  /  {item['model']}  /  scores.tsv データ行 {int(gene.rna_record)}")



def show_region_coverage(item, gene, locus, deletion, window, case, variant_type, gene_count, condition_label):
    pred = item.get("prediction")
    ui_key = item.get("widget_id",case)
    transcripts = (pred.transcripts if pred else json.loads(
        (item["directory"]/"transcripts.json").read_text(encoding="utf-8-sig"))).get(gene.gene_id, {})
    if not transcripts:
        st.info("エクソン別の被覆には転写産物の注釈が必要です。")
        return
    c1,c2,c3=st.columns(3)
    c1.metric("符号付き RNA_SEQ LFC",f"{gene.rna_lfc:+.5f}")
    c2.metric("補正後の ALT/REF 比",f"{math.exp(gene.rna_lfc):.4f}")
    c3.metric("同じ窓の順位",f"{int(gene.rna_rank)} / {gene_count}")
    a,b=st.columns([1.3,1])
    scope=b.radio("被覆の表示範囲",["遺伝子全体","変異周辺"],horizontal=True,key=f"coverage_scope_{ui_key}_{gene.gene_id}")
    tags = transcript_tags(item, gene.gene_id)
    tx = a.selectbox("表示する転写産物", ordered_ids(transcripts, tags),
                     format_func=lambda name: transcript_label(name, tags), key=f"tx_{ui_key}_{gene.gene_id}")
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
            st.info("この条件・鎖に対応する observed ENCODE total RNA-seq paired-end トラックはありません。個別トラックで保存済みデータを確認できます。")
            return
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
        st.info("この範囲は予測窓外です。")
        return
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
    st.plotly_chart(coverage_chart(chart,exons,transcript_label(tx, tags),item,gene.gene_name,locus.strand,
                                  (plot_lo, plot_hi),axis),
                    theme=None,width="stretch",config={"displaylogo":False,"toImageButtonOptions":{
                        "filename":f"{case}_{gene.gene_id}_{tx}","scale":2}})
    if axis.size:
        source = "水色は重複元。" if is_dup else ""
        alignment = f"{source}オレンジは挿入された {axis.size:,} bp。挿入内はALTのみで、差分・エクソン集計の対象外です。"
    elif variant_type=="欠失":
        alignment = "薄青は欠失区間で、ALT は欠測。"
    else:
        alignment = "参照座標に対応する塩基の値を表示。対応が不明な置換区間は比較対象外です。"
    st.caption(f"{condition_label} · ENCODE total RNA-seq paired-end · observed · {locus.strand} 鎖。"
               f"図は表示区間を最大 {width} bp ごとに平均。{alignment}")
    rows = []
    ordered = exons if locus.strand=="+" else list(reversed(exons))
    for n,(start,end) in enumerate(ordered,1):
        exon = bases.loc[start:end]
        paired = exon.dropna()
        rows.append({"エクソン":f"E{n}","開始":start,"終了":end,"全長 (bp)":end-start+1,
                     "REF 塩基数":exon.rna_seq_REF.count(),"ALT 塩基数":len(paired),
                     "REF 平均":exon.rna_seq_REF.mean(),"ALT 平均":paired.rna_seq_ALT.mean(),
                     "共通塩基の平均差":(paired.rna_seq_ALT-paired.rna_seq_REF).mean()})
    table = pd.DataFrame(rows)
    st.caption("エクソン別平均は予測窓に含まれる1 bp値から各アレルで計算。両方の値がある塩基で平均差を算出。")
    st.dataframe(table,hide_index=True)
    st.download_button("エクソン別の値をTSVで保存",table.to_csv(index=False,sep="\t",na_rep="NA"),
                       file_name=f"{case}_{tx}.tsv",mime="text/tab-separated-values")
