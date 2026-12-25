"""RNA-seq score and coverage views for prepared structural variants."""
import math

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from ag2viewer.coverage import (
    NoCoverage,
    coverage_figure,
    gene_transcripts,
    overview_png,
    ranking,
)
from ag2viewer.detail import transcript_tags
from ag2viewer.transcripts import ordered_ids, transcript_label
from viewer_style import (
    ALT,
    GRID,
    INK,
    KINDS,
    REF,
    variant_label,
)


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
    region, passing, loci = ranking(item)
    if region.empty:
        st.info("この変異・条件の RNA_SEQ スコアはありません。順位表には scorer の遺伝子別 summary が必要です。")
        return
    window, = region.scored_interval.unique()
    deletion = (item["start"],item["end"])
    chromosome = item["chromosome"]
    variant_type = KINDS[item["kind"]]
    st.caption(f"{chromosome}:{deletion[0]:,}–{deletion[1]:,}　·　{variant_type}　·　GRCh38　／　{item['condition_label']}")
    threshold = item["min_rna_abs_lfc"]
    ui_key = item.get("widget_id",case)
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
        image_data = overview_png(item, region, passing, loci)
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
    ui_key = item.get("widget_id",case)
    transcripts = gene_transcripts(item, gene)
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
    is_dup = item["kind"] == "SV_DUP"
    try:
        figure, bases, width, axis = coverage_figure(item, gene, locus, window, transcripts, tx, tags, scope)
    except NoCoverage as exc:
        st.info(str(exc))
        return
    st.plotly_chart(figure,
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
