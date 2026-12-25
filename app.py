"""Browse saved and prepared predictions."""
import os
from html import escape

import pandas as pd
import streamlit as st

from ag2viewer.acquire import acquire, raw_panel
from ag2viewer.cache import Cache, cache_directory
from ag2viewer.catalog import prepared_catalog
from ag2viewer.detail import Prediction
from ag2viewer.junctions import PNG_WIDTH
from ag2viewer.run import OUTPUTS
from ag2viewer.splice_sites import EXTRA_PEAK_MIN, change_card
from ag2viewer.splicing import (
    TRACKS,
    NoTrackData,
    prepare_region,
    prepare_splicing,
    splicing_figure,
)
from ag2viewer.transcripts import ordered_ids, transcript_label
from rna import show_rna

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


def select_transcripts(item, tx, tags, focus, case, selection):
    if not tx:
        st.caption("GENCODE v46 の転写産物の注釈がありません。")
        return []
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
    try:
        data = prepare_splicing(item)
    except NoTrackData as exc:
        st.info(str(exc))
        return
    frame, changes, partial = data.frame, data.changes, data.partial
    missing = [name for name in TRACKS if frame[[name+"_REF",name+"_ALT"]].isna().all().all()]
    if missing:
        st.caption("対応する observed トラックが未取得または欠測です（"+", ".join(missing)+"）。")
    chrom,strand=item["chromosome"],item["strand"]
    gene=item["splice_gene"]
    sites, usage, junc = item["components"]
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
    focus, donor, acceptor = data.focus, data.donor, data.acceptor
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
    transcripts = select_transcripts(item, data.tx, data.tags, focus, case, data.selection)
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        scope=st.radio("表示範囲",["遺伝子全体","注目部位周辺","変異周辺"],horizontal=True,key=f"splice_scope_{case}")
        mode = st.segmented_control("塩基別トラック", ["REF / ALT", "ALT − REF"],
                                    default="ALT − REF", required=True, key="splice_joint_mode")
        label_modes = {"自動": "auto", "すべて": "all", "なし": "none"}
        label_choice = st.segmented_control("数値表示", list(label_modes), default="自動", required=True,
                                            key="splice_joint_label_mode",
                                            help="自動では表示範囲ごとに配置を計算し、密集時だけ接合と追加ピークの数値を絞ります。弧とピークの印は残ります。")
    try:
        region = prepare_region(data, scope, transcripts)
    except NoTrackData as exc:
        st.info(str(exc))
        return
    view, jview, axis, expanded = region.view, region.junctions, region.axis, region.expanded
    fig, labeled, total = splicing_figure(data, region, mode=="ALT − REF", label_modes[label_choice])
    st.plotly_chart(fig,theme=None,width="stretch",config={"displaylogo":False,
                    "toImageButtonOptions":{"filename":f"{item['case']}_{gene}_splicing",
                                            "width":PNG_WIDTH,"height":fig.layout.height,"scale":2}})
    if mode == "ALT − REF":
        st.caption("RNA-seq 被覆は REF（青破線）と ALT（赤実線）の予測値です。部位確率と使用率の差分では青緑は増加、紫は低下。▲▼は遺伝子内の最大変化点。"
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



def export_page():
    from ag2viewer.export_page import show_export
    show_export(cache, catalog)


get = st.Page(get_page, title="Get prediction", default=True)
rna = st.Page(rna_page, title="RNA_SEQ gene", url_path="rna")
splice = st.Page(splicing_page, title="Splicing", url_path="splicing")
batch = st.Page(export_page, title="Export", url_path="export")
page = st.navigation([get,rna,splice,batch], position="top")
if page.url_path == get.url_path:
    page.run()
    st.stop()

catalog_path = os.getenv("AG2_VIEWER_CATALOG")
catalog = {}
try:
    catalog = prepared_catalog(catalog_path)
except (OSError, ValueError, KeyError, TypeError) as exc:
    st.error(f"カタログを読み込めませんでした。{exc}")
if page.url_path == batch.url_path:
    page.run()
    st.stop()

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
