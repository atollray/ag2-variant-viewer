"""Scorer run selection and explicit, cache-first acquisition."""
import csv
import os
from pathlib import Path

import streamlit as st

from .cache import identity
from .charts import render
from .predict import fetch
from .run import EYE, GROUP, OUTPUTS, read_run


def acquire(cache, rna_page, splice_page):
    st.subheader("詳細予測の取得")
    with st.form("source"):
        run_path = st.text_input("scorer の run フォルダ", os.getenv("AG2_VIEWER_RUN", ""))
        summary = st.text_input("summary フォルダ（任意）", os.getenv("AG2_VIEWER_SUMMARY",""))
        ann = st.text_input("GENCODE v46 注釈（Feather、任意）", os.getenv("AG2_VIEWER_ANNOTATION",""))
        open_run = st.form_submit_button("run を開く")
    if open_run:
        st.session_state.pop("source_run",None)
        try:
            if not run_path.strip():
                raise ValueError("run フォルダを指定してください。")
            annotation = Path(ann.strip()).expanduser().resolve() if ann.strip() else None
            if annotation and not annotation.is_file():
                raise ValueError("指定した注釈ファイルがありません。")
            st.session_state.source_run = read_run(Path(run_path.strip()).expanduser(),
                                                   Path(summary.strip()).expanduser() if summary.strip() else None)
            st.session_state.annotation_path = str(annotation) if annotation else None
        except (OSError, ValueError, KeyError, csv.Error) as exc:
            st.error(f"入力を確認してください。{exc}")
    if "source_run" not in st.session_state:
        return
    run = st.session_state.source_run
    groups = run.groups.index.to_frame(index=False)
    if run.candidates is not None:
        mode = st.radio("選択範囲", ["レビュー対象","閾値を超えた全候補","run の全変異・条件"], horizontal=True)
        if mode!="run の全変異・条件":
            hits = run.candidates
            if mode=="レビュー対象":
                hits = hits.loc[hits.within_limit.eq("1")]
            groups = hits[GROUP].drop_duplicates()
            def pick():
                selected = st.session_state.hit_table.selection.rows
                if selected:
                    row = hits.iloc[selected[0]]
                    for key in GROUP:
                        st.session_state[key] = row[key]
            st.dataframe(hits[["review_order","input_id","gene_name","requested_condition","rna_lfc",
                               "splicing_observed","review_reasons"]], hide_index=True, width="stretch",
                         key="hit_table", on_select=pick, selection_mode="single-row")
    if groups.empty:
        st.info("この範囲には候補がありません。")
        return
    vid = st.selectbox("変異",groups.input_id.unique(),key="input_id")
    scopes = groups.loc[groups.input_id==vid]
    conditions = scopes.requested_condition.unique().tolist()
    cond = st.selectbox("条件",conditions,index=conditions.index(EYE) if EYE in conditions else 0,
                        key="requested_condition",format_func=lambda x:f"camera-type eye · {x}" if x==EYE else x)
    windows = scopes.loc[scopes.requested_condition==cond,"scored_interval"].unique()
    window = st.selectbox("予測窓",windows,key="scored_interval")
    req = run.request(vid,cond,window)
    status = cache.status(req)
    st.caption(f"{req.chromosome}:{req.position:,}　·　REF {len(req.ref):,} bp → ALT {len(req.alt):,} bp　·　{req.model}")
    names = st.multiselect("取得する出力", OUTPUTS, default=OUTPUTS)
    st.caption("未取得分は位置・REF/ALT・予測窓・条件を AlphaGenome API に送信して取得します。")
    if st.button("未取得の予測を取得",type="primary",disabled=not names):
        try:
            with st.spinner("キャッシュを確認し、未取得分を取得しています。"):
                added = cache.ensure(req,names,fetch)
                genes = None
                if run.genes is not None:
                    genes = run.genes.loc[(run.genes.input_id==vid)&(run.genes.requested_condition==cond)&
                                          (run.genes.scored_interval==window)].to_json(orient="records")
                cache.register(req,vid,genes,run.threshold,st.session_state.get("annotation_path"))
            status = cache.status(req)
            st.success(f"{len(added)} 種類の取得結果を保存し、一覧に追加しました。" if added else
                       "保存済みの予測を一覧に登録しました。API 呼び出しは 0 回です。")
        except Exception as exc:
            st.error("ALPHA_GENOME_API_KEY を設定してください。" if "ALPHA_GENOME_API_KEY" in str(exc)
                     else f"取得または保存に失敗しました（{type(exc).__name__}）。設定を確認して再試行してください。")
    st.dataframe([{"出力":n,"状態":("保存済み" if status[n][0] else "API に出力なし") if n in status else "未取得",
                   "取得日時 (UTC)":status.get(n,(None,""))[1]} for n in OUTPUTS],hide_index=True,width="stretch")
    entry = (identity(req)[0],vid)
    if any((k,v)==entry for k,v,_ in cache.library()):
        for col, label, page in zip(st.columns(2), ("RNA_SEQ gene","Splicing"), (rna_page,splice_page)):
            if col.button(label+" で開く"):
                st.session_state["open_entry"] = entry
                st.switch_page(page)


def raw_panel(pred, names, expanded=False):
    available = [n for n in names if pred.status.get(n,(False,))[0]]
    if not available:
        st.info("この画面に対応する出力は保存されていません。Get prediction から追加取得できます。")
        return
    panel = st.expander("保存済みの個別トラック",expanded=expanded,on_change="rerun")
    if panel.open:
        with panel:
            name = st.selectbox("出力",available)
            blob = pred.cache.load(pred.req,name)
            render(blob,name,identity(pred.req)[0]+name)
            st.download_button("全予測窓を NPZ で保存",blob,file_name=name+".npz",on_click="ignore")
