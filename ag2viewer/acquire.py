"""Scorer run selection and explicit, cache-first acquisition."""
import csv
import os
from pathlib import Path

import pandas as pd
import streamlit as st

from .cache import identity
from .charts import render
from .predict import fetch
from .run import EYE, GROUP, OUTPUTS, read_run


REVIEW = "レビュー対象"
HITS = "閾値を超えた全候補"
ALL = "run の全変異・条件"


def genes_in_scope(run, mode):
    if mode == ALL:
        return run.genes
    if mode == REVIEW:
        return run.candidates.loc[run.candidates.within_limit.eq("1")]
    return run.candidates


def gene_details(genes, targets):
    matches = pd.MultiIndex.from_frame(genes[GROUP]).isin(targets)
    fields = ["input_id", "requested_condition", "gene_name", "gene_id", "rna_lfc",
              "splicing_observed", "review_reasons", "scored_interval"]
    if "review_order" in genes:
        fields.insert(0, "review_order")
    detail = genes.loc[matches, fields].copy()
    for field in ("rna_lfc", "splicing_observed"):
        detail[field] = pd.to_numeric(detail[field], errors="coerce")
    return detail


def selection_table(run, cache, mode):
    # Cache only the run-dependent part. Refresh output counts after every batch.
    if "overview" not in st.session_state or st.session_state.overview[0] != mode:
        genes = genes_in_scope(run, mode)
        rows = run.overview(None if mode == ALL else genes)
        keys = []
        for group in rows[GROUP].itertuples(index=False, name=None):
            try:
                keys.append(identity(run.request(*group))[0])
            except ValueError:
                keys.append(None)
        st.session_state.overview = mode, rows, keys, genes
    _, rows, keys, genes = st.session_state.overview
    counts = cache.output_counts()
    labels = []
    for key in keys:
        stored, absent = counts.get(key, (0, 0))
        label = f"{stored}/{len(OUTPUTS)}"
        if absent:
            label += f"（出力なし {absent}）"
        labels.append(label if key else "入力要確認")
    overview = rows.assign(保存済み=labels)
    overview["scored_interval"] = overview.pop("scored_interval")
    return overview, genes


def selected_groups(rows, positions):
    selected = rows.iloc[positions][GROUP].drop_duplicates()
    return list(selected.itertuples(index=False, name=None))


def single_target(rows):
    a, b, c = st.columns(3)
    variant = a.selectbox("変異", rows.input_id.unique())
    scopes = rows.loc[rows.input_id == variant]
    conditions = scopes.requested_condition.unique().tolist()
    condition = b.selectbox("条件", conditions, index=conditions.index(EYE) if EYE in conditions else 0,
                            format_func=lambda x: f"camera-type eye · {x}" if x == EYE else x)
    windows = scopes.loc[scopes.requested_condition == condition, "scored_interval"].unique()
    return variant, condition, c.selectbox("予測窓", windows)


def fetch_many(run, cache, targets, names, annotation):
    """Commit each request independently so retries reuse earlier successes."""
    by_scope = run.genes.groupby(GROUP, sort=False).indices if run.genes is not None else {}
    for target in targets:
        variant, condition, window = target
        row = {"変異": variant, "条件": condition, "予測窓": window}
        try:
            req = run.request(*target)
            added = cache.ensure(req, names, fetch)
            genes = None
            if run.genes is not None:
                genes = run.genes.iloc[by_scope.get(target, [])].to_json(orient="records")
            cache.register(req, variant, genes, run.threshold, annotation)
            status = cache.status(req)
            absent = [name for name in names if not status[name][0]]
            note = "出力なし " + ", ".join(absent) if absent else ""
            row.update(結果="取得済み" if added else "再利用", 新規出力数=len(added), 備考=note)
        except Exception as exc:
            # RPC exceptions can carry private request data.
            reason = ("ALPHA_GENOME_API_KEY を設定してください。" if "ALPHA_GENOME_API_KEY" in str(exc)
                      else type(exc).__name__)
            row.update(結果="失敗", 新規出力数=None, 備考=reason)
        yield row


def acquire(cache, rna_page, splice_page):
    st.subheader("詳細予測の取得")
    with st.form("source"):
        run_path = st.text_input("scorer の run フォルダ", os.getenv("AG2_VIEWER_RUN", ""))
        summary = st.text_input("summary フォルダ（任意）", os.getenv("AG2_VIEWER_SUMMARY",""))
        ann = st.text_input("GENCODE v46 注釈（Feather、任意）", os.getenv("AG2_VIEWER_ANNOTATION",""))
        open_run = st.form_submit_button("run を開く")
    if open_run:
        st.session_state.pop("source_run", None)
        st.session_state.pop("last_batch", None)
        st.session_state.pop("overview", None)
        st.session_state.pop("export_selection", None)
        st.session_state.run_number = st.session_state.get("run_number", 0) + 1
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
    st.session_state.setdefault("run_number", 0)
    run = st.session_state.source_run
    mode = ALL
    if run.candidates is not None:
        mode = st.radio("選択範囲", [REVIEW, HITS, ALL], horizontal=True)
    rows, genes = selection_table(run, cache, mode)
    if rows.empty:
        st.session_state.pop("export_selection", None)
        st.info("この範囲には候補がありません。")
        return

    st.caption(f"{len(rows):,} 件　·　変異・条件・予測窓ごとに1行。左端のチェックで複数選択できます。")
    columns = {
        "input_id": "変異", "requested_condition": "条件", "scored_interval": "予測窓",
        "review_order": "順位", "gene_name": "遺伝子", "gene_id": "Ensembl ID",
        "review_reasons": "レビュー理由", "gene_count": "該当遺伝子数",
        "rna_gene": "最大 |LFC| 遺伝子", "splice_gene": "Splicing 最大遺伝子",
        "rna_lfc": st.column_config.NumberColumn("RNA LFC", format="%+.5f"),
        "splicing_observed": st.column_config.NumberColumn("Splicing", format="%.5f"),
    }
    event = st.dataframe(
        rows, hide_index=True, width="stretch", on_select="rerun", selection_mode="multi-row",
        key=f"targets_{st.session_state.run_number}_{mode}", column_config=columns)
    targets = selected_groups(rows, event.selection.rows)
    if not targets:
        targets = [single_target(rows)]
    else:
        st.caption(f"取得対象 {len(targets)} 件を選択中")
    st.session_state.export_selection = targets
    if genes is not None:
        panel = st.expander("該当遺伝子の詳細", on_change="rerun")
        if panel.open:
            detail = gene_details(genes, targets)
            if detail.empty:
                panel.info("選択した対象の遺伝子別スコアはありません。")
            else:
                panel.dataframe(detail, hide_index=True, width="stretch", column_config=columns)
    names = st.multiselect("取得する出力", OUTPUTS, default=OUTPUTS)
    st.caption("未取得分は位置・REF/ALT・予測窓・条件を AlphaGenome API に送信して取得します。")
    batch = (st.session_state.run_number, mode, targets, names)
    label = f"選択した {len(targets)} 件の未取得分を取得" if event.selection.rows else "未取得の予測を取得"
    if st.button(label, type="primary", disabled=not names):
        progress = st.progress(0, text="キャッシュを確認しています。")
        results = []
        for i, result in enumerate(fetch_many(run, cache, targets, names, st.session_state.annotation_path), 1):
            results.append(result)
            progress.progress(i / len(targets), text=f"{i} / {len(targets)} 件完了")
        st.session_state.last_batch = (batch, results)
        st.rerun()

    previous, results = st.session_state.get("last_batch", (None, []))
    if previous == batch:
        failed = sum(row["結果"] == "失敗" for row in results)
        if failed:
            st.warning(f"{len(results)} 件中 {failed} 件が失敗しました。再実行すると保存済みの出力を再利用します。")
        else:
            st.success(f"{len(results)} 件を一覧に登録しました。")
        st.dataframe(results, hide_index=True, width="stretch")

    if len(targets) > 1:
        target = st.selectbox("取得状況・詳細を確認する対象", targets, format_func="　·　".join)
    else:
        target = targets[0]
    vid, cond, window = target
    try:
        req = run.request(*target)
    except ValueError as exc:
        st.error(str(exc))
        return
    status = cache.status(req)
    st.caption(f"{vid}　·　{cond}　·　{window}　·　{req.chromosome}:{req.position:,}　·　"
               f"REF {len(req.ref):,} bp → ALT {len(req.alt):,} bp　·　{req.model}")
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
