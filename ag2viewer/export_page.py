"""Streamlit controls for the same offline export used by the CLI."""

from datetime import datetime
from pathlib import Path

import streamlit as st
from filelock import Timeout

from .export import export
from .figures import Options
from .sources import run_targets, saved_targets
from .splicing import MODES, REGIONS


def show_export(cache, catalog):
    st.subheader("画像の一括書き出し")
    st.caption("登録済みの予測と旧カタログを使用します。API への送信はありません。転写産物は自動選択です。")
    run = st.session_state.get("source_run")
    choices = {"all_saved": "保存済みの全件", "custom": "一覧から選択"}
    if run is not None:
        if st.session_state.get("export_selection"):
            choices["selected"] = "Get prediction の選択行"
        if run.candidates is not None:
            choices.update(review="レビュー対象", hits="閾値を超えた全候補")
        choices["all"] = "開いている run の全変異・条件"
    scope = st.selectbox("出力対象", list(choices), format_func=choices.get)
    if scope in ("all_saved", "custom"):
        targets = saved_targets(cache, catalog)
        if scope == "custom":
            indices = st.multiselect(
                "変異・条件・要求 ID",
                range(len(targets)),
                format_func=lambda index, items=targets: items[index].label,
            )
            targets = [targets[i] for i in indices]
    else:
        selected = st.session_state.export_selection if scope == "selected" else None
        targets = list(run_targets(run, scope, selected))
        st.caption("未登録の対象は errors.tsv に記録します。追加取得は Get prediction で行えます。")
    names = {"splicing": "Splicing", "rna": "RNA 閾値通過一覧・位置図", "coverage": "RNA 首位遺伝子の被覆"}
    plots = st.multiselect("出力する図", list(names), default=["splicing"], format_func=names.get)
    a, b = st.columns(2)
    regions = a.multiselect("表示範囲", list(REGIONS), default=["gene"], format_func=REGIONS.get)
    modes = b.multiselect("Splicing の表示モード", list(MODES), default=["delta"], format_func=MODES.get,
                          help="どちらのモードでも RNA-seq 被覆は REF と ALT の予測値を2本の線で表示します。")
    if "coverage" in plots or "rna" in plots:
        st.caption("RNA の一覧図は閾値通過がある場合のみ、被覆図は遺伝子全体と変異周辺に対応します。")
    a, b, c = st.columns(3)
    labels = a.selectbox(
        "Splicing の数値表示",
        ["auto", "all", "none"],
        format_func={"auto": "自動", "all": "すべて", "none": "なし"}.get,
    )
    scale = b.selectbox("Plotly 画像の倍率", [1, 2, 3], index=1)
    workers = c.selectbox("画像化の並列数", [1, 2, 3, 4], help="増やすとブラウザのメモリ使用量が増えます。")
    st.session_state.setdefault(
        "export_default", str(Path.home() / "ag2-exports" / datetime.now().strftime("%Y%m%d-%H%M%S"))
    )
    output = st.text_input(
        "出力フォルダ（サーバー上）",
        st.session_state.export_default,
        help="空または既存の専用フォルダを指定します。変異 ID や条件が出力に含まれます。",
    )
    resume = st.checkbox("入力と設定が同じ完成済みの画像を再利用", value=True)
    opts = Options(tuple(plots), tuple(regions), tuple(modes), labels, scale, workers, resume)
    try:
        count = len(opts.panels()) * len(targets)
    except ValueError as exc:
        st.info(str(exc))
        return
    st.caption(f"{len(targets):,} 件　·　最大 {count:,} 枚　·　PNG / 画像一覧 HTML / 管理表 TSV")
    if not st.button("一括書き出し", type="primary", disabled=not count or not output.strip()):
        return
    bar = st.progress(0, text="出力先を確認しています。")

    def update(done, total, row):
        bar.progress(done / total, text=f"{done} / {total}　{row['case']} · {row['panel']}")

    try:
        rows = export(cache, targets, opts, output.strip(), update)
    except Timeout:
        st.error("同じ出力先を使用中です。")
        return
    except (OSError, ValueError) as exc:
        st.error(f"出力先を確認してください。{exc}")
        return
    failed = [r for r in rows if r["status"] == "error"]
    reused = sum(r["status"] == "reused" for r in rows)
    skipped = sum(r["status"] == "skipped" for r in rows)
    show = st.warning if failed else st.success
    show(
        f"保存 {count - len(failed) - reused - skipped} 枚　·　再利用 {reused} 枚　·　対象外 {skipped} 件　·　失敗 {len(failed)} 件"
    )
    st.code(str(Path(output.strip()).expanduser().resolve() / "index.html"))
    if failed:
        st.dataframe(failed, hide_index=True)
