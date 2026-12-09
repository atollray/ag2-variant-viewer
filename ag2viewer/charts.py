"""Display saved predictions using the coordinates in the returned SDK data."""
import io
import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots


def render(blob, output, widget):
    with np.load(io.BytesIO(blob), allow_pickle=False) as data:
        meta = json.loads(str(data["metadata"]))
        tracks = meta["alleles"]
        options = list(dict.fromkeys((row["name"], row.get("strand", "")) for info in tracks.values() for row in info["tracks"]))
        if not options:
            st.info("この出力には表示できるトラックがありません。")
            return
        name = st.selectbox("トラック", options, format_func=lambda x: " · ".join(filter(None,x)), key=widget + "_track")
        selected = {}
        for label, info in tracks.items():
            for col, row in enumerate(info["tracks"]):
                if (row["name"], row.get("strand","")) == name:
                    selected[label] = (col, info)
        if output == "SPLICE_JUNCTIONS":
            frames = []
            for label, (col, _) in selected.items():
                frames.append(pd.DataFrame({
                    "Allele": label, "Chromosome": data[label + "_chromosome"],
                    "Start (0-based)": data[label + "_start"], "End (exclusive)": data[label + "_end"],
                    "Strand": data[label + "_strand"], "Signal": data[label][:, col]}))
            df = pd.concat(frames, ignore_index=True).sort_values("Signal", ascending=False)
            st.caption(f"選択トラックにある全接合を表示します（REF・ALT 合計 {len(df):,} 行）。")
            st.dataframe(df, hide_index=True, width="stretch")
        else:
            radius = st.select_slider("変異の前後に表示する塩基数", [100, 500, 1000, 5000, 10000],
                                      value=1000, key=widget + "_radius")
            request = meta["request"]
            fig = make_subplots(rows=len(selected), cols=1, shared_xaxes=True, shared_yaxes="all",
                                subplot_titles=list(selected), vertical_spacing=0.12)
            for i, (label, (col, info)) in enumerate(selected.items(), 1):
                step = info["resolution"]
                start = info["interval"][1] if info["interval"] else request["start"]
                anchor = request["position"] - 1 - start
                lo = max(0, (anchor - radius) // step)
                values = data[label]
                hi = min(len(values), (anchor + radius) // step + 1)
                offsets = (np.arange(lo, hi) * step - anchor).tolist()
                fig.add_trace(go.Scattergl(x=offsets, y=values[lo:hi, col].tolist(),
                              mode="lines", line=dict(width=1.4, color={"REF": "#2563ab", "ALT": "#df5146"}[label]),
                              name=label), row=i, col=1)
                fig.add_vline(x=0, line_dash="dot", line_color="#8491a1", row=i, col=1)
                fig.update_yaxes(title_text="Signal", row=i, col=1)
            fig.update_xaxes(title_text="Allele-native offset from variant start (bp)", row=len(selected), col=1)
            fig.update_layout(showlegend=False, height=180 * len(selected) + 90, margin=dict(t=25, b=35))
            st.plotly_chart(fig, width="stretch", key=widget + "_plot")
            st.caption("各アレルの配列上で、変異の先頭を 0 として表示します。挿入・欠失の下流では同じ横軸の値が異なる参照位置を表します。")
        with st.expander("トラックのメタデータ"):
            st.json({label: info["tracks"][col] for label, (col, info) in selected.items()})
