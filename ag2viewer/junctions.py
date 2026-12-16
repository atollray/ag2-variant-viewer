"""Junction arcs on one shared, scope-independent signal scale."""
import math

import numpy as np
import plotly.graph_objects as go

from viewer_style import ALT, REF

MIN_SIGNAL = .5
# Fixed vertical scale in layout pixels for both rows and all three scopes.
PEAK = 96
BASE_HEIGHT = 133


def label_positions(labels, first, last):
    """Reserve non-overlapping text boxes. Only the captions can move."""
    width = 780
    span = max(1, last-first)
    boxes = []
    for center, y, text in sorted(labels, key=lambda point: (-point[1], point[0])):
        x = (center-first) * width / span
        half = 6 + len(text)*3.6
        # Prefer moving up one row over sending a leader across adjacent peaks.
        lifts = 0
        while True:
            bottom = y + 5 + 19*lifts
            neighbors = [(bx,bw) for bx,by,bw in boxes if abs(by-bottom) < 18]
            choices = [x, half, width-half]
            for bx,bw in neighbors:
                choices.extend((bx-bw-half, bx+bw+half))
            available = [pos for pos in choices if half <= pos <= width-half
                         and abs(pos-x) <= max(65,half)
                         and all(abs(pos-bx) >= half+bw-.01 for bx,bw in neighbors)]
            if available:
                break
            lifts += 1
        pos = min(available, key=lambda p: abs(p-x))
        boxes.append((pos, bottom, half))
        yield center, y, text, first+pos*span/width, bottom


def layout_junctions(junctions, axis, first, last, maximum, labels):
    scale = PEAK / math.log1p(max(maximum, MIN_SIGNAL))
    rows = {}
    height = BASE_HEIGHT
    below = 9
    for allele in ("REF", "ALT"):
        arcs, captions = [], []
        for junction in junctions:
            value = junction[allele]
            if value is None:
                continue
            start, end = sorted((axis.x(junction["donor"]), axis.x(junction["acceptor"])))
            center = (start+end)/2
            peak = 0
            if value >= MIN_SIGNAL:
                peak = math.log1p(value)*scale
                arcs.append((start, end, peak, junction))
            if labels and first <= center <= last:
                text = f"{value:.2f}" if peak else f"{value:.6f}"
                captions.append((center, peak, text))
        # Subthreshold partner values have no arc. Keep them below the baseline
        # so they cannot sit on another junction and look like its signal.
        positions = list(label_positions([p for p in captions if p[1]], first, last))
        for *_, bottom in positions:
            height = max(height, math.ceil(bottom)+29)
        for x, y, text, tx, offset in label_positions([p for p in captions if not p[1]], first, last):
            below = max(below, offset+19)
            positions.append((x, y, text, tx, -offset))
        rows[allele] = arcs, positions
    return rows, height+below-9, below


def draw_junctions(fig, rows, axis, row_height, below, row_title):
    t = np.linspace(0, 1, 101)
    for row, allele, color in [(2, "REF", REF), (3, "ALT", ALT)]:
        row_title(row, f"{allele} junctions<br><span style='font-size:10px'>log(1 + signal)</span>")
        arcs, positions = rows[allele]
        at_anchor = False
        for start, end, peak, junction in arcs:
            value = junction[allele]
            fig.add_trace(go.Scatter(
                x=start+t*(end-start), y=4*t*(1-t)*peak, mode="lines",
                line=dict(color=color, width=min(10, 1.5+.16*value)),
                hovertemplate=f"{allele} · {value:.6f}<br>{junction['donor']:,} → {junction['acceptor']:,}<extra></extra>"),
                row=row, col=1)
            at_anchor |= axis.size > 0 and axis.anchor in (start,end)
        if at_anchor and allele == "ALT":
            fig.add_trace(go.Scatter(x=[axis.anchor], y=[0], mode="markers",
                          marker=dict(color="white", size=8, line=dict(color=ALT, width=2)),
                          hovertemplate="Insertion anchor · internal position unresolved<extra></extra>"),
                          row=row, col=1)
        lines_x, lines_y = [], []
        for x, y, text, tx, ty in positions:
            if abs(tx-x) > .01 or abs(ty) > y+5:
                lines_x.extend([x, tx, None])
                lines_y.extend([y, ty, None])
            fig.add_annotation(row=row, col=1, x=tx, y=ty, text=f"<b>{text}</b>" if y else text,
                               showarrow=False, yanchor="bottom" if y else "top", bgcolor="rgba(255,255,255,.92)",
                               font=dict(color=color, size=12))
        if lines_x:
            fig.add_trace(go.Scatter(x=lines_x, y=lines_y, mode="lines", hoverinfo="skip",
                                     line=dict(color=color, width=.8), opacity=.6), row=row,col=1)
        fig.update_yaxes(range=[-below, row_height-below], visible=False, row=row, col=1)
