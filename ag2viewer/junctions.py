"""Junction arcs on one shared, scope-independent signal scale."""
import math

import numpy as np
import plotly.graph_objects as go

from viewer_style import ALT, REF

MIN_SIGNAL = .5
# Fixed vertical scale in layout pixels for both rows and all three scopes.
PEAK = 96
BASE_HEIGHT = 133


# Reserve the same horizontal space as the PNG export, excluding its margins.
PNG_WIDTH = 1200
PLOT_WIDTH = PNG_WIDTH - 145 - 26
AUTO_HEIGHT = 170
LINE_STEP = 19


def label_positions(labels, first, last, *, dense):
    """Place every value. In dense rows, pack the highest labels in x order."""
    width = PLOT_WIDTH if dense else 780
    span = max(1, last-first)
    boxes = []
    # Align high labels above the tallest peak so adjacent labels can share a line.
    def order(point):
        x, y, _ = point
        return (-PEAK if dense and y > PEAK-LINE_STEP else -y, x)

    for center, y, text in sorted(labels, key=order):
        x = (center-first) * width / span
        half = 6 + len(text)*3.6
        bottom = (PEAK if dense and y > PEAK-LINE_STEP else y) + 5
        while True:
            neighbors = [(bx,bw) for bx,by,bw in boxes if abs(by-bottom) < 18]
            choices = [x, half, width-half]
            for bx,bw in neighbors:
                choices.extend((bx-bw-half, bx+bw+half))
            available = [pos for pos in choices if half <= pos <= width-half
                         and abs(pos-x) <= max(65,half)
                         and all(abs(pos-bx) >= half+bw-.01 for bx,bw in neighbors)]
            if available:
                break
            bottom += LINE_STEP
        pos = min(available, key=lambda p: abs(p-x))
        boxes.append((pos, bottom, half))
        yield center, y, text, first+pos*span/width, bottom


def dimensions(positions):
    top, below = BASE_HEIGHT, 9
    for values in positions.values():
        for *_, offset in values:
            if offset > 0:
                top = max(top, math.ceil(offset)+29)
            else:
                below = max(below, 19-offset)
    return top+below-9, below


def full_positions(groups, first, last, *, dense=False):
    positions = {"REF": [], "ALT": []}
    for allele, values in positions.items():
        labels = [pair[allele] for _, pair in groups if allele in pair]
        for above in (True, False):
            subset = [p for p in labels if bool(p[1]) == above]
            for x,y,text,tx,offset in label_positions(subset, first, last, dense=dense):
                values.append((x,y,text,tx,offset if above else -offset))
                # Stop the trial layout as soon as it would exceed the height budget.
                if not dense and (offset+29 if above else BASE_HEIGHT+offset+10) > AUTO_HEIGHT:
                    return None
    return positions


def compact_position(label, boxes, first, last):
    """Try a short leader and at most one extra line above an arc."""
    center, peak, text = label
    span = max(1, last-first)
    x = (center-first)*PLOT_WIDTH/span
    half = 5 + len(text)*3.6
    step, limit = (6, 18) if peak else (15, 75)
    options = []
    for lift in ([0, LINE_STEP] if peak else [0]):
        ty = peak+5+lift if peak else -5
        for dx in range(-limit, limit+1, step):
            tx = min(PLOT_WIDTH-half, max(half, x+dx))
            if any(abs(ty-by)<18 and abs(tx-bx)<bw+half for bx,by,bw in boxes):
                continue
            options.append((abs(tx-x)+lift*.65, tx, ty))
    if options:
        _, tx, ty = min(options)
        return (*label, first+tx*span/PLOT_WIDTH, ty), (tx,ty,half)
    return None


def compact_positions(groups, first, last, focus):
    def priority(group):
        j, _ = group
        paired = j["REF"] is not None and j["ALT"] is not None
        # A missing allele has no delta. Rank those by the available signal.
        score = abs(j["REF"]-j["ALT"]) if paired else max(v for v in (j["REF"],j["ALT"]) if v is not None)
        return (j["donor"], j["acceptor"]) != focus, not paired, -score

    positions = {"REF": [], "ALT": []}
    boxes = {"REF": [], "ALT": []}
    count = 0
    for _, pair in sorted(groups, key=priority):
        pending = {a: compact_position(label, boxes[a], first, last) for a,label in pair.items()}
        # Reserve both sides together. A failed pair must not block later labels.
        if None in pending.values():
            continue
        for allele, (point, box) in pending.items():
            positions[allele].append(point)
            boxes[allele].append(box)
        count += 1
    return positions, count


def layout_junctions(junctions, axis, first, last, maximum, label_mode, focus=None):
    """Build all eligible arcs independently of which values will be printed."""
    scale = PEAK / math.log1p(max(maximum, MIN_SIGNAL))
    arcs = {"REF": [], "ALT": []}
    groups = []
    for junction in junctions:
        start, end = sorted((axis.x(junction["donor"]), axis.x(junction["acceptor"])))
        center = (start+end)/2
        pair = {}
        for allele in arcs:
            value = junction[allele]
            if value is None:
                continue
            peak = 0
            if value >= MIN_SIGNAL:
                peak = math.log1p(value)*scale
                arcs[allele].append((start, end, peak, junction))
            if label_mode != "none" and first <= center <= last:
                text = f"{value:.2f}" if peak else f"{value:.6f}"
                pair[allele] = (center, peak, text)
        if pair:
            groups.append((junction,pair))

    count = len(groups)
    positions = full_positions(groups, first, last)
    if positions is None or dimensions(positions)[0] > AUTO_HEIGHT:
        if label_mode == "auto":
            positions, count = compact_positions(groups, first, last, focus)
        else:
            positions = full_positions(groups, first, last, dense=True)
    rows = {a: (arcs[a], positions[a]) for a in arcs}
    height, below = dimensions(positions)
    return rows, height, below, count, len(groups)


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
