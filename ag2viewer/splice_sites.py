"""Signed splice-site changes on paired reference bases, before zoom or binning."""
from dataclasses import dataclass
from html import escape

import numpy as np
import plotly.graph_objects as go

from viewer_style import GAIN, LOSS, MUTED
from .junctions import PLOT_WIDTH

EXTRA_PEAK_MIN = 0.10


@dataclass(frozen=True)
class SiteChange:
    site: str
    direction: str
    position: int | None = None
    ref: float | None = None
    alt: float | None = None
    missing: bool = False
    additional: bool = False

    @property
    def color(self):
        return GAIN if self.direction == "gain" else LOSS

    @property
    def delta(self):
        return self.alt - self.ref if self.position is not None else None

    @property
    def signed(self):
        # Avoid displaying small nonzero changes as zero.
        v = self.delta
        if v is None:
            return "—"
        return (f"{v:+.4f}" if abs(v) >= .0001 else f"{v:+.2g}").replace("-", "−")


def _local_peaks(values):
    """Treat a flat summit as one peak at its lowest coordinate. Gaps are -inf."""
    starts = np.flatnonzero(np.r_[True, values[1:] != values[:-1]])
    levels = values[starts]
    # Allow for subtraction roundoff at the inclusive boundary (e.g. 0.3 - 0.2).
    peaks = ((levels >= EXTRA_PEAK_MIN - np.finfo(float).eps) &
             (levels > np.r_[-np.inf, levels[:-1]]) &
             (levels > np.r_[levels[1:], -np.inf]))
    return starts[peaks]


def site_changes(frame, start, end, *, include_extra=False):
    """Find the four gene extrema and optional secondary peaks before slicing the view."""
    gene = frame.loc[start:end]
    changes = []
    for site in ("donor", "acceptor"):
        ref = gene[site+"_REF"].to_numpy(dtype=float)
        alt = gene[site+"_ALT"].to_numpy(dtype=float)
        valid = np.isfinite(ref) & np.isfinite(alt)
        delta = alt - ref
        for direction, sign in (("gain", 1), ("loss", -1)):
            if not valid.any():
                changes.append(SiteChange(site, direction, missing=True))
                continue
            strength = np.where(valid, sign*delta, -np.inf)
            best = np.argmax(strength)
            if strength[best] <= 0:
                changes.append(SiteChange(site, direction))
                continue
            changes.append(SiteChange(site, direction, int(gene.index[best]), float(ref[best]), float(alt[best])))
            if include_extra:
                for i in _local_peaks(strength):
                    if i != best:
                        changes.append(SiteChange(site, direction, int(gene.index[i]),
                                                  float(ref[i]), float(alt[i]), additional=True))
    return changes


def change_card(change, chrom):
    gain = change.direction == "gain"
    title = f"{change.site.title()} {change.direction}"
    if change.position is None:
        detail = "比較可能な塩基なし" if change.missing else ("増加なし" if gain else "低下なし")
        pair = ""
    else:
        detail = f"{escape(chrom)}:{change.position:,}"
        pair = f"{change.ref:.3f} → {change.alt:.3f}"
        if f"{change.ref:.3f}" == f"{change.alt:.3f}":
            pair = f"{change.ref:.6g} → {change.alt:.6g}"
    return (f'<div class="summary site-card"><b><span style="color:{change.color}">'
            f'{"▲" if gain else "▼"}</span> {title}</b>'
            f'<div class="site-values"><strong style="color:{change.color}">{change.signed}</strong>'
            f'<span>{pair}</span></div><small>{detail}</small></div>')


def signed_stems(positions, delta):
    """One independent vertical segment per site; no line joining tiny changes at zero."""
    x = np.asarray(positions, dtype=float)
    y = np.asarray(delta, dtype=float)
    for sign, color in ((1, GAIN), (-1, LOSS)):
        keep = np.isfinite(y) & (sign*y > 0)
        ends = y[keep]
        gap = np.full(len(ends), np.nan)
        yield (np.column_stack((x[keep], x[keep], gap)).ravel(),
               np.column_stack((np.zeros_like(ends), ends, gap)).ravel(), color)


def signed_lines(positions, delta):
    """Split the line at zero crossings. Never join across missing values."""
    x = np.asarray(positions, dtype=float)
    y = np.asarray(delta, dtype=float)
    left, right = y[:-1], y[1:]
    crossing = np.flatnonzero(((left < 0) & (right > 0)) | ((left > 0) & (right < 0)))
    if crossing.size:
        fraction = left[crossing] / (left[crossing] - right[crossing])
        zero = x[crossing] + fraction * (x[crossing+1] - x[crossing])
        x = np.insert(x, crossing+1, zero)
        y = np.insert(y, crossing+1, 0.)
    for sign, color in ((1, GAIN), (-1, LOSS)):
        keep = sign*y > 0
        edge = np.zeros(len(y), dtype=bool)
        edge[1:] |= keep[:-1]
        edge[:-1] |= keep[1:]
        yield x, np.where(keep | (edge & (y == 0)), y, np.nan), color


# Keep the scale fixed while allowing extra space above/below crowded tracks.
HALF_HEIGHT = 43
SCALE = HALF_HEIGHT / 1.22
LANE = 32


@dataclass
class SiteLayout:
    # Each point keeps its true projected x; a missing label does not hide its marker.
    points: list[tuple[SiteChange, float, tuple[float, float] | None]]
    top: int = HALF_HEIGHT
    bottom: int = HALF_HEIGHT

    @property
    def height(self):
        return self.top + self.bottom


def layout_site(changes, site, axis, index, mode):
    """Keep maxima first, then place secondary labels by decreasing absolute change."""
    layout = SiteLayout([])
    if mode == "none":
        return layout
    first, span = int(index[0]), max(1, int(index[-1])-int(index[0]))
    visible = [c for c in changes if c.site == site and c.position is not None
               and axis.x(c.position) in index]
    for gain in (True, False):
        group = [c for c in visible if (c.delta > 0) == gain]
        group.sort(key=lambda c: (c.additional, -abs(c.delta), c.position))
        xs = [(axis.x(c.position)-first)*PLOT_WIDTH/span for c in group]
        lanes = [[]]
        for change, x in zip(group, xs):
            half = 43 if change.additional else 54
            # Face away from the closest peak so a close pair can flank its markers.
            neighbor = min((v for v in xs if v != x), key=lambda v: abs(v-x), default=float("inf"))
            side = 1 if x > neighbor else -1
            if abs(x-neighbor) > 110:
                side = 1 if x < PLOT_WIDTH/2 else -1
            choices = [x + d*(half+12) for d in (side,-side)]
            lane = 0
            label = None
            while True:
                if lane == len(lanes):
                    lanes.append([])
                for center in choices:
                    if not half <= center <= PLOT_WIDTH-half:
                        continue
                    if any(abs(center-other) < half+w for other,w in lanes[lane]):
                        continue
                    if not lane and change.additional and any(abs(center-v) < half+4 for v in xs):
                        continue
                    lanes[lane].append((center,half))
                    y = HALF_HEIGHT + (lane-.5)*LANE if lane else min(24, max(19, abs(change.delta)*SCALE))
                    label = (first+center*span/PLOT_WIDTH, (y if gain else -y)/SCALE)
                    break
                # Auto allows one extra line per direction; all keeps adding lines.
                if label is not None or (mode == "auto" and lane == 1):
                    break
                lane += 1
                offsets = (0, -half, half) if mode == "auto" else (0, -half, half, -2*half, 2*half)
                choices = [min(PLOT_WIDTH-half, max(half, x+dx)) for dx in offsets]
            layout.points.append((change, axis.x(change.position), label))
        if gain:
            layout.top += (len(lanes)-1)*LANE
        else:
            layout.bottom += (len(lanes)-1)*LANE
    return layout


def mark_changes(fig, row, layout):
    """Draw leaders first, without moving any peak from its measured position."""
    for change, x, label in layout.points:
        if label is None:
            continue
        tx, ty = label
        if change.additional or abs(ty) > 1.22:
            fig.add_trace(go.Scatter(x=[x,tx], y=[change.delta,ty], mode="lines", hoverinfo="skip",
                                     line=dict(color=change.color,width=.8),opacity=.55), row=row,col=1)
        title = "" if change.additional else change.direction.title()+" "
        fig.add_annotation(row=row, col=1, x=tx, y=ty,
                           text=(f"<b>{title}{change.signed}</b><br>"
                                 f"<span style='font-size:10px;color:{MUTED}'>{change.position:,}</span>"),
                           showarrow=False, font=dict(color=change.color,size=11 if change.additional else 12),
                           bgcolor="rgba(255,255,255,.9)")
    for change, x, _ in layout.points:
        if change.additional:
            marker = dict(symbol="circle", size=6, color="white", line=dict(color=change.color, width=1.5))
        else:
            marker = dict(symbol="triangle-up" if change.delta > 0 else "triangle-down",
                          size=10, color=change.color)
        fig.add_trace(go.Scatter(x=[x], y=[change.delta], mode="markers", marker=marker, cliponaxis=False,
                      hovertemplate=(f"{change.site.title()} {change.direction} · {change.signed}<br>"
                                     f"{change.position:,}<extra></extra>")), row=row, col=1)
    fig.update_yaxes(range=[-layout.bottom/SCALE, layout.top/SCALE], tickvals=[-1,0,1], row=row,col=1)
