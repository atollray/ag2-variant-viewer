"""Signed splice-site changes on paired reference bases, before zoom or binning."""
from dataclasses import dataclass
from html import escape

import numpy as np
import plotly.graph_objects as go

from viewer_style import GAIN, LOSS, MUTED


@dataclass(frozen=True)
class SiteChange:
    site: str
    direction: str
    position: int | None = None
    ref: float | None = None
    alt: float | None = None
    missing: bool = False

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


def site_changes(frame, start, end):
    """Return gain and loss for each site. Ties use the first genomic position."""
    gene = frame.loc[start:end]
    changes = []
    for site in ("donor", "acceptor"):
        ref = gene[site+"_REF"].to_numpy(dtype=float)
        alt = gene[site+"_ALT"].to_numpy(dtype=float)
        valid = np.flatnonzero(np.isfinite(ref) & np.isfinite(alt))
        delta = alt[valid] - ref[valid]
        for direction, sign in (("gain", 1), ("loss", -1)):
            if not len(valid):
                change = SiteChange(site, direction, missing=True)
            else:
                k = np.argmax(sign*delta)
                if sign*delta[k] > 0:
                    i = valid[k]
                    change = SiteChange(site, direction, int(gene.index[i]), float(ref[i]), float(alt[i]))
                else:
                    change = SiteChange(site, direction)
            changes.append(change)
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


def mark_changes(fig, row, changes, site, axis, index):
    """Mark gene-wide extrema only when their reference positions are visible."""
    for change in changes:
        if change.site != site or change.position is None:
            continue
        x = axis.x(change.position)
        if x not in index:
            continue
        gain = change.direction == "gain"
        y = change.delta
        fig.add_trace(go.Scatter(x=[x], y=[y], mode="markers", hoverinfo="skip",
                      marker=dict(symbol="triangle-up" if gain else "triangle-down",
                                  size=10, color=change.color)), row=row, col=1)
        # Put gains above and losses below zero, with labels facing into the plot.
        right = x < (index[0]+index[-1])/2
        # Keep both lines of text inside their half of the track.
        shift = max(0, 19 - abs(y)*35) - max(0, abs(y)*35 - 24)
        fig.add_annotation(row=row, col=1, x=x, y=y,
                           text=(f"<b>{change.direction.title()} {change.signed}</b><br>"
                                 f"<span style='font-size:10px;color:{MUTED}'>{change.position:,}</span>"),
                           align="left" if right else "right",
                           xanchor="left" if right else "right", xshift=8 if right else -8,
                           yshift=shift if gain else -shift,
                           showarrow=False, font=dict(color=change.color,size=12),
                           bgcolor="rgba(255,255,255,.9)")
