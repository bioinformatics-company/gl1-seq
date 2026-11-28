"""Figures for the paper from the campaign's report (results/v4_campaign.json), as SVG files written
with the Python standard library only (bench/v4/report.py calls this; or run it alone):

    python3 -I bench/v4/figures.py WORK/results/v4_campaign.json OUT_DIR

Static figures for print and for V4_RESULTS.md; every number they show is also in the report's
tables (the table view), and every mark carries its value as a tooltip. One categorical palette in
a fixed order (bench/v4/README.md, validated for colour-vision deficiency on adjacent marks), one
colour per arm in every figure, one y-axis per chart, thin marks with rounded data ends, a legend
for two or more series, selective direct labels, a recessive grid; light by default, with the
palette's dark steps for viewers that ask for a dark scheme.
"""
from __future__ import annotations

import json
import math
import os
import sys
from typing import Dict, List, Optional, Sequence, Tuple

# one fixed palette slot per arm (the order is the palette's validated order)
ARMS = ["full", "gl1seq", "gl1seq.stationary", "gl1seq.tie-free", "leviosam2", "airlift", "crossmap_bam", "region_remap", "crossmap_vcf"]
ARM_LABEL = {"full": "full recomputation", "gl1seq": "gl1-seq", "gl1seq.stationary": "gl1-seq (stationary)",
             "gl1seq.tie-free": "gl1-seq (tie-free)", "leviosam2": "LevioSAM2", "crossmap_bam": "CrossMap (BAM)",
             "region_remap": "region re-mapping", "crossmap_vcf": "CrossMap (VCF)",
             "region_remap_wide": "region re-mapping, wide", "bcftools_liftover": "BCFtools/liftover",
             # 5.11.5
             "crossmap_vcf_norm": "CrossMap (VCF, normalized input)", "bcftools_liftover_norm": "BCFtools/liftover (normalized input)",
             "region_remap_wide_evidence": "region re-mapping, wide, gl1-seq's call plan",
             # 5.11.7
             "airlift": "AirLift"}
SLOT = {"full": 0, "gl1seq": 1, "gl1seq.stationary": 1, "gl1seq.tie-free": 2, "leviosam2": 3, "crossmap_bam": 4,
        "region_remap": 5, "crossmap_vcf": 6}
LIGHT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
DARK = ["#3987e5", "#d95926", "#199e70", "#c98500", "#d55181", "#008300", "#9085e9", "#e66767"]

STYLE = """<style>
.bg{fill:#fcfcfb}.t1{fill:#0b0b0b}.t2{fill:#52514e}.t3{fill:#898781}.grid{stroke:#e1e0d9}.axis{stroke:#c3c2b7}
.ink{stroke:#52514e}.ring{stroke:#fcfcfb}
%s
text{font-family:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
.title{font-size:15px;font-weight:600}.sub{font-size:12px}.lab{font-size:12px}.tick{font-size:11px;font-variant-numeric:tabular-nums}
@media (prefers-color-scheme: dark){.bg{fill:#1a1a19}.t1{fill:#f0efec}.t2{fill:#c3c2b7}.t3{fill:#898781}.grid{stroke:#2c2c2a}
.axis{stroke:#383835}.ink{stroke:#c3c2b7}.ring{stroke:#1a1a19}
%s}
</style>"""


def _series_css(pal: Sequence[str]) -> str:
    return "\n".join(".s%d{fill:%s}.l%d{stroke:%s}" % (i, c, i, c) for i, c in enumerate(pal))


def esc(s) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def label(arm: str) -> str:
    return ARM_LABEL.get(arm, arm)


def slot(arm: str) -> int:
    return SLOT.get(arm, 7)


def legend_items(arms: Sequence[str]) -> List[Tuple[str, int]]:
    """Legend entries for arms: the stationary rule is gl1-seq's default, so it shares gl1-seq's
    entry (and colour); duplicates are dropped."""
    out: List[Tuple[str, int]] = []
    for a in arms:
        it = ("gl1-seq" if a in ("gl1seq", "gl1seq.stationary") else label(a), slot(a))
        if it not in out:
            out.append(it)
    return out


def fig_width(base: float, title: str, subtitle: str) -> int:
    """At least wide enough for the title and the subtitle."""
    return int(max(base, text_w(title, 15) * 1.06 + 40, text_w(subtitle, 12) + 40))


def text_w(s: str, px: float = 12) -> float:
    """Approximate width of a label in the figure's sans-serif face."""
    return 0.58 * px * len(s)


def nice_max(v: float) -> Tuple[float, float]:
    """A clean axis maximum and tick step for values up to v."""
    if v <= 0:
        return 1.0, 0.25
    raw = v / 4.5
    p = 10 ** math.floor(math.log10(raw))
    step = p
    for m in (1, 2, 2.5, 5, 10):
        if m * p >= raw:
            step = m * p
            break
    return step * math.ceil(v / step - 1e-9), step


def fmt_num(v: float) -> str:
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 10000:
        return "%.0fK" % (v / 1000)
    if a >= 1000:
        return ("%.1fK" % (v / 1000)).replace(".0K", "K")
    if a >= 10 or v == int(v):
        return "%.0f" % v
    if a >= 1:
        return ("%.1f" % v).rstrip("0").rstrip(".")
    return ("%.2f" % v).rstrip("0").rstrip(".")


def fmt_pct(v: float) -> str:
    """A fraction as a percentage with as many digits as it needs."""
    p = 100 * v
    if p == 0:
        return "0%"
    if p >= 10:
        return "%.0f%%" % p
    if p >= 1:
        return ("%.1f" % p).rstrip("0").rstrip(".") + "%"
    d = max(0, -int(math.floor(math.log10(p))))
    return ("%." + str(d) + "f%%") % p


def time_unit(max_s: float) -> Tuple[float, str]:
    """Seconds, minutes or hours, whichever reads best for values up to max_s seconds."""
    if max_s < 120:
        return 1.0, "seconds"
    if max_s < 2 * 3600:
        return 60.0, "minutes"
    return 3600.0, "hours"


class Fig:
    def __init__(self, w: int, h: int, title: str, subtitle: str = ""):
        self.w, self.h = w, h
        self.el: List[str] = ['<rect class="bg" x="0" y="0" width="%d" height="%d"/>' % (w, h),
                              '<text class="t1 title" x="16" y="24">%s</text>' % esc(title)]
        if subtitle:
            self.el.append('<text class="t2 sub" x="16" y="42">%s</text>' % esc(subtitle))

    def add(self, s: str) -> None:
        self.el.append(s)

    def legend(self, items: List[Tuple[str, int]], x: float, y: float, max_w: Optional[float] = None) -> float:
        """Swatch + label per item, wrapping at max_w; returns the y of the last row."""
        max_w = max_w or (self.w - x - 16)
        cx, cy = x, y
        for lab, s in items:
            w = 14 + text_w(lab) + 18
            if cx > x and cx + w - x > max_w:
                cx, cy = x, cy + 18
            self.add('<rect class="s%d" x="%.1f" y="%.1f" width="10" height="10" rx="2"/>' % (s, cx, cy - 9))
            self.add('<text class="t2 lab" x="%.1f" y="%.1f">%s</text>' % (cx + 14, cy, esc(lab)))
            cx += w
        return cy

    def save(self, path: str) -> None:
        css = STYLE % (_series_css(LIGHT), _series_css(DARK))
        with open(path + ".tmp", "w") as f:
            f.write('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" role="img">\n'
                    % (self.w, self.h, self.w, self.h))
            f.write(css + "\n" + "\n".join(self.el) + "\n</svg>\n")
        os.replace(path + ".tmp", path)


def col_path(x: float, y_top: float, w: float, y_base: float, r: float = 4.0) -> str:
    """A column with a rounded top (its data end) and a square base on the axis."""
    h = y_base - y_top
    if h <= 0.3:
        return ""
    r = min(r, w / 2, h)
    return ("M%.1f,%.1f L%.1f,%.1f Q%.1f,%.1f %.1f,%.1f L%.1f,%.1f Q%.1f,%.1f %.1f,%.1f L%.1f,%.1f Z"
            % (x, y_base, x, y_top + r, x, y_top, x + r, y_top, x + w - r, y_top, x + w, y_top, x + w, y_top + r, x + w, y_base))


def legend_rows(fig_w: float, items: Sequence[str], x0: float = 70) -> int:
    rows, cx = 1, x0
    for lab in items:
        w = 14 + text_w(lab) + 18
        if cx > x0 and cx + w > fig_w - 16:
            rows, cx = rows + 1, x0
        cx += w
    return rows


def grouped_bars(path: str, title: str, subtitle: str, groups: List[str], series: List[str],
                 values: Dict[Tuple[str, str], float], y_label: str, tip: Optional[Dict[Tuple[str, str], str]] = None,
                 err: Optional[Dict[Tuple[str, str], Tuple[float, float]]] = None, log: bool = False, pct: bool = False,
                 value_fmt=None) -> bool:
    """Columns per group (x) and series (colour, fixed per arm); `tip` labels chosen columns' tips;
    `err` adds interval whiskers; `log` a log axis (positive values only); `pct` percent ticks."""
    vals = [v for v in values.values() if v is not None and v > 0]
    if not vals:
        return False
    present = [s for s in series if any(values.get((g, s)) for g in groups)]
    W0 = fig_width(max(560, 110 + len(groups) * (max(1, len(present)) * 26 + 34)), title, subtitle)
    legs = legend_items(present)
    nleg = legend_rows(W0, [x[0] for x in legs]) if len(legs) >= 2 else 0
    H0 = 400 + 18 * max(0, nleg - 1)
    fig = Fig(W0, H0, title, subtitle)
    x0, y0 = 70, 64
    W, H = W0 - x0 - 20, H0 - y0 - 66 - 18 * max(0, nleg - 1)
    if err:
        vals += [b for (a, b) in err.values() if b and b > 0]
    if log:
        lo = 10 ** math.floor(math.log10(min(vals)) - 1e-9)
        hi = 10 ** math.ceil(math.log10(max(vals) * 1.0001))
        if hi <= lo:
            hi = lo * 10

        def Y(v):
            return y0 + H - (math.log10(max(v, lo)) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * H
        ticks, t = [], lo
        while t <= hi * 1.0001:
            ticks.append(t)
            t *= 10
    else:
        top, step = nice_max(max(vals) * 1.12)

        def Y(v):
            return y0 + H - v / top * H
        ticks = [i * step for i in range(int(round(top / step)) + 1)]
    for t in ticks:
        y = Y(t)
        fig.add('<line class="grid" x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke-width="1"/>' % (x0, y, x0 + W, y))
        lab = fmt_pct(t) if pct else (("%g" % t) if log else fmt_num(t))
        fig.add('<text class="t3 tick" x="%d" y="%.1f" text-anchor="end">%s</text>' % (x0 - 6, y + 4, lab))
    fig.add('<line class="axis" x1="%d" y1="%d" x2="%d" y2="%d" stroke-width="1"/>' % (x0, y0 + H, x0 + W, y0 + H))
    fig.add('<text class="t2 lab" transform="translate(16,%d) rotate(-90)" text-anchor="middle">%s</text>' % (y0 + H // 2, esc(y_label)))
    gw = W / len(groups)
    bw = max(6.0, min(24.0, (gw - 16) / max(1, len(present)) - 2))
    vf = value_fmt or (fmt_pct if pct else (lambda v: "%.3g" % v))
    for gi, g in enumerate(groups):
        here = [s for s in present if values.get((g, s)) is not None]
        total = len(here) * (bw + 2) - 2
        bx = x0 + gi * gw + (gw - total) / 2
        for s in here:
            v = values[(g, s)]
            if v is None or v <= 0:
                bx += bw + 2
                continue
            base = y0 + H
            p = col_path(bx, Y(v), bw, base)
            if p:
                fig.add('<path class="s%d" d="%s"><title>%s, %s: %s</title></path>' % (slot(s), p, esc(g), esc(label(s)), esc(vf(v))))
            if err and (g, s) in err and err[(g, s)][0] is not None:
                a, b = err[(g, s)]
                cx = bx + bw / 2
                fig.add('<path class="ink" fill="none" stroke-width="1" d="M%.1f,%.1f V%.1f M%.1f,%.1f H%.1f M%.1f,%.1f H%.1f"/>'
                        % (cx, Y(a), Y(b), cx - 3, Y(a), cx + 3, cx - 3, Y(b), cx + 3))
            if tip and (g, s) in tip:
                ty = Y(v) - 5
                if err and (g, s) in err and err[(g, s)][1]:
                    ty = min(ty, Y(err[(g, s)][1]) - 5)
                fig.add('<text class="t2 tick" x="%.1f" y="%.1f" text-anchor="middle">%s</text>' % (bx + bw / 2, ty, esc(tip[(g, s)])))
            bx += bw + 2
        fig.add('<text class="t2 lab" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + gi * gw + gw / 2, y0 + H + 18, esc(g)))
    if len(legs) >= 2:
        fig.legend(legs, x0, y0 + H + 44)
    fig.save(path)
    return True


def lines(path: str, title: str, subtitle: str, x_label: str, y_label: str, series: Dict[str, List[Tuple[float, float]]],
          x_fmt=fmt_num, x_from_zero: bool = False) -> bool:
    pts = [p for v in series.values() for p in v if p[1] is not None]
    if not pts:
        return False
    fw = fig_width(680, title, subtitle)
    fig = Fig(fw, 420, title, subtitle)
    x0, y0, W, H = 70, 64, fw - 70 - 170, 420 - 64 - 76
    xmin, xmax = (0.0 if x_from_zero else min(p[0] for p in pts)), max(p[0] for p in pts)
    if xmax == xmin:
        xmin, xmax = xmin - 0.5, xmax + 0.5
    top, step = nice_max(max(p[1] for p in pts) * 1.1)

    def X(v):
        return x0 + (v - xmin) / (xmax - xmin) * W

    def Y(v):
        return y0 + H - v / top * H
    for i in range(int(round(top / step)) + 1):
        t = i * step
        fig.add('<line class="grid" x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke-width="1"/>' % (x0, Y(t), x0 + W, Y(t)))
        fig.add('<text class="t3 tick" x="%d" y="%.1f" text-anchor="end">%s</text>' % (x0 - 6, Y(t) + 4, fmt_num(t)))
    for t in sorted({p[0] for p in pts} | ({0.0} if x_from_zero else set())):
        fig.add('<text class="t3 tick" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (X(t), y0 + H + 16, esc(x_fmt(t))))
    fig.add('<line class="axis" x1="%d" y1="%d" x2="%d" y2="%d" stroke-width="1"/>' % (x0, y0 + H, x0 + W, y0 + H))
    fig.add('<text class="t2 lab" x="%d" y="%d" text-anchor="middle">%s</text>' % (x0 + W // 2, y0 + H + 36, esc(x_label)))
    fig.add('<text class="t2 lab" transform="translate(16,%d) rotate(-90)" text-anchor="middle">%s</text>' % (y0 + H // 2, esc(y_label)))
    ends = []
    for name, v in series.items():
        v = sorted(p for p in v if p[1] is not None)
        if not v:
            continue
        s = slot(name)
        d = " ".join(("M" if i == 0 else "L") + "%.1f,%.1f" % (X(a), Y(b)) for i, (a, b) in enumerate(v))
        fig.add('<path class="l%d" fill="none" stroke-width="2" stroke-linejoin="round" stroke-linecap="round" d="%s"/>' % (s, d))
        for a, b in v:
            fig.add('<circle class="s%d ring" cx="%.1f" cy="%.1f" r="4.5" stroke-width="2"><title>%s: %s at %s</title></circle>'
                    % (s, X(a), Y(b), esc(label(name)), fmt_num(b), esc(x_fmt(a))))
        ends.append([Y(v[-1][1]) + 4, X(v[-1][0]) + 10, label(name)])
    ends.sort()
    for i in range(1, len(ends)):                    # keep direct labels apart
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + 14)
    for y, x, lab in ends:
        fig.add('<text class="t2 lab" x="%.1f" y="%.1f">%s</text>' % (x, y, esc(lab)))
    if len(legend_items(list(series))) >= 2:
        fig.legend(legend_items(list(series)), x0, 420 - 14)
    fig.save(path)
    return True


def scatter_ci(path: str, title: str, subtitle: str, points: List[Tuple[str, float, float, float, float]]) -> bool:
    """Estimate (with its interval) against the measured value on one scale, with the identity line."""
    if not points:
        return False
    fig = Fig(fig_width(600, title, subtitle), 480, title, subtitle)
    x0, y0, S = 80, 64, 360
    vmax = max([max(p[3], p[4]) for p in points] + [0.05])
    top, step = nice_max(min(1.0, vmax * 1.1))

    def P(v):
        return min(v, top) / top * S
    for i in range(int(round(top / step)) + 1):
        t = i * step
        fig.add('<line class="grid" x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke-width="1"/>' % (x0, y0 + S - P(t), x0 + S, y0 + S - P(t)))
        fig.add('<line class="grid" x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke-width="1"/>' % (x0 + P(t), y0, x0 + P(t), y0 + S))
        fig.add('<text class="t3 tick" x="%d" y="%.1f" text-anchor="end">%s</text>' % (x0 - 6, y0 + S - P(t) + 4, fmt_pct(t)))
        fig.add('<text class="t3 tick" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + P(t), y0 + S + 16, fmt_pct(t)))
    fig.add('<line class="axis" x1="%d" y1="%d" x2="%d" y2="%d" stroke-width="1" stroke-dasharray="4 3"/>' % (x0, y0 + S, x0 + S, y0))
    fig.add('<text class="t2 lab" x="%d" y="%d" text-anchor="middle">pairs re-mapped, measured on every pair</text>' % (x0 + S // 2, y0 + S + 38))
    fig.add('<text class="t2 lab" transform="translate(22,%d) rotate(-90)" text-anchor="middle">estimated from a prefix (95%% interval)</text>' % (y0 + S // 2))
    placed: List[Tuple[float, float, float]] = []      # (x0, x1, y) of labels already placed
    marks = []
    for lab, est, lo, hi, meas in sorted(points, key=lambda p: -p[1]):
        x, y = x0 + P(meas), y0 + S - P(est)
        fig.add('<path class="ink" fill="none" stroke-width="1" d="M%.1f,%.1f V%.1f M%.1f,%.1f H%.1f M%.1f,%.1f H%.1f"/>'
                % (x, y0 + S - P(lo), y0 + S - P(hi), x - 3, y0 + S - P(lo), x + 3, x - 3, y0 + S - P(hi), x + 3))
        marks.append('<circle class="s1 ring" cx="%.1f" cy="%.1f" r="4.5" stroke-width="2"><title>%s: estimate %s (%s to %s), measured %s</title></circle>'
                     % (x, y, esc(lab), fmt_pct(est), fmt_pct(lo), fmt_pct(hi), fmt_pct(meas)))
        w = text_w(lab, 11)
        left = x + 8 + w > fig.w - 8                 # no room on the right: label on the left
        lx0 = x - 8 - w if left else x + 8
        ly = y + 4
        while any(a < lx0 + w and lx0 < b and abs(ly - c) < 13 for a, b, c in placed):
            ly += 13
        placed.append((lx0, lx0 + w, ly))
        fig.add('<text class="t2 tick" x="%.1f" y="%.1f">%s</text>' % (lx0, ly, esc(lab)))
    for m in marks:
        fig.add(m)
    fig.save(path)
    return True


def stacked_h(path: str, title: str, subtitle: str, rows: List[Tuple[str, List[Tuple[str, float]]]], kinds: List[str],
              axis_label: str, pct: bool = False, top: Optional[float] = None) -> bool:
    """Horizontal stacked bars, one row per entity, one colour per kind (2px surface gaps)."""
    if not rows:
        return False
    lw = max([text_w(r[0]) for r in rows] + [60]) + 24
    fw = fig_width(760, title, subtitle)
    nleg = legend_rows(fw, kinds, lw)
    h = 64 + 30 * len(rows) + 54 + 18 * nleg
    fig = Fig(fw, int(h), title, subtitle)
    x0, y0 = lw, 60
    W = fw - x0 - 60
    tot = max([sum(v for _, v in r) for _, r in rows] + [1e-12])
    if top is None:
        top, step = nice_max(tot * 1.04)
    else:
        step = nice_max(top)[1]
    nrow = 30 * len(rows)
    for i in range(int(round(top / step)) + 1):
        t = i * step
        x = x0 + t / top * W
        fig.add('<line class="grid" x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke-width="1"/>' % (x, y0, x, y0 + nrow))
        fig.add('<text class="t3 tick" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x, y0 + nrow + 14, fmt_pct(t) if pct else fmt_num(t)))
    fig.add('<text class="t2 lab" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + W / 2, y0 + nrow + 32, esc(axis_label)))
    for ri, (lab, parts) in enumerate(rows):
        y = y0 + ri * 30 + 6
        fig.add('<text class="t2 lab" x="%.1f" y="%.1f" text-anchor="end">%s</text>' % (x0 - 8, y + 13, esc(lab)))
        cx = x0
        live = [(k, v) for k, v in parts if v > 0]
        for j, (kind, v) in enumerate(live):
            w = v / top * W
            last = j == len(live) - 1
            ww = max(0.8, w - (0 if last else 2))
            k = kinds.index(kind)
            tipv = fmt_pct(v) if pct else fmt_num(v)
            if last and ww > 8:   # the data end is rounded, the base square
                d = "M%.1f,%.1f H%.1f Q%.1f,%.1f %.1f,%.1f V%.1f Q%.1f,%.1f %.1f,%.1f H%.1f Z" % (
                    cx, y, cx + ww - 4, cx + ww, y, cx + ww, y + 4, y + 14, cx + ww, y + 18, cx + ww - 4, y + 18, cx)
                fig.add('<path class="s%d" d="%s"><title>%s, %s: %s</title></path>' % (k, d, esc(lab), esc(kind), tipv))
            else:
                fig.add('<rect class="s%d" x="%.1f" y="%.1f" width="%.1f" height="18"><title>%s, %s: %s</title></rect>'
                        % (k, cx, y, ww, esc(lab), esc(kind), tipv))
            cx += w
        total = sum(v for _, v in live)
        fig.add('<text class="t2 tick" x="%.1f" y="%.1f">%s</text>' % (cx + 6, y + 13, fmt_pct(total) if pct else fmt_num(total)))
    fig.legend([(k, i) for i, k in enumerate(kinds)], x0, y0 + nrow + 56)
    fig.save(path)
    return True


def forest(path: str, title: str, subtitle: str, rows: List[Tuple[str, str, float, Optional[float], Optional[float]]],
           axis_label: str, ref: Optional[float] = 1.0) -> bool:
    """One row per estimate: a dot (coloured by arm) with its interval, on one shared axis."""
    if not rows:
        return False
    lw = max([text_w(r[0]) for r in rows] + [60]) + 24
    h = 64 + 28 * len(rows) + 50
    fw = fig_width(720, title, subtitle)
    fig = Fig(fw, int(h), title, subtitle)
    x0, y0 = lw, 60
    W = fw - x0 - 70
    hi = max([r[4] or r[2] for r in rows] + [ref or 0])
    top, step = nice_max(hi * 1.08)

    def X(v):
        return x0 + v / top * W
    nrow = 28 * len(rows)
    for i in range(int(round(top / step)) + 1):
        t = i * step
        fig.add('<line class="grid" x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke-width="1"/>' % (X(t), y0, X(t), y0 + nrow))
        fig.add('<text class="t3 tick" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (X(t), y0 + nrow + 14, fmt_num(t) + "×"))
    if ref is not None:
        fig.add('<line class="axis" x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke-width="1" stroke-dasharray="4 3"/>' % (X(ref), y0 - 4, X(ref), y0 + nrow))
    fig.add('<text class="t2 lab" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + W / 2, y0 + nrow + 34, esc(axis_label)))
    for i, (lab, arm, v, lo, hi_) in enumerate(rows):
        y = y0 + i * 28 + 14
        fig.add('<text class="t2 lab" x="%.1f" y="%.1f" text-anchor="end">%s</text>' % (x0 - 8, y + 4, esc(lab)))
        if lo is not None and hi_ is not None:
            fig.add('<path class="ink" fill="none" stroke-width="1" d="M%.1f,%.1f H%.1f M%.1f,%.1f V%.1f M%.1f,%.1f V%.1f"/>'
                    % (X(lo), y, X(hi_), X(lo), y - 4, y + 4, X(hi_), y - 4, y + 4))
        ci = " (95%% CI %.2f to %.2f)" % (lo, hi_) if lo is not None and hi_ is not None else ""
        fig.add('<circle class="s%d ring" cx="%.1f" cy="%.1f" r="5" stroke-width="2"><title>%s: %.2f×%s</title></circle>'
                % (slot(arm), X(v), y, esc(lab), v, ci))
        fig.add('<text class="t2 tick" x="%.1f" y="%.1f">%.2f×</text>' % (X(hi_ if hi_ is not None else v) + 9, y + 4, v))
    fig.save(path)
    return True


def dot_rows(path: str, title: str, subtitle: str, rows: List[Tuple[str, str, float]], axis_label: str,
             log: bool = False, lo: Optional[float] = None, hi: Optional[float] = None, fmt=fmt_num) -> bool:
    """One row per (group, arm): a dot coloured by arm on one shared axis (log or linear, any range,
    since dots, unlike bars, need no zero), its value beside it; rows of one group are kept together."""
    rows = [r for r in rows if r[2] is not None and (r[2] > 0 or not log)]
    if not rows:
        return False
    lw = max([text_w(r[0]) for r in rows] + [60]) + 24
    fw = fig_width(720, title, subtitle)
    legs = legend_items(list(dict.fromkeys(r[1] for r in rows)))
    groups = list(dict.fromkeys(r[0].split(" · ")[0] for r in rows))
    nrow = 26 * len(rows) + 10 * (len(groups) - 1)
    h = 64 + nrow + 50 + (26 if len(legs) >= 2 else 0)
    fig = Fig(fw, int(h), title, subtitle)
    x0, y0 = lw, 60
    W = fw - x0 - 90
    vals = [r[2] for r in rows]
    if log:
        a = lo if lo is not None else 10 ** math.floor(math.log10(min(vals)) - 1e-9)
        b = hi if hi is not None else 10 ** math.ceil(math.log10(max(vals)) + 1e-9)
        if b <= a:
            b = a * 10

        def X(v):
            return x0 + (math.log10(v) - math.log10(a)) / (math.log10(b) - math.log10(a)) * W
        ticks, t = [], a
        while t <= b * 1.0001:
            ticks.append(t)
            t *= 10
    else:
        a = lo if lo is not None else min(vals)
        b = hi if hi is not None else max(vals)
        if b <= a:
            a, b = a - 0.5, b + 0.5
        step = nice_max(b - a)[1]
        a = math.floor(a / step) * step

        def X(v):
            return x0 + (v - a) / (b - a) * W
        ticks = [a + i * step for i in range(int(round((b - a) / step)) + 1)]
    for t in ticks:
        fig.add('<line class="grid" x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke-width="1"/>' % (X(t), y0, X(t), y0 + nrow))
        fig.add('<text class="t3 tick" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (X(t), y0 + nrow + 14, esc(fmt(t))))
    fig.add('<text class="t2 lab" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (x0 + W / 2, y0 + nrow + 32, esc(axis_label)))
    y, last = y0 + 13, None
    for lab, arm, v in rows:
        g = lab.split(" · ")[0]
        if last is not None and g != last:
            y += 10
        last = g
        fig.add('<text class="t2 lab" x="%.1f" y="%.1f" text-anchor="end">%s</text>' % (x0 - 8, y + 4, esc(lab)))
        fig.add('<circle class="s%d ring" cx="%.1f" cy="%.1f" r="5" stroke-width="2"><title>%s: %s</title></circle>'
                % (slot(arm), X(v), y, esc(lab), esc(fmt(v))))
        fig.add('<text class="t2 tick" x="%.1f" y="%.1f">%s</text>' % (X(v) + 9, y + 4, esc(fmt(v))))
        y += 26
    if len(legs) >= 2:
        fig.legend(legs, x0, y0 + nrow + 58)
    fig.save(path)
    return True


def _main_rows(report: dict) -> List[dict]:
    """The main sample's E1 rows for the figures shared by every update: the arms with a palette slot
    of their own. 5.11's further arms (the headline update under other rules and without the reach
    check; wider region re-mapping; BCFtools/liftover) have figures and tables of their own."""
    return [r for r in report.get("rows", []) if not r.get("label") and r.get("sample") == (r.get("main_sample") or r.get("sample"))
            and r.get("arm") in SLOT]


def build(report: dict, out: str) -> List[Tuple[str, str]]:
    """Write every figure the report's data allow; returns (file name, caption) pairs."""
    os.makedirs(out, exist_ok=True)
    made: List[Tuple[str, str]] = []

    def done(ok: bool, name: str, caption: str) -> None:
        if ok:
            made.append((name, caption))

    rows = _main_rows(report)
    updates = list(dict.fromkeys(r["update"] for r in rows))
    smp = rows[0]["sample"] if rows else ""
    # F1: wall time per update and arm; gl1-seq's speedup on its columns
    ok_rows = [r for r in rows if r.get("wall_s") and not r.get("error") and not r.get("skipped") and r["arm"] != "crossmap_vcf"]
    if ok_rows:
        div, unit = time_unit(max(r["wall_s"] for r in ok_rows))
        vals, tips = {}, {}
        for r in ok_rows:
            vals[(r["update"], r["arm"])] = r["wall_s"] / div
            if r["kind"] == "gl1seq" and r.get("speedup"):
                tips[(r["update"], r["arm"])] = "full" if r.get("dense") else "%.1f×" % r["speedup"]
        arms = [a for a in ARMS if any(k[1] == a for k in vals)] + sorted({k[1] for k in vals} - set(ARMS))
        done(grouped_bars(os.path.join(out, "e1_wall.svg"), "Time to update %s to each new reference" % smp,
                          "Wall time per arm on one machine (all threads); above gl1-seq: speedup over full recomputation",
                          updates, arms, vals, unit, tips, value_fmt=lambda v: "%.3g %s" % (v, unit)),
             "e1_wall.svg", "E1: wall time per update and arm, gl1-seq's speedup over full recomputation.")
    # F2: where the time goes, full recomputation and gl1-seq
    srows, kinds = [], ["mapping (and merging)", "calling", "other steps"]
    st_rows = [r for r in rows if r["kind"] in ("full", "gl1seq") and r.get("steps") and not r.get("dense") and not r.get("error")]
    if st_rows:
        div, unit = time_unit(max(r.get("wall_s") or 0 for r in st_rows))
        for r in st_rows:
            parts = dict.fromkeys(kinds, 0.0)
            for k, v in r["steps"].items():
                w = (v or {}).get("wall_s") or 0
                parts[kinds[0] if k in ("map", "remap") else (kinds[1] if k == "calls" else kinds[2])] += w / div
            srows.append(("%s · %s" % (r["update"], label(r["arm"])), [(k, parts[k]) for k in kinds]))
        done(stacked_h(os.path.join(out, "e1_steps.svg"), "Where the time goes",
                       "Wall time of each step, full recomputation and gl1-seq, per update", srows, kinds, unit),
             "e1_steps.svg", "E1: wall time per step for full recomputation and gl1-seq.")
    # F3: why gl1-seq re-maps the pairs it re-maps
    rr, rk = [], ["block (changed sequence)", "moved (stationary rule)", "tie (tie-free rule)", "too many minimizers",
                  "lost minimizers that may matter (vanish rule)"]
    vanish_keys = ("vanish_absent", "vanish_status", "vanish_selection", "vanish_tie", "vanish_footprint", "vanish_moved")
    for r in rows:
        if r["kind"] == "gl1seq" and r.get("by_reason") and r.get("pairs") and not r.get("dense"):
            b, n = r["by_reason"], r["pairs"]
            rr.append(("%s · %s" % (r["update"], label(r["arm"])),
                       [(rk[0], b.get("block", 0) / n), (rk[1], b.get("moved", 0) / n), (rk[2], b.get("tie", 0) / n),
                        (rk[3], b.get("many_minimizers", 0) / n), (rk[4], sum(b.get(k, 0) for k in vanish_keys) / n)]))
    done(stacked_h(os.path.join(out, "e1_remapped.svg"), "Why pairs are re-mapped",
                   "Share of read pairs gl1-seq re-maps, by the first reason that applies", rr, rk, "share of read pairs", pct=True,
                   top=1.0),
         "e1_remapped.svg", "E1: share of read pairs gl1-seq re-maps, by reason.")
    # F4: reads the inexact arms place differently from full recomputation (log scale)
    def order(rs):
        return sorted(rs, key=lambda r: (updates.index(r["update"]) if r["update"] in updates else 99,
                                         ARMS.index(r["arm"]) if r["arm"] in ARMS else 99))
    comp = order([r for r in rows if r["kind"] == "competitor" and not r.get("error") and not r.get("skipped")])
    done(dot_rows(os.path.join(out, "e1_misplaced.svg"), "Reads placed differently from full recomputation",
                  "Reads with a mate placed elsewhere or mapped in one file only (gl1-seq: none; every record equal)",
                  [("%s · %s" % (r["update"], label(r["arm"])), r["arm"], r.get("reads_misplaced")) for r in comp],
                  "share of reads (log scale)", log=True, fmt=fmt_pct),
         "e1_misplaced.svg", "E1: share of reads the competitors place differently from full recomputation (log scale).")
    # F5: calls of the inexact arms not identical to full recomputation's (log scale)
    done(dot_rows(os.path.join(out, "e1_calls.svg"), "Calls that differ from full recomputation's",
                  "Full recomputation's VCF records not reproduced identically: missed, another genotype or other fields",
                  [("%s · %s" % (r["update"], label(r["arm"])), r["arm"], 1 - r["calls_identical_of_full"]) for r in comp
                   if r.get("calls_identical_of_full") is not None], "share of records (log scale)", log=True, fmt=fmt_pct),
         "e1_calls.svg", "E1: share of full recomputation's call records the competitors do not reproduce identically (log scale).")
    # F6: calls against the GIAB truth where the update keeps coordinates
    fr_ = order([r for r in rows if r.get("f1_vs_truth") is not None and not r.get("error")])
    if fr_:
        lo = min(r["f1_vs_truth"] for r in fr_)
        done(dot_rows(os.path.join(out, "e1_f1_truth.svg"), "Calls against the GIAB truth set",
                      "rtg vcfeval F1 in the confident regions outside changed bases; gl1-seq's calls are full recomputation's",
                      [("%s · %s" % (r["update"], label(r["arm"])), r["arm"], r["f1_vs_truth"]) for r in fr_], "F1",
                      lo=lo - max(0.0005, (1 - lo) * 0.1), hi=1.0, fmt=lambda v: "%.4f" % v),
             "e1_f1_truth.svg", "E1: F1 against GIAB v4.2.1 per arm (updates that keep coordinates).")
    # F7: replicate speedups with 95% bootstrap intervals
    fr = []
    for s in report.get("replicate_stats") or []:
        sp = s.get("speedup") or {}
        if s["arm"].startswith("gl1seq") and sp.get("speedup") and s["sample"] == smp:
            fr.append(("%s · %s (n=%d)" % (s["update"], label(s["arm"]), s["n"]), s["arm"], sp["speedup"], sp.get("low"), sp.get("high")))
    done(forest(os.path.join(out, "e2_speedup.svg"), "gl1-seq's speedup over full recomputation, across runs",
                "Median of full recomputation's runs over the median of gl1-seq's, with a 95% bootstrap interval", fr,
                "speedup (dashed: no gain)"),
         "e2_speedup.svg", "E2: speedups with 95% bootstrap intervals over replicate runs.")
    # F8, F9: thread and coverage scaling
    for key, fname, title, xl, xf, cap, z in (
            ("e4_rows", "e4_threads.svg", "Scaling with threads", "threads (every program)", lambda v: "%d" % v,
             "E4: wall time against threads (keyed subsample).", False),
            ("e5_rows", "e5_coverage.svg", "Scaling with coverage", "read pairs (share of the full set)", fmt_pct,
             "E5: wall time against coverage (keyed subsamples; the full set is E1).", True)):
        ser: Dict[str, List[Tuple[float, float]]] = {}
        for x in report.get(key) or []:
            try:
                xv = float(x["key"])
            except (TypeError, ValueError):
                continue
            if x.get("full_s"):
                ser.setdefault("full", []).append((xv, x["full_s"]))
            if x.get("gl1seq_s"):
                ser.setdefault(x.get("arm") or "gl1seq", []).append((xv, x["gl1seq_s"]))
        if key == "e5_rows" and ser:
            su = (report.get("config") or {}).get("scaling_update") or (report.get("config") or {}).get("headline_update", "grc-v2")
            for r in rows:
                if r["update"] == su and r.get("wall_s") and (r["arm"] == "full" or r["arm"] in ser):
                    ser.setdefault(r["arm"], []).append((1.0, r["wall_s"]))
        if ser:
            div, unit = time_unit(max(p[1] for v in ser.values() for p in v))
            ser = {k: sorted({(a, b / div) for a, b in v}) for k, v in ser.items()}
            done(lines(os.path.join(out, fname), title, "Wall time, full recomputation and gl1-seq", xl, unit, ser, xf, z), fname, cap)
    # F10: the planner's estimate against the measured share
    pts = [("%s%s" % (q["update"], "" if q["rule"] in ("None", None) else " (%s)" % q["rule"]), q["estimate"], q["low"], q["high"], q["measured"])
           for q in report.get("planner") or [] if q.get("estimate") is not None and q.get("measured") is not None]
    done(scatter_ci(os.path.join(out, "e9_planner.svg"), "The planner's estimate",
                    "Share of pairs re-mapped, estimated from the first pairs, against the share measured on all", pts),
         "e9_planner.svg", "E9: the planner's prefix estimate (95% interval) against the measured re-mapped share.")
    # F11: successive corrections; F12: the cohort
    for key, fname, title, cap, keyf in (
            ("e6_rows", "e6_successive.svg", "Successive corrections", "E6: each step of a chain of corrections, full recomputation and gl1-seq.",
             lambda k: k),
            ("e3_rows", "e3_cohort.svg", "Across samples", "E3: full recomputation and gl1-seq per sample.", lambda k: k.split()[0])):
        vals, tips = {}, {}
        rs = report.get(key) or []
        if not rs:
            continue
        div, unit = time_unit(max([x.get("full_s") or 0 for x in rs] + [x.get("gl1seq_s") or 0 for x in rs]))
        for x in rs:
            g = keyf(x["key"])
            if x.get("full_s"):
                vals[(g, "full")] = x["full_s"] / div
            if x.get("gl1seq_s"):
                a = x.get("arm") or "gl1seq"
                vals[(g, a)] = x["gl1seq_s"] / div
                if x.get("speedup"):
                    tips[(g, a)] = "%.1f×" % x["speedup"]
        arms = [a for a in ARMS if any(k[1] == a for k in vals)]
        done(grouped_bars(os.path.join(out, fname), title, "Wall time; above gl1-seq: speedup over full recomputation",
                          list(dict.fromkeys(k[0] for k in vals)), arms, vals, unit, tips, value_fmt=lambda v: "%.3g %s" % (v, unit)),
             fname, cap)
    # F13 (5.11): a CRAM-only archive, each path from CRAM to CRAM by step
    cv = report.get("cram") or {}
    ck = ["CRAM in (decoded; FASTQ rebuilt for full)", "the update (map, merge, calls)", "CRAM out"]
    crow = []
    for u in cv.get("updates") or []:
        for k, lab in (("full", "full recomputation"), ("gl1seq", "gl1-seq")):
            x = u.get(k) or {}
            if x.get("wall_s") and not x.get("error"):
                a, b = x.get("cram_in_s") or 0.0, x.get("cram_out_s") or 0.0
                crow.append(("%s · %s" % (u["update"], lab), [(ck[0], a), (ck[1], max(x["wall_s"] - a - b, 0.0)), (ck[2], b)]))
    if crow:
        div, unit = time_unit(max(sum(v for _, v in p) for _, p in crow))
        crow = [(lab, [(k, v / div) for k, v in p]) for lab, p in crow]
        done(stacked_h(os.path.join(out, "e10_cram.svg"), "Updating a CRAM-only archive",
                       "Wall time from CRAM to CRAM, by step", crow, ck, unit),
             "e10_cram.svg", "E10: full recomputation (FASTQ rebuilt from the CRAM) and gl1-seq (pairs read from the alignment), CRAM to CRAM.")
    # F14 (5.11): the headline update under each alignment rule; F15: accuracy by stratum. One colour:
    # each row is named by its label
    lad = [r for r in report.get("rule_ladder") or [] if r.get("wall_s") and not r.get("error")]
    name = {"gl1seq": "local (/7)", "gl1seq.block": "block (/3)", "gl1seq.vanish": "vanish (/4)", "gl1seq.local8": "local, chaining replayed (/8)",
            "gl1seq.noreach": "local (/7), no reach check"}
    if len(lad) > 1:
        div, unit = time_unit(max(r["wall_s"] for r in lad))
        done(dot_rows(os.path.join(out, "e1_rules_time.svg"), "The headline update under each alignment rule",
                      "Wall time of the gl1-seq arm; every arm equal to full recomputation unless marked",
                      [("%s%s" % (name.get(r["arm"], r["arm"]), "" if r.get("exact") else " (NOT EXACT)"), "gl1seq", r["wall_s"] / div) for r in lad],
                      unit, lo=0.0, fmt=lambda v: "%.3g" % v),
             "e1_rules_time.svg", "E1: the headline update's gl1-seq arm under each alignment rule, wall time.")
        sh = [r for r in lad if r.get("fraction_remapped") and r["arm"] != "gl1seq.noreach"]     # the same pairs as /7
        if sh:
            done(dot_rows(os.path.join(out, "e1_rules_share.svg"), "Pairs re-mapped under each alignment rule",
                          "Share of all read pairs the rule sends to the aligner again (log scale)",
                          [(name.get(r["arm"], r["arm"]), "gl1seq", r["fraction_remapped"]) for r in sh], "share of pairs", log=True, fmt=fmt_pct),
                 "e1_rules_share.svg", "E1: the share of pairs each alignment rule re-maps on the headline update.")
    acc = [r for r in report.get("accuracy_rows") or [] if r.get("fn") is not None and r.get("stratum") != "all"
           and not r.get("identical_to_full") and not r["arm"].startswith("gl1seq.")]
    cfg = report.get("config") or {}
    for smp in dict.fromkeys(r["sample"] for r in acc):
        mine = [r for r in acc if r["sample"] == smp and r["update"] == (cfg.get("headline_update") or r["update"])]
        if not mine:
            continue
        order = {"original": 0, "full": 1}
        mine.sort(key=lambda r: (r["truth"] != "truth", r["truth"], r["stratum"], order.get(r["arm"], 2), r["arm"]))
        lab = lambda r: "%s%s · %s" % ("" if r["truth"] == "truth" else r["truth"] + ", ", r["stratum"].replace("_", " "),  # noqa: E731
                                       {"original": "old reference", "full": "new reference: full and gl1-seq"}.get(r["arm"], label(r["arm"])))
        fname = "accuracy_strata_%s.svg" % "".join(c for c in smp if c.isalnum())
        done(dot_rows(os.path.join(out, fname), "%s: errors against the truth set where the update acts" % smp,
                      "False negatives plus false positives (rtg vcfeval) per stratum; fewer is better",
                      [(lab(r), "full", float((r.get("fn") or 0) + (r.get("fp") or 0))) for r in mine], "calls in error", lo=0.0,
                      fmt=lambda v: "%d" % round(v)),
             fname, "Accuracy by stratum for %s: false negatives plus false positives against the truth set, old reference, new reference and the other arms." % smp)
    return made


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        rep = json.load(f)
    for name, cap in build(rep, sys.argv[2]):
        print("wrote", os.path.join(sys.argv[2], name), "-", cap)
