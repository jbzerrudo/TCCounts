"""
Figure: the change in the count of storms that any agency rates tropical storm
or stronger over windows ending in 2023, as a share of the window mean, against
the first year of the window, with the changes that the trend test detects with
80% power and the median projected decrease in global tropical cyclone
frequency for 2 degrees C of warming (14%, Knutson et al. 2020).

The fitted change is the least-squares slope times (n - 1) over the window mean,
as in calibrate.py; slopes and verdicts are those of modes.py (unadjusted
series). The detectable change comes from data/power.csv (AR(1) noise, six
window lengths) and is joined linearly between them.

Usage
    python src/fig_power.py data/storm_flags.csv data/power.csv data/modes_trends.csv figures/
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from classes import annual, any4, load_flags

MM = 1 / 25.4
DOM = {"WNP basin": ("#0072B2", "(a) Western North Pacific basin"), "PAR": ("#D55E00", "(b) PAR")}
AXIS, TEXT2 = "#898781", "#52514E"
PROJECTED = 14.0

plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.edgecolor": AXIS, "axes.linewidth": 0.6, "xtick.color": AXIS, "ytick.color": AXIS,
    "xtick.labelcolor": TEXT2, "ytick.labelcolor": TEXT2, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
})


def main():
    flags, power, trends, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    P = pd.read_csv(power)
    T = pd.read_csv(trends, dtype={"verdict": str})
    fig, axes = plt.subplots(1, 2, figsize=(174 * MM, 84 * MM), sharey=True)
    for ax, (dom, (col, title)) in zip(axes, DOM.items()):
        s = annual(load_flags(flags, dom), any4(load_flags(flags, dom), "TS")).astype(float)
        t = T[(T.domain == dom) & (T.series == "TS or stronger")].sort_values("start")
        assert len(t) == 50
        n = 2024 - t.start.values
        wm = np.array([s.loc[y:2023].mean() for y in t.start])
        obs = 100 * t.slope.values * (n - 1) / wm
        p = P[(P.domain == dom) & (P.series == "TS or stronger")].sort_values("n")
        starts = 2024 - p.n.values
        det = np.interp(t.start.values, starts[::-1], p.change_pct_of_mean.values[::-1])
        ax.fill_between(t.start, -det, det, color="#E8E7E3", lw=0, zorder=1)
        ax.axhline(0, color="#B5B4AD", lw=0.6, zorder=2)
        ax.axhline(-PROJECTED, color="#3A3936", lw=0.9, ls=(0, (1, 1.5)), zorder=2)
        ax.plot(t.start, obs, color=col, lw=1.2, zorder=3)
        sig = (t.verdict.values == "-")
        ax.plot(t.start.values[sig], obs[sig], "o", color=col, ms=3.2, zorder=4)
        ax.set_title(title, loc="left", fontsize=8.5, color="#0B0B0B", pad=3)
        ax.set_xlim(1949, 2002)
        ax.set_xticks([1950, 1960, 1970, 1980, 1990, 2000])
        ax.set_xlabel("First year of the window ending in 2023", color=TEXT2)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        # the 73-year values quoted in the text
        print(f"{dom}: fitted change from 1951 {obs[0]:.1f}% of the mean; detectable {det[0]:.1f}%")
    axes[0].set_ylabel("Change over the window (% of its mean count)", color=TEXT2)
    axes[0].set_ylim(-60, 60)
    handles = [Line2D([], [], color="#52514E", lw=1.2, label="Fitted change"),
               Line2D([], [], color="#52514E", marker="o", ls="none", ms=3.2, label="Significant decline"),
               Patch(facecolor="#E8E7E3", label="Smaller than the change detected with 80% power"),
               Line2D([], [], color="#3A3936", lw=0.9, ls=(0, (1, 1.5)),
                      label="Projected global decrease for 2 °C of warming")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=7.5,
               bbox_to_anchor=(0.5, 0.0), handlelength=1.8, columnspacing=2.0, labelcolor=TEXT2)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.92, bottom=0.30, wspace=0.08)
    fig.canvas.draw()
    fb = fig.bbox
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_text() and t.get_visible():
            e = t.get_window_extent()
            assert e.x0 >= fb.x0 - 0.5 and e.x1 <= fb.x1 + 0.5 and e.y0 >= fb.y0 - 0.5 and e.y1 <= fb.y1 + 0.5, t.get_text()
    fig.savefig(os.path.join(out, "Fig4_detectability.pdf"),
                metadata={"Creator": None, "Producer": None, "CreationDate": None})
    print("written", os.path.join(out, "Fig4_detectability.pdf"))


if __name__ == "__main__":
    main()
