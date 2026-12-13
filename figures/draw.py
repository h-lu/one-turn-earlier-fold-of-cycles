"""Vector figures from formulas and rigorously enclosed peak maps.

Run make figures from the article directory. Plotting is outside the proof.
"""
from pathlib import Path

import matplotlib as mpl
mpl.use("pdf")
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon

HERE = Path(__file__).resolve().parent
LATE, EARLY = "#B44A16", "#12678C"
INK, GRAY, PALE = "#1D2930", "#53626C", "#E9EFF1"
STYLE = {
    "font.family": "STIXGeneral", "font.size": 10, "mathtext.fontset": "stix",
    "axes.edgecolor": GRAY, "axes.labelcolor": INK, "axes.linewidth": .65,
    "axes.spines.top": False, "axes.spines.right": False, "axes.labelsize": 10.5,
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "xtick.major.width": .65, "ytick.major.width": .65,
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.labelsize": 9,
    "ytick.labelsize": 9, "axes.unicode_minus": True,
    "lines.solid_capstyle": "round", "pdf.fonttype": 42,
    "hatch.linewidth": .45, "path.simplify": False,
}
WIDTH = 170 / 25.4


def save(fig, name, title):
    fig.savefig(HERE / (name+".pdf"), metadata={
        "CreationDate": None, "ModDate": None, "Title": title, "Creator": "Matplotlib",
    })
    plt.close(fig)


def limit():
    fig = plt.figure(figsize=(WIDTH, 2.82))
    ax = fig.add_axes((.098, .195, .368, .692))
    bx = fig.add_axes((.606, .195, .377, .692))
    ax.set_title(r"(a)  First entry at $\delta=0$", loc="left", fontsize=10.5, pad=8)
    ax.set_xlim(0, 7/6)
    ax.set_ylim(-1.62, .88)
    ax.set_xticks([0, .5, 1, 7/6], ["0", r"$1/2$", "1", r"$7/6$"])
    ax.set_yticks([-1.5, -1, -.5, 0, .5])
    ax.set_xlabel(r"Control $u$")
    ax.set_ylabel(r"Signed load $D/\varepsilon$", labelpad=2)
    ax.axhline(0, color=GRAY, lw=.7)
    ax.axvline(1, color=GRAY, ls=(0, (2, 3)), lw=.85)
    # d_+ = u - .5 is selected up to u=1, d_- = u - 1.5 from u=1.
    for intercept, color, late in [(-.5, LATE, True), (-1.5, EARLY, False)]:
        for x, y, active in [(0, 1, late), (1, 7/6, not late)]:
            ax.plot([x, y], [x+intercept, y+intercept],
                    color=color, lw=1.95 if active else 1.15,
                    ls="-" if active else (0, (3.2, 2.2)))
        ax.plot(1, 1+intercept, "o", ms=5, mec=color, mew=1.2,
                mfc="white" if late else color, zorder=6)
    ax.text(.06, -.71, r"Later  $d_+$", color=LATE)
    ax.text(.32, -1.44, r"Earlier  $d_-$", color=EARLY)
    ax.annotate("", xy=(.953, -.50), xytext=(.953, .423),
                arrowprops=dict(arrowstyle="-|>", lw=.85, color=INK, mutation_scale=9))
    ax.text(.90, -.26, "One turn", ha="right", fontsize=9)
    ax.text(.045, .073, "Fold", color=GRAY, fontsize=9)
    bx.set_title("(b)  Effect of moving the fold", loc="left", fontsize=10.5, pad=8)
    bx.set_xlim(0, 1.02)
    bx.set_ylim(-.65, .65)
    bx.set_xticks([0, .25, .5, .75, 1], ["0", "0.25", "0.5", "0.75", "1"])
    bx.set_yticks([-.6, -.3, 0, .3, .6])
    bx.set_xlabel(r"Drift scale $10^4\lambda$")
    bx.set_ylabel(r"Shift $10^4\delta$", labelpad=3)
    bx.add_patch(Polygon([(0, 0), (1, .5), (1, -.5)], fc="#CEE4EC", ec="none"))
    for sign, color, label in [(1, LATE, "Both escape"), (-1, EARLY, "Both captured")]:
        bx.add_patch(Polygon([(0, 0), (1, .5*sign), (1, .6*sign)],
                             fc="white", ec=color, lw=0, hatch="////" if sign > 0 else "\\\\\\\\"))
        bx.plot([0, 1], [0, .6*sign], lw=.72, color=color)
        bx.plot([0, 1], [0, .5*sign], lw=1, ls=(0, (3.5, 2)), color=INK)
        bx.annotate(label, xy=(.79, .435*sign), xytext=(.07, .494*sign),
                    color=color, ha="left", va="center", fontsize=9.4,
                    arrowprops=dict(arrowstyle="->", color=color, lw=.75, shrinkB=1))
    bx.plot([1, 1], [-.6, .6], lw=.6, color=GRAY)
    bx.text(.65, .067, "Escape to capture", ha="center", va="center", fontsize=9.5)
    bx.text(.65, -.090, r"$|\delta|<\lambda/2$", ha="center", va="center", fontsize=10)
    bx.plot(0, 0, "o", mfc="white", mec=GRAY, ms=3.8, mew=.8, clip_on=False, zorder=6)
    save(fig, "limit", "A change of return and the loss of a strict switch")


def peaks():
    """Rigorous outer bands for the nominal system.

    In (a), 10^6 q12 at E=9.9871 lies in (-.00012,-.00010).
    For E on either side bound the increment by integrating slopes in
    (1.4,1.7). In (b), use Theorem 3.1, B in (.0479,.048),
    V in (.048,.056) and J in (.03884,.03890). Plot 10^3 d.
    The vertical lines denote certified root brackets, drawn at their
    centers (both full widths .0001 in E, below the line thickness).
    """
    fig = plt.figure(figsize=(WIDTH, 3.02))
    ax = fig.add_axes((.096, .186, .373, .695))
    bx = fig.add_axes((.596, .186, .383, .695))
    ef, es = 9.66665, 9.98715
    for plot in (ax, bx):
        plot.set_xlim(9.5, 10.2)
        plot.set_xticks([9.5, 9.7, 9.9, 10.2])
        plot.set_xlabel(r"Scaled rate $E=10^6\varepsilon$")
        plot.axhline(0, color=GRAY, lw=.7)
        plot.axvline(es, color=GRAY, lw=.8, ls=(0, (4, 2)))
    ax.set_ylim(-.92, .48)
    ax.set_yticks([-.8, -.6, -.4, -.2, 0, .2, .4])
    ax.set_ylabel(r"$10^6\,(G-X_{12})$", labelpad=3)
    ax.set_title("(a)  Which peak qualifies first?", loc="left", fontsize=10.5, pad=7)
    for a, b, lower, upper, color, shade in [
            (9.5, 9.9871, 1.7, 1.4, LATE, "#ECC6AA"),
            (9.9871, 10.2, 1.4, 1.7, EARLY, "#B8DCE4")]:
        lo = [-.00012+lower*(e-9.9871) for e in (a,b)]
        hi = [-.00010+upper*(e-9.9871) for e in (a,b)]
        ax.fill_between([a,b], lo, hi, facecolor=shade, edgecolor=color, lw=.9)
    ax.text(9.526, .065, "Threshold", fontsize=9, color=GRAY)
    ax.text(9.525, -.33, "Peak 13", color=LATE)
    ax.text(10.086, .344, "Peak 12", color=EARLY, ha="center")
    ax.text(es-.023, .34, r"$E_{\mathrm{s}}$", ha="right")

    bx.set_title("(b)  Frozen outcome at each peak", loc="left", fontsize=10.5, pad=7)
    bx.set_ylim(-55, 38)
    bx.set_yticks([-50, -30, -10, 0, 10, 30])
    bx.set_ylabel(r"$10^3\,(b_n-b_F)/\varepsilon$", labelpad=3)
    bx.axvline(ef, color=GRAY, lw=.75, ls=(0, (1.1, 2.1)))
    for jlo,jhi,color,shade,late in [(38.84,38.90,LATE,"#EDCEB7",True),
                                     (0.,0.,EARLY,"#C5E2EB",False)]:
        for a, b, selected in [(9.5,es,late), (es,10.2,not late)]:
            lo = [-48+48*(e-9.5)+jlo for e in (a,b)]
            hi = [-47.9+56*(e-9.5)+jhi for e in (a,b)]
            bx.fill_between([a,b],lo,hi,facecolor=color if selected else shade,
                            edgecolor="none",lw=0,zorder=3)
            for edge in (lo,hi):
                bx.plot([a,b],edge,color=color,lw=.92 if selected else .64,
                        ls="-" if selected else (0, (3.5,2.3)),zorder=4)
    bx.plot(ef,0,"o",ms=3.6,mec=INK,mfc=INK,zorder=5)
    bx.text(ef+.015,29,r"$E_{\mathrm{f}}$")
    bx.text(es-.016,29,r"$E_{\mathrm{s}}$",ha="right")
    bx.text(9.727,13,"Peak 13",color=LATE,fontsize=9.3)
    bx.text(9.805,-41,"Peak 12",color=EARLY,fontsize=9.3)
    bx.text(10.18, 2.5, "Fold",ha="right",color=GRAY,fontsize=9)
    bx.annotate("",xy=(es,-21.0),xytext=(es,15.6),zorder=6,
                arrowprops=dict(arrowstyle="-|>",lw=.95,color=INK,mutation_scale=9))
    save(fig, "peaks", "First qualifying voltage peak and normalized loads in the Hindmarsh–Rose model")


def contrast():
    """Active load and frozen displacements over the bracket for E_s."""
    import sys
    sys.path.insert(0, str(HERE.parent / "reproduction"))
    from plot_bounds import load
    n, tab = load(HERE.parent / "reproduction" / "contrast.tsv")
    fig = plt.figure(figsize=(WIDTH, 3.1))
    ax = fig.add_axes((.098, .18, .369, .70))
    bx = fig.add_axes((.594, .18, .384, .70))
    ax.set_title("(a)  One more turn of slow motion", loc="left", fontsize=10.5, pad=7)
    ax.set_xlim(-.08, 4.08)
    ax.set_ylim(-1.5, 1.33)
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_yticks([-1.25, -.75, -.25, 0, .5, 1])
    ax.set_xlabel(r"Angular coordinate $\theta-48$")
    ax.set_ylabel(r"$10^6\,(b-b_F)$", labelpad=2.5)
    ax.axhline(0, color=GRAY, lw=.72, ls=(0, (3, 2)))
    ax.text(.15, .103, "Fold", color=GRAY, fontsize=9)
    ax.axhspan(.757015, 1.33, fc=PALE, ec="none", zorder=0)
    ax.text(.15, 1.001, r"$b>.00206485$", fontsize=9)
    # Closed boxes on whole angular cells, not point samples.
    x, low, high = [], [], []
    for j in range(4*n):
        lo, hi = tab["turn"][j]
        x += [j/n, (j+1)/n]
        low += [float(10**6*lo)]*2
        high += [float(10**6*hi)]*2
    ax.fill_between(x, low, high, fc=GRAY, ec=INK, lw=.61, joinstyle="round")
    for j, peak, color, marker in [(0, "12", EARLY, "o"), (4, "13", LATE, "s")]:
        lo, hi = tab["b"+peak][0]
        v = 1e6*(float((lo+hi)/2)-.002064092985)
        ax.plot(j, v, marker, mfc=color, mec="white", mew=.6, ms=6, zorder=5)
    ax.text(.39, -.35, "Peak 12", color=EARLY, fontsize=9.4)
    ax.text(3.91, -.32, "Peak 13", ha="right", color=LATE, fontsize=9.4)
    bx.set_title("(b)  Displacement after freezing", loc="left", fontsize=10.5, pad=7)
    bx.set_xlim(-1.6, 3)
    bx.set_ylim(-5, 15)
    bx.set_xticks([-1, 0, 1, 2, 3])
    bx.set_yticks([-4, 0, 4, 8, 12])
    bx.set_xlabel(r"Peak coordinate $10^3\,x$")
    bx.set_ylabel(r"$10^6\,F(x,b_n)$", labelpad=2.5)
    bx.axhline(0, color=GRAY, lw=.7)
    for peak, color, style in [("12", EARLY, "-"), ("13", LATE, (0, (4, 2)))]:
        values = [float(10**6*sum(tab["F"+peak][k])/2) for k in range(-8,16)]
        bx.plot([k/5 for k in range(-8,16)], values, color=color, lw=1.65, ls=style)
    bx.text(.69, 7.5, "Peak 13", color=LATE, ha="center")
    bx.text(.68, -1.51, "Peak 12", color=EARLY, ha="center")
    # Intervals on the x-axis are certified zero brackets, not point roots.
    for left, right in [(-.8, -.6), (1.8, 2.0)]:
        bx.plot([left, right], [0, 0], lw=2.1, color=INK, solid_capstyle="butt")
    save(fig, "contrast", "Active drift and frozen displacements at the switch")


if __name__ == "__main__":
    with mpl.rc_context(STYLE):
        limit()
        peaks()
        contrast()
