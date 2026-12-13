"""Figure style of the n_ scripts (type sizes below; blue for the model of the paper, light blue for the second series, grey for
a reference without the thing in question; values at the marks). Figures go to figs/n_*.png/.pdf."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from data import WORK  # noqa: E402

FIGS = WORK / "figs"
BLUE, LIGHT, GREY, INK, MUTED = "#4C72B0", "#A8C0E0", "#BDBDBD", "#222222", "#666666"
ORANGE, DARK = "#DD8452", "#555555"
# Type of the figures: about the caption type of the manuscript (10 pt), not much larger and not more
# than 1 pt smaller. A figure is drawn at the width it is set at (WIDTH = the line width), so pt as drawn are pt in print.
WIDTH = 6.3         # in: line width of the manuscript (letter paper, margins 1.1 in)
FS = 9.0            # ticks, annotations, text inside a plot
FS_LABEL = 9.5      # axis labels
FS_TITLE = 10.0     # panel titles
LEGEND = 9.0        # legends and legend titles
plt.rcParams.update({"font.size": FS, "axes.labelsize": FS_LABEL, "xtick.labelsize": FS, "ytick.labelsize": FS,
                     "legend.fontsize": LEGEND, "legend.title_fontsize": LEGEND, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#888888",
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "axes.titlesize": FS_TITLE, "axes.titleweight": "bold", "axes.titlelocation": "left", "pdf.fonttype": 42})


def align_titles(fig):
    """The titles of the panels of one row on one height: the first lines of all titles of a row
    start at the top of the highest title of that row. Two panels are in one row if their axes overlap in height by
    more than half of the lower one. Call after the layout is final; the titles keep their place afterwards."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    edge = fig.bbox.y1 - 2.0 * fig.dpi / 72              # a title stays 2 pt below the upper edge of the figure
    items = []
    for ax in fig.axes:
        for t in (ax._left_title, ax.title, ax._right_title):
            if t.get_text().strip():
                # the baseline of the first line (display units): titles of one and of two lines line up by it
                box, info, _ = t._get_layout(rend)
                bb = t.get_window_extent(rend)
                items.append((ax, t, bb, bb.y0 - box.y0 + info[0][2][1]))      # info: (line, (w, h, d), (x, y))
    done = set()
    for i, (ax, _, _, _) in enumerate(items):
        if i in done:
            continue
        p = ax.get_position()
        row = [i]
        for j, (bx, _, _, _) in enumerate(items):
            q = bx.get_position()
            if j != i and j not in done and min(p.y1, q.y1) - max(p.y0, q.y0) > 0.5 * min(p.height, q.height):
                row.append(j)
        done.update(row)
        if len(row) < 2:
            continue
        base = max(items[k][3] for k in row)
        base -= max(0.0, max(items[k][2].y1 + base - items[k][3] for k in row) - edge)
        for k in row:
            a, t, bb, b0 = items[k]
            tr = t.get_transform()
            x, y = t.get_position()
            xd, yd = tr.transform((x, y))
            a._autotitlepos = False                       # matplotlib would put the title back at the next draw
            t.set_y(tr.inverted().transform((xd, yd + base - b0))[1])


def save(fig, name):
    assert name.startswith("n_"), "n_style.save: figure names of this evaluation start with n_"
    FIGS.mkdir(exist_ok=True)
    align_titles(fig)
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"{name}.{ext}", dpi=300)
    plt.close(fig)
    print(f"figs/{name}.png")
