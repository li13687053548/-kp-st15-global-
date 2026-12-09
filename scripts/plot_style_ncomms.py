"""
Unified editorial visual system for all seven main figures (Figs. 1-7).
Provides consistent typography (Arial, Type 42 PDF embedding), restrained
colorblind-aware palettes, standalone lowercase bold panel labels (a-d),
crisp axes/spines/grids, and unified export settings.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Unified palette tokens (Okabe-Ito / Nature editorial inspired)
INK = "#111827"
CHARCOAL = "#334155"
MUTED = "#64748B"
GRID_COL = "#E2E8F0"
CARD_BG = "#F8FAFC"
CARD_EC = "#CBD5E1"

KL_COLORS = {
    "ALL":   "#111827",
    "KL112": "#0072B2",  # deep ocean blue
    "KL24":  "#D55E00",  # rich vermilion
    "KL19":  "#B91C1C",  # editorial crimson
    "KL10":  "#009E73",  # emerald green-teal
    "KL48":  "#7C3AED",  # muted royal violet
    "KL28":  "#0E7490",  # deep cyan-teal
    "Other": "#CBD5E1",  # cool light slate
}

OL_COLORS = {
    "OL2α.1": "#3B82F6",
    "OL2α.2": "#DC2626",
    "Other": "#94A3B8",
    "Other O-locus": "#94A3B8",
}

REG_COLORS = {
    "Asia": "#DC2626",
    "Americas": "#0072B2",
    "Europe": "#009E73",
    "Oceania": "#E69F00",
    "Africa": "#7C3AED",
}

CP_COLORS = {
    "KPC": "#B91C1C",
    "NDM": "#0072B2",
    "OXA-48-like": "#E69F00",
    "Dual/Multi": "#7C3AED",
    "VIM": "#009E73",
    "IMP": "#CC79A7",
    "None": "#E2E8F0",
}

CMAP_BLUE = LinearSegmentedColormap.from_list(
    "ncomms_blue", ["#F8FAFC", "#DBEAFE", "#60A5FA", "#1D4ED8", "#1E3A5F"]
)
CMAP_CRIMSON = LinearSegmentedColormap.from_list(
    "ncomms_crimson", ["#F8FAFC", "#FEE2E2", "#F87171", "#DC2626", "#7F1D1D"]
)
CMAP_TEAL = LinearSegmentedColormap.from_list(
    "ncomms_teal", ["#F8FAFC", "#CCFBF1", "#2DD4BF", "#0F766E", "#134E4A"]
)
CMAP_WARM = LinearSegmentedColormap.from_list(
    "ncomms_warm", ["#FAF8F5", "#FEF08A", "#F59E0B", "#D97706", "#B91C1C", "#7F1D1D", "#1F2937"]
)


def apply_ncomms_style():
    """Apply unified Nature Portfolio-style Matplotlib defaults."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.size": 11.0,
        "text.color": INK,
        "axes.titlesize": 11.6,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.labelsize": 10.8,
        "axes.labelcolor": CHARCOAL,
        "axes.edgecolor": CHARCOAL,
        "axes.linewidth": 0.85,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 9.8,
        "ytick.labelsize": 9.8,
        "xtick.color": CHARCOAL,
        "ytick.color": CHARCOAL,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
        "legend.fontsize": 9.8,
        "legend.title_fontsize": 10.0,
        "legend.frameon": False,
        "grid.color": GRID_COL,
        "grid.linestyle": "--",
        "grid.linewidth": 0.65,
        "grid.alpha": 0.85,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
    })


def add_panel_label(ax, letter, x=-0.10, y=1.06, fontsize=14.0):
    """Place a clean, consistent bold lowercase panel badge in upper-left margin."""
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        color=INK,
        va="bottom",
        ha="left",
        clip_on=False,
    )


def style_heatmap_cells(ax, n_rows, n_cols, color="white", lw=0.9):
    """Add crisp white cell dividers around heatmap tiles for editorial polish."""
    ax.set_xticks([x - 0.5 for x in range(1, n_cols)], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, n_rows)], minor=True)
    ax.grid(which="minor", color=color, linestyle="-", linewidth=lw)
    ax.tick_params(which="minor", bottom=False, left=False)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_color("#CBD5E1")
        sp.set_linewidth(0.8)


def style_colorbar(cbar, label, fontsize=10.2):
    cbar.set_label(label, fontsize=fontsize, color=CHARCOAL, labelpad=6)
    cbar.ax.tick_params(labelsize=9.8, colors=CHARCOAL, width=0.65, length=3.0)
    cbar.outline.set_edgecolor("#94A3B8")
    cbar.outline.set_linewidth(0.65)


def align_2x2_panel_labels(
    fig,
    ax_a,
    ax_b,
    ax_c,
    ax_d,
    extra_c=None,
    y_top=None,
    y_bot=None,
    dx_pad=0.012,
    fontsize=15.5,
):
    """Place bold lowercase a, b, c, d badges on a mathematically exact 2x2 grid:
    - a and b share the exact same figure y coordinate (horizontal alignment)
    - c and d share the exact same figure y coordinate (horizontal alignment)
    - a and c share the exact same figure x coordinate (vertical alignment)
    - b and d share the exact same figure x coordinate (vertical alignment)
    Also clamps x_right safely clear of the left-column panels and titles.
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()

    def tight_x_bounds(axes_list):
        x0s, x1s = [], []
        for ax in axes_list:
            bb = ax.get_tightbbox(renderer)
            p0 = inv.transform((bb.x0, bb.y0))
            p1 = inv.transform((bb.x1, bb.y1))
            x0s.append(p0[0])
            x1s.append(p1[0])
        return min(x0s), max(x1s)

    def panel_top_y(axes_list):
        ys = []
        for ax in axes_list:
            if ax.title.get_text():
                tb = ax.title.get_window_extent(renderer=renderer)
                ys.append(inv.transform((tb.x0, tb.y0))[1])
            else:
                bb = ax.get_tightbbox(renderer)
                ty1 = inv.transform((bb.x0, bb.y1))[1]
                ys.append(max(ax.get_position().y1 + 0.010, ty1 + 0.004))
        return max(ys)

    c_list = [ax_c] + (list(extra_c) if extra_c else [])
    ax0, ax1 = tight_x_bounds([ax_a])
    bx0, _   = tight_x_bounds([ax_b])
    cx0, cx1 = tight_x_bounds(c_list)
    dx0, _   = tight_x_bounds([ax_d])

    # Left column badge x: strictly left of widest left-column element, flush vertically for a & c
    x_left = min(ax0, cx0) - dx_pad

    # Right column badge x: vertically aligned for b & d, strictly right of left-column right edges
    # and strictly left of right-column panels
    left_col_right = max(ax1, cx1)
    right_col_x0 = min(ax_b.get_position().x0, ax_d.get_position().x0)
    desired_right = min(bx0, dx0) - dx_pad
    if desired_right < left_col_right + 0.018:
        x_right = min(left_col_right + 0.022, right_col_x0 - 0.022)
        x_right = max(x_right, left_col_right + 0.014)
    else:
        x_right = desired_right

    if y_top is None:
        y_top = max(panel_top_y([ax_a]), panel_top_y([ax_b])) - 0.001
    if y_bot is None:
        y_bot = max(panel_top_y(c_list), panel_top_y([ax_d])) - 0.001

    for letter, x, y in (
        ("a", x_left, y_top),
        ("b", x_right, y_top),
        ("c", x_left, y_bot),
        ("d", x_right, y_bot),
    ):
        fig.text(x, y, letter, fontsize=fontsize, fontweight="bold", color=INK, ha="left", va="bottom")

    return (x_left, x_right, y_top, y_bot)


def save_figure(fig, stem):
    """Save synchronized 300-DPI PNG and Type-42 vector PDF."""
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.14, facecolor="white")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.14, facecolor="white")
    print(f"Saved {stem}.{{png,pdf}}")
