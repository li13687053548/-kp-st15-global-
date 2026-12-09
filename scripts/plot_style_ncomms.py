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
        "font.size": 9.8,
        "text.color": INK,
        "axes.titlesize": 10.4,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.labelsize": 9.8,
        "axes.labelcolor": CHARCOAL,
        "axes.edgecolor": CHARCOAL,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "xtick.color": CHARCOAL,
        "ytick.color": CHARCOAL,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "xtick.major.width": 0.75,
        "ytick.major.width": 0.75,
        "legend.fontsize": 8.4,
        "legend.title_fontsize": 8.6,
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


def style_colorbar(cbar, label, fontsize=8.8):
    cbar.set_label(label, fontsize=fontsize, color=CHARCOAL, labelpad=6)
    cbar.ax.tick_params(labelsize=8.2, colors=CHARCOAL, width=0.65, length=3.0)
    cbar.outline.set_edgecolor("#94A3B8")
    cbar.outline.set_linewidth(0.65)


def save_figure(fig, stem):
    """Save synchronized 300-DPI PNG and Type-42 vector PDF."""
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.14, facecolor="white")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.14, facecolor="white")
    print(f"Saved {stem}.{{png,pdf}}")
