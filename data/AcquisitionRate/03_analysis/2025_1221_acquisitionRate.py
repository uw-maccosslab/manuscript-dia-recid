from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
DATA_PATH = SCRIPT_DIR / "scan_rate_analysis_results.csv"
OUTPUT_DIR = SCRIPT_DIR.parent / "04_figures"
RESOLUTION_LABELS = {
    7000: "7.5k rp",
    15000: "15k rp",
    30000: "30k rp",
}

INSTRUMENT_COLORS = {
    "Ascend": "#4C93C3",
    "Chromium": "#D9624A",
}
SERIES_COLORS = {
    ("Ascend", "HCD"): "#2E77AE",
    ("Ascend", "reCID"): "#8BBFDD",
    ("Chromium", "HCD"): "#D9624A",
    ("Chromium", "reCID"): "#F3A07A",
}
FRAGMODE_COLORS = {
    "HCD": "#2E77AE",
    "reCID": "#D9624A",
}
RESOLUTION_COLORS = {
    7000: "#4C93C3",
    15000: "#D9624A",
    30000: "#7FA35B",
}
FRAGMODE_LINESTYLES = {
    "HCD": "solid",
    "reCID": (0, (6, 4)),
}
MARKER_TIMES = [0, 10, 20, 30, 40, 50, 60, 70, 80]
METRIC_SPECS = {
    "theoreticalScanRateHz": {
        "title": "Acquisition rate",
        "ylabel": "Acquisition rate (Hz)",
        "ylim": (8.5, 29.5),
        "yticks": [10, 15, 20, 25],
        "panel_letter": "A",
    },
    "overhead_ms": {
        "title": "Overhead time",
        "ylabel": "Overhead time (ms)",
        "ylim": (0, 50),
        "yticks": [0, 10, 20, 30, 40, 50],
        "panel_letter": "B",
    },
    "ScanTimePerMS2_ms": {
        "title": "Cycle time",
        "ylabel": "Cycle time (ms)",
        "ylim": (35, 106),
        "yticks": [40, 60, 80, 100],
        "panel_letter": "C",
    },
}


def configure_matplotlib() -> None:
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.linewidth": 0.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def load_plot_data() -> pd.DataFrame:
    df = pd.read_csv(DATA_PATH)

    filtered = df[
        (
            (df["fragMode"] == "HCD")
            & (df["resolution"] == 15000)
        )
        | (
            (df["fragMode"] == "reCID")
            & (df["activation_ms"] == 2)
            & (df["resolution"] == 15000)
        )
    ].copy()

    filtered["series_label"] = (
        filtered["instrument"] + " " + filtered["fragMode"]
    )

    return filtered.sort_values(["instrument", "fragMode", "injection_ms"])


def load_resolution_story_data() -> pd.DataFrame:
    df = pd.read_csv(DATA_PATH)

    filtered = df[
        (df["instrument"] == "Ascend")
        & (
            (
                (df["fragMode"] == "HCD")
                & (df["resolution"].isin([7000, 15000, 30000]))
            )
            | (
                (df["fragMode"] == "reCID")
                & (df["activation_ms"] == 2)
                & (df["resolution"].isin([7000, 15000, 30000]))
            )
        )
    ].copy()

    filtered["resolution_label"] = filtered["resolution"].map(RESOLUTION_LABELS)
    return filtered.sort_values(["resolution", "fragMode", "injection_ms"])


def load_resolution_panel_data() -> pd.DataFrame:
    df = pd.read_csv(DATA_PATH)

    filtered = df[
        (
            (df["fragMode"] == "HCD")
            & (df["resolution"].isin([7000, 15000, 30000]))
        )
        | (
            (df["fragMode"] == "reCID")
            & (df["activation_ms"] == 2)
            & (df["resolution"].isin([7000, 15000, 30000]))
        )
    ].copy()

    filtered["resolution_label"] = filtered["resolution"].map(RESOLUTION_LABELS)
    return filtered.sort_values(["resolution", "instrument", "fragMode", "injection_ms"])


def marker_index(group: pd.DataFrame) -> list[int]:
    marked = group.index[group["injection_ms"].isin(MARKER_TIMES)].tolist()
    if group.index[-1] not in marked:
        marked.append(group.index[-1])
    return [group.index.get_loc(i) for i in marked]


def style_axis(
    ax: plt.Axes,
    ylabel: str,
    ylim: tuple[float, float],
    yticks: list[float],
    show_xlabel: bool = True,
    show_ylabel: bool = True,
) -> None:
    ax.set_facecolor("#FCFCFC")
    ax.set_xlim(-1, 81)
    ax.set_ylim(*ylim)
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.set_yticks(yticks)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.grid(True, which="major", color="#CFCFCF", linewidth=0.7, linestyle=(0, (4, 5)))
    ax.grid(True, which="minor", color="#E4E4E4", linewidth=0.5)
    ax.set_axisbelow(True)

    for spine in ax.spines.values():
        spine.set_color("#555555")
        spine.set_linewidth(0.8)

    ax.tick_params(length=3.5, width=0.8, colors="#333333")
    ax.set_xlabel("Injection time (ms)" if show_xlabel else "")
    ax.set_ylabel(ylabel if show_ylabel else "")


def add_strip_title(ax: plt.Axes, title: str) -> None:
    ax.text(
        0.5,
        1.02,
        title,
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=10,
        fontweight="bold",
        bbox={
            "boxstyle": "square,pad=0.3",
            "facecolor": "#EAEAEA",
            "edgecolor": "#666666",
            "linewidth": 0.8,
        },
    )


def add_panel_letter(ax: plt.Axes, letter: str) -> None:
    ax.text(
        -0.16,
        1.08,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=15,
        fontweight="bold",
        color="#111111",
    )


def add_series_line(
    ax: plt.Axes,
    group: pd.DataFrame,
    y_column: str,
    color: str,
    linestyle: str | tuple,
    marker_facecolor: str | None = None,
) -> None:
    marker_facecolor = color if marker_facecolor is None else marker_facecolor

    ax.plot(
        group["injection_ms"],
        group[y_column],
        color=color,
        linestyle=linestyle,
        linewidth=2.2,
        solid_capstyle="round",
    )
    ax.plot(
        group["injection_ms"],
        group[y_column],
        color=color,
        linestyle="None",
        marker="o",
        markersize=4.2,
        markeredgewidth=0,
        markerfacecolor=marker_facecolor,
        markevery=marker_index(group),
    )


def add_note(
    fig: plt.Figure,
    text: str = "15k rp only; reCID traces shown at 2 ms activation time",
) -> None:
    fig.text(
        0.5,
        0.965,
        text,
        ha="center",
        va="center",
        fontsize=8.5,
        color="#555555",
    )


def make_metric_overlay_figure(df: pd.DataFrame, metric_key: str) -> plt.Figure:
    spec = METRIC_SPECS[metric_key]
    fig, ax = plt.subplots(figsize=(5.4, 4.4), dpi=200)
    style_axis(
        ax,
        ylabel=spec["ylabel"],
        ylim=spec["ylim"],
        yticks=spec["yticks"],
    )

    for (instrument, frag_mode), group in df.groupby(["instrument", "fragMode"], sort=False):
        add_series_line(
            ax,
            group.reset_index(drop=True),
            y_column=metric_key,
            color=INSTRUMENT_COLORS[instrument],
            linestyle=FRAGMODE_LINESTYLES[frag_mode],
        )

    add_note(fig)
    fig.suptitle(f"{spec['title']} comparison", fontsize=13, fontweight="bold", y=0.93)

    instrument_handles = [
        Line2D([0], [0], color=INSTRUMENT_COLORS["Ascend"], lw=2.2, marker="o", markersize=5),
        Line2D([0], [0], color=INSTRUMENT_COLORS["Chromium"], lw=2.2, marker="o", markersize=5),
    ]
    mode_handles = [
        Line2D([0], [0], color="#444444", lw=2.2, linestyle="solid"),
        Line2D([0], [0], color="#444444", lw=2.2, linestyle=(0, (6, 4))),
    ]

    legend1 = fig.legend(
        instrument_handles,
        ["Ascend", "Chromium"],
        title="Instrument",
        loc="lower center",
        bbox_to_anchor=(0.34, -0.02),
        ncol=2,
        frameon=False,
        handlelength=2.0,
        columnspacing=1.1,
        fontsize=9,
        title_fontsize=9,
    )
    fig.legend(
        mode_handles,
        ["HCD", "reCID"],
        title="Fragmentation mode",
        loc="lower center",
        bbox_to_anchor=(0.77, -0.02),
        ncol=2,
        frameon=False,
        handlelength=2.3,
        columnspacing=1.1,
        fontsize=9,
        title_fontsize=9,
    )
    fig.add_artist(legend1)

    fig.subplots_adjust(left=0.14, right=0.98, top=0.84, bottom=0.24)
    return fig


def make_overlay_figure(df: pd.DataFrame) -> plt.Figure:
    return make_metric_overlay_figure(df, "theoreticalScanRateHz")


def make_fragmode_panel_figure(df: pd.DataFrame) -> plt.Figure:
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.8), sharey=True, dpi=200)

    for ax, frag_mode in zip(axes, ["HCD", "reCID"]):
        subset = df[df["fragMode"] == frag_mode]
        style_axis(
            ax,
            ylabel=METRIC_SPECS["theoreticalScanRateHz"]["ylabel"],
            ylim=METRIC_SPECS["theoreticalScanRateHz"]["ylim"],
            yticks=METRIC_SPECS["theoreticalScanRateHz"]["yticks"],
            show_ylabel=(frag_mode == "HCD"),
        )
        add_strip_title(ax, frag_mode)

        for instrument, group in subset.groupby("instrument", sort=False):
            add_series_line(
                ax,
                group.reset_index(drop=True),
                y_column="theoreticalScanRateHz",
                color=INSTRUMENT_COLORS[instrument],
                linestyle="solid",
            )

    add_note(fig)
    fig.suptitle("Alternative view: split by fragmentation mode", fontsize=12.5, fontweight="bold", y=0.93)

    fig.legend(
        [
            Line2D([0], [0], color=INSTRUMENT_COLORS["Ascend"], lw=2.2, marker="o", markersize=5),
            Line2D([0], [0], color=INSTRUMENT_COLORS["Chromium"], lw=2.2, marker="o", markersize=5),
        ],
        ["Ascend", "Chromium"],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.02),
        ncol=2,
        frameon=False,
        columnspacing=1.5,
        handlelength=2.0,
        fontsize=9,
    )

    fig.subplots_adjust(left=0.10, right=0.98, top=0.79, bottom=0.24, wspace=0.06)
    return fig


def make_instrument_panel_figure(df: pd.DataFrame) -> plt.Figure:
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.8), sharey=True, dpi=200)

    for ax, instrument in zip(axes, ["Ascend", "Chromium"]):
        subset = df[df["instrument"] == instrument]
        style_axis(
            ax,
            ylabel=METRIC_SPECS["theoreticalScanRateHz"]["ylabel"],
            ylim=METRIC_SPECS["theoreticalScanRateHz"]["ylim"],
            yticks=METRIC_SPECS["theoreticalScanRateHz"]["yticks"],
            show_ylabel=(instrument == "Ascend"),
        )
        add_strip_title(ax, instrument)

        for frag_mode, group in subset.groupby("fragMode", sort=False):
            add_series_line(
                ax,
                group.reset_index(drop=True),
                y_column="theoreticalScanRateHz",
                color=FRAGMODE_COLORS[frag_mode],
                linestyle=FRAGMODE_LINESTYLES[frag_mode],
            )

    add_note(fig)
    fig.suptitle("Alternative view: split by instrument", fontsize=12.5, fontweight="bold", y=0.93)

    fig.legend(
        [
            Line2D([0], [0], color=FRAGMODE_COLORS["HCD"], lw=2.2, linestyle="solid", marker="o", markersize=5),
            Line2D([0], [0], color=FRAGMODE_COLORS["reCID"], lw=2.2, linestyle=(0, (6, 4)), marker="o", markersize=5),
        ],
        ["HCD", "reCID"],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.02),
        ncol=2,
        frameon=False,
        columnspacing=1.5,
        handlelength=2.4,
        fontsize=9,
    )

    fig.subplots_adjust(left=0.10, right=0.98, top=0.79, bottom=0.24, wspace=0.06)
    return fig


def make_direct_label_figure(df: pd.DataFrame) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(6.1, 4.4), dpi=200)
    style_axis(
        ax,
        ylabel=METRIC_SPECS["theoreticalScanRateHz"]["ylabel"],
        ylim=METRIC_SPECS["theoreticalScanRateHz"]["ylim"],
        yticks=METRIC_SPECS["theoreticalScanRateHz"]["yticks"],
    )
    ax.set_xlim(-1, 93.5)

    label_positions = {
        ("Chromium", "HCD"): (82.3, 12.40),
        ("Chromium", "reCID"): (82.3, 11.55),
        ("Ascend", "HCD"): (84.0, 11.20),
        ("Ascend", "reCID"): (82.3, 9.00),
    }

    for key, group in df.groupby(["instrument", "fragMode"], sort=False):
        group = group.reset_index(drop=True)
        add_series_line(
            ax,
            group,
            y_column="theoreticalScanRateHz",
            color=SERIES_COLORS[key],
            linestyle=FRAGMODE_LINESTYLES[key[1]],
        )

        end_x = group["injection_ms"].iloc[-1]
        end_y = group["theoreticalScanRateHz"].iloc[-1]
        label_x, label_y = label_positions[key]

        ax.plot(
            [end_x, label_x - 0.35],
            [end_y, label_y],
            color=SERIES_COLORS[key],
            linewidth=1.2,
            alpha=0.85,
        )
        ax.text(
            label_x,
            label_y,
            f"{key[0]} {key[1]}",
            color=SERIES_COLORS[key],
            fontsize=8.8,
            va="center",
            ha="left",
        )

    add_note(fig)
    fig.suptitle("Alternative view: direct-labeled lines", fontsize=12.5, fontweight="bold", y=0.93)
    fig.subplots_adjust(left=0.12, right=0.90, top=0.84, bottom=0.18)
    return fig


def make_metrics_triptych(df: pd.DataFrame) -> plt.Figure:
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.9), dpi=200)

    for ax, metric_key in zip(axes, METRIC_SPECS):
        spec = METRIC_SPECS[metric_key]
        style_axis(
            ax,
            ylabel=spec["ylabel"],
            ylim=spec["ylim"],
            yticks=spec["yticks"],
        )
        add_panel_letter(ax, spec["panel_letter"])
        ax.set_title(spec["title"], fontsize=11, fontweight="bold", pad=8)

        for (instrument, frag_mode), group in df.groupby(["instrument", "fragMode"], sort=False):
            add_series_line(
                ax,
                group.reset_index(drop=True),
                y_column=metric_key,
                color=SERIES_COLORS[(instrument, frag_mode)],
                linestyle=FRAGMODE_LINESTYLES[frag_mode],
            )

    add_note(fig)

    legend_handles = [
        Line2D([0], [0], color=SERIES_COLORS[("Ascend", "HCD")], lw=2.2, linestyle="solid", marker="o", markersize=5),
        Line2D([0], [0], color=SERIES_COLORS[("Ascend", "reCID")], lw=2.2, linestyle=(0, (6, 4)), marker="o", markersize=5),
        Line2D([0], [0], color=SERIES_COLORS[("Chromium", "HCD")], lw=2.2, linestyle="solid", marker="o", markersize=5),
        Line2D([0], [0], color=SERIES_COLORS[("Chromium", "reCID")], lw=2.2, linestyle=(0, (6, 4)), marker="o", markersize=5),
    ]
    legend_labels = [
        "Ascend HCD",
        "Ascend reCID",
        "Chromium HCD",
        "Chromium reCID",
    ]
    fig.legend(
        legend_handles,
        legend_labels,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.03),
        ncol=4,
        frameon=False,
        handlelength=2.3,
        columnspacing=1.0,
        handletextpad=0.5,
        fontsize=8.8,
    )

    fig.subplots_adjust(left=0.08, right=0.99, top=0.80, bottom=0.23, wspace=0.28)
    return fig


def make_figure1_resolution_panels(df: pd.DataFrame) -> plt.Figure:
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.9), sharey=True, dpi=200)

    for ax, resolution in zip(axes, [7000, 15000, 30000]):
        subset = df[df["resolution"] == resolution]
        style_axis(
            ax,
            ylabel="Acquisition rate (Hz)",
            ylim=(8.5, 50.5),
            yticks=[10, 20, 30, 40, 50],
            show_ylabel=(resolution == 7000),
        )
        add_panel_letter(ax, {7000: "A", 15000: "B", 30000: "C"}[resolution])
        add_strip_title(ax, RESOLUTION_LABELS[resolution])

        for (instrument, frag_mode), group in subset.groupby(["instrument", "fragMode"], sort=False):
            add_series_line(
                ax,
                group.reset_index(drop=True),
                y_column="theoreticalScanRateHz",
                color=INSTRUMENT_COLORS[instrument],
                linestyle=FRAGMODE_LINESTYLES[frag_mode],
            )

    add_note(fig, "Ascend and Chromium; reCID traces shown at 2 ms activation time")
    fig.suptitle(
        "Figure 1 candidate: resolution dependence across instruments",
        fontsize=12.5,
        fontweight="bold",
        y=0.93,
    )
    instrument_legend = fig.legend(
        [
            Line2D([0], [0], color=INSTRUMENT_COLORS["Ascend"], lw=2.2, marker="o", markersize=5),
            Line2D([0], [0], color=INSTRUMENT_COLORS["Chromium"], lw=2.2, marker="o", markersize=5),
        ],
        ["Ascend", "Chromium"],
        title="Instrument",
        loc="lower center",
        bbox_to_anchor=(0.34, -0.02),
        ncol=2,
        frameon=False,
        columnspacing=1.1,
        handlelength=2.0,
        fontsize=9,
        title_fontsize=9,
    )
    fig.legend(
        [
            Line2D([0], [0], color="#444444", lw=2.2, linestyle="solid"),
            Line2D([0], [0], color="#444444", lw=2.2, linestyle=(0, (6, 4))),
        ],
        ["HCD", "reCID"],
        title="Fragmentation mode",
        loc="lower center",
        bbox_to_anchor=(0.77, -0.02),
        ncol=2,
        frameon=False,
        columnspacing=1.1,
        handlelength=2.3,
        fontsize=9,
        title_fontsize=9,
    )
    fig.add_artist(instrument_legend)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.80, bottom=0.23, wspace=0.16)
    return fig


def make_figure1_gap_summary(df: pd.DataFrame) -> plt.Figure:
    gap_df = (
        df.pivot_table(
            index=["resolution", "injection_ms"],
            columns="fragMode",
            values="theoreticalScanRateHz",
        )
        .reset_index()
        .sort_values(["resolution", "injection_ms"])
    )
    gap_df["gap_hcd_minus_recid"] = gap_df["HCD"] - gap_df["reCID"]

    fig, ax = plt.subplots(figsize=(5.7, 4.3), dpi=200)
    style_axis(
        ax,
        ylabel="HCD - reCID acquisition rate (Hz)",
        ylim=(0, 29.5),
        yticks=[0, 5, 10, 15, 20, 25],
    )

    for resolution, group in gap_df.groupby("resolution", sort=False):
        add_series_line(
            ax,
            group.reset_index(drop=True),
            y_column="gap_hcd_minus_recid",
            color=RESOLUTION_COLORS[resolution],
            linestyle="solid",
        )

    add_note(fig, "Ascend only; positive values indicate faster HCD acquisition")
    fig.suptitle(
        "Figure 1 companion: HCD advantage shrinks with resolving power",
        fontsize=12.5,
        fontweight="bold",
        y=0.93,
    )
    fig.legend(
        [
            Line2D([0], [0], color=RESOLUTION_COLORS[7000], lw=2.2, marker="o", markersize=5),
            Line2D([0], [0], color=RESOLUTION_COLORS[15000], lw=2.2, marker="o", markersize=5),
            Line2D([0], [0], color=RESOLUTION_COLORS[30000], lw=2.2, marker="o", markersize=5),
        ],
        [RESOLUTION_LABELS[7000], RESOLUTION_LABELS[15000], RESOLUTION_LABELS[30000]],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.02),
        ncol=3,
        frameon=False,
        columnspacing=1.4,
        handlelength=2.0,
        fontsize=9,
    )
    fig.subplots_adjust(left=0.15, right=0.98, top=0.84, bottom=0.22)
    return fig


def save_figure(fig: plt.Figure, stem: str) -> list[Path]:
    output_path = OUTPUT_DIR / f"{stem}.png"
    fig.savefig(
        output_path,
        bbox_inches="tight",
        facecolor="white",
        dpi=600,
    )

    for stale_suffix in (".pdf", ".svg"):
        stale_path = OUTPUT_DIR / f"{stem}{stale_suffix}"
        if stale_path.exists():
            stale_path.unlink()

    plt.close(fig)
    return [output_path]


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    configure_matplotlib()
    plot_data = load_plot_data()
    resolution_story_data = load_resolution_story_data()
    resolution_panel_data = load_resolution_panel_data()

    figure_builders = [
        ("acquisition_rate_python", make_overlay_figure, plot_data),
        ("acquisition_rate_style_overlay", make_overlay_figure, plot_data),
        ("overhead_time_style_overlay", lambda data: make_metric_overlay_figure(data, "overhead_ms"), plot_data),
        ("cycle_time_style_overlay", lambda data: make_metric_overlay_figure(data, "ScanTimePerMS2_ms"), plot_data),
        ("acquisition_rate_style_fragmode_panels", make_fragmode_panel_figure, plot_data),
        ("acquisition_rate_style_instrument_panels", make_instrument_panel_figure, plot_data),
        ("acquisition_rate_style_direct_labels", make_direct_label_figure, plot_data),
        ("acquisition_metrics_triptych", make_metrics_triptych, plot_data),
        ("figure1_resolution_panels", make_figure1_resolution_panels, resolution_panel_data),
        ("figure1_resolution_gap_summary", make_figure1_gap_summary, resolution_story_data),
    ]

    saved_paths: list[Path] = []
    for stem, builder, data in figure_builders:
        saved_paths.extend(save_figure(builder(data), stem))

    for output_path in saved_paths:
        print(output_path)


if __name__ == "__main__":
    main()
