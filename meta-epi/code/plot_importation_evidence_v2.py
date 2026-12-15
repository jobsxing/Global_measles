from __future__ import annotations

import math
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.io.shapereader as shpreader
import geopandas as gpd
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors as mcolors
from matplotlib import patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib import rcParams


BASE_DIR = Path(__file__).resolve().parents[1]
INDEX_PATH = BASE_DIR / "data" / "measles_importation_combined_index_v2.csv"
OUT_DIR = BASE_DIR / "figures" / "matplotlib"


DATE_MIN = pd.Timestamp("2011-01-01")
DATE_MAX = pd.Timestamp("2026-12-31")

REGION_LEVELS = [
    "Europe eliminated",
    "Asia eliminated",
    "Americas eliminated",
    "Oceania eliminated",
    "Africa eliminated",
    "Endemic region",
    "Unclassified",
    "Unknown source",
    "Unknown sink",
]

REGION_COLS = {
    "Europe eliminated": "#4E9F97",
    "Asia eliminated": "#D97B7E",
    "Americas eliminated": "#3E6EA8",
    "Oceania eliminated": "#B46A50",
    "Africa eliminated": "#C85050",
    "Endemic region": "#AEB7BF",
    "Unclassified": "#D7C8A8",
    "Unknown source": "#8B8B8B",
    "Unknown sink": "#8B8B8B",
}

IMPORT_FILL_COLS = {
    "0": "#C9C5C3",
    "1-2": "#D8DCE4",
    "3-4": "#B8C7D5",
    "5-6": "#62B6BE",
    "7-8": "#2E8FA8",
    ">8": "#005A7A",
}

DATE_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "transmission_date",
    ["#C51B7D", "#E9A3C9", "#FDE0EF", "#E6F5D0", "#A1D76A", "#4D9221"],
)

ISO_REGION_OVERRIDES = {
    "USA": "Americas eliminated",
    "CAN": "Americas eliminated",
    "MEX": "Americas eliminated",
    "COL": "Americas eliminated",
    "BRA": "Americas eliminated",
    "CHL": "Americas eliminated",
    "VEN": "Americas eliminated",
    "GBR": "Europe eliminated",
    "PRT": "Europe eliminated",
    "ESP": "Europe eliminated",
    "FRA": "Europe eliminated",
    "NLD": "Europe eliminated",
    "BEL": "Europe eliminated",
    "ITA": "Europe eliminated",
    "IRL": "Europe eliminated",
    "POL": "Europe eliminated",
    "HRV": "Europe eliminated",
    "CZE": "Europe eliminated",
    "DEU": "Europe eliminated",
    "HUN": "Europe eliminated",
    "FIN": "Europe eliminated",
    "SWE": "Europe eliminated",
    "BGR": "Europe eliminated",
    "RUS": "Europe eliminated",
    "XKX": "Europe eliminated",
    "AZE": "Europe eliminated",
    "CHN": "Asia eliminated",
    "JPN": "Asia eliminated",
    "KOR": "Asia eliminated",
    "TWN": "Asia eliminated",
    "THA": "Asia eliminated",
    "ISR": "Asia eliminated",
    "SAU": "Asia eliminated",
    "ARE": "Asia eliminated",
    "TUR": "Asia eliminated",
    "IRN": "Asia eliminated",
    "AUS": "Oceania eliminated",
    "VNM": "Endemic region",
    "PHL": "Endemic region",
    "IDN": "Endemic region",
    "IND": "Endemic region",
    "MMR": "Endemic region",
    "LAO": "Endemic region",
    "PAK": "Endemic region",
    "AFG": "Endemic region",
    "SOM": "Endemic region",
    "GIN": "Endemic region",
    "TZA": "Endemic region",
    "UGA": "Endemic region",
    "ETH": "Endemic region",
    "COD": "Endemic region",
    "COG": "Endemic region",
    "ZAF": "Endemic region",
    "SEA": "Endemic region",
    "UNK": "Unknown source",
}

COUNTRY_LABELS = {
    "United States of America": "United States",
    "Democratic Republic of the Congo": "DR Congo",
    "Republic of Korea": "South Korea",
}

MANUAL_POINTS = {
    "USA": (-98.5, 39.8),
    "CAN": (-106.3, 56.1),
    "TWN": (121.0, 23.7),
    "XKX": (20.9, 42.6),
    "SEA": (101.0, 14.0),
    "UNK": (np.nan, np.nan),
}


def setup_style() -> None:
    rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "axes.labelsize": 12,
            "axes.titlesize": 13,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def clean_iso(value: object) -> str | None:
    if pd.isna(value):
        return None
    value = str(value).strip().upper()
    if value in {"", "NAN", "NONE"}:
        return None
    return value


def load_world() -> gpd.GeoDataFrame:
    path = shpreader.natural_earth(resolution="110m", category="cultural", name="admin_0_countries")
    world = gpd.read_file(path)
    world["iso3"] = world["ISO_A3"].replace({"-99": np.nan})
    world.loc[world["NAME_LONG"].eq("France"), "iso3"] = "FRA"
    world.loc[world["NAME_LONG"].eq("Norway"), "iso3"] = "NOR"
    world.loc[world["NAME_LONG"].eq("Kosovo"), "iso3"] = "XKX"
    return world


def country_points(world: gpd.GeoDataFrame) -> dict[str, tuple[float, float]]:
    pts: dict[str, tuple[float, float]] = {}
    projected = world.to_crs("+proj=robin +datum=WGS84")
    rep_points = projected.representative_point()
    rep_ll = gpd.GeoSeries(rep_points, crs=projected.crs).to_crs("EPSG:4326")
    for iso, pt in zip(world["iso3"], rep_ll):
        if isinstance(iso, str) and len(iso) == 3:
            pts[iso] = (float(pt.x), float(pt.y))
    pts.update(MANUAL_POINTS)
    return pts


def region_for_iso(iso: str | None) -> str:
    if iso is None:
        return "Unknown sink"
    return ISO_REGION_OVERRIDES.get(iso, "Unclassified")


def import_bin(value: float) -> str:
    if value <= 0:
        return "0"
    if value <= 2:
        return "1-2"
    if value <= 4:
        return "3-4"
    if value <= 6:
        return "5-6"
    if value <= 8:
        return "7-8"
    return ">8"


def bubble_area(values: pd.Series, min_area: float, max_area: float) -> pd.Series:
    vals = pd.to_numeric(values, errors="coerce").fillna(0).clip(lower=0)
    logs = np.log10(vals + 1)
    if logs.max() <= logs.min():
        return pd.Series(np.full(len(vals), (min_area + max_area) / 2), index=values.index)
    scaled = (logs - logs.min()) / (logs.max() - logs.min())
    return min_area + scaled * (max_area - min_area)


def curved_path(lon1: float, lat1: float, lon2: float, lat2: float, n: int = 64) -> tuple[np.ndarray, np.ndarray]:
    t = np.linspace(0, 1, n)
    lon = lon1 + (lon2 - lon1) * t
    lat = lat1 + (lat2 - lat1) * t
    lift = 16 + 0.16 * abs(lon2 - lon1)
    lat = lat + lift * np.sin(np.pi * t)
    return lon, lat


def add_open_arrowhead(
    ax: plt.Axes,
    lon: np.ndarray,
    lat: np.ndarray,
    color: tuple[float, float, float, float],
    linewidth: float,
    alpha: float,
    zorder: float,
) -> None:
    if len(lon) < 6:
        return
    coord_transform = ccrs.PlateCarree()._as_mpl_transform(ax)
    ax.annotate(
        "",
        xy=(lon[-1], lat[-1]),
        xytext=(lon[-5], lat[-5]),
        xycoords=coord_transform,
        textcoords=coord_transform,
        arrowprops={
            "arrowstyle": "-|>",
            "fc": "white",
            "ec": color,
            "lw": max(linewidth * 0.8, 0.45),
            "mutation_scale": 8.5 if linewidth < 1 else 10.5,
            "alpha": alpha,
            "shrinkA": 0,
            "shrinkB": 0,
        },
        zorder=zorder + 0.3,
    )


def prepare_data() -> pd.DataFrame:
    df = pd.read_csv(INDEX_PATH)
    df["event_date"] = pd.to_datetime(df["event_date_norm"], errors="coerce")
    df["source_iso"] = df["source_iso3_norm"].map(clean_iso)
    df["sink_iso"] = df["sink_iso3_norm"].map(clean_iso)
    df["source_region_plot"] = df["source_region"].fillna("Unclassified")
    df.loc[df["source_iso"].isna(), "source_region_plot"] = "Unknown source"
    df["sink_region_plot"] = df["sink_iso"].map(region_for_iso)
    df["sink_region_plot"] = df["sink_region_plot"].fillna("Unknown sink")
    df["plot_size_value"] = pd.to_numeric(df["outbreak_size_norm"], errors="coerce")
    fallback = pd.to_numeric(df["imported_case_weight"], errors="coerce")
    df["plot_size_value"] = df["plot_size_value"].fillna(fallback).fillna(1)
    df.loc[df["plot_size_value"] <= 0, "plot_size_value"] = 1
    df["sink_label"] = df["sink_country_norm"].replace(COUNTRY_LABELS)
    df["source_label"] = df["source_country_norm"].replace(COUNTRY_LABELS)
    return df


def plot_map(ax: plt.Axes, df: pd.DataFrame, world: gpd.GeoDataFrame, pts: dict[str, tuple[float, float]]) -> None:
    ax.set_extent([-180, 180, -58, 85], crs=ccrs.PlateCarree())
    ax.set_facecolor("white")
    if hasattr(ax, "outline_patch"):
        ax.outline_patch.set_visible(False)
    if "geo" in ax.spines:
        ax.spines["geo"].set_visible(False)

    plot_df = df[(df["event_date"].between(DATE_MIN, DATE_MAX)) & df["sink_iso"].notna()].copy()
    sink_freq = plot_df.groupby("sink_iso").size().rename("sink_frequency")
    world = world.merge(sink_freq, left_on="iso3", right_index=True, how="left")
    world["sink_frequency"] = world["sink_frequency"].fillna(0)
    world["import_bin"] = world["sink_frequency"].map(import_bin)

    for bin_label, color in IMPORT_FILL_COLS.items():
        subset = world[world["import_bin"].eq(bin_label)]
        if subset.empty:
            continue
        ax.add_geometries(
            subset.geometry,
            ccrs.PlateCarree(),
            facecolor=color,
            edgecolor="white",
            linewidth=0.28,
            zorder=1,
        )

    ax.coastlines(resolution="110m", color="#FFFFFF", linewidth=0.2, zorder=2)

    arc_df = plot_df[
        plot_df["source_iso"].notna()
        & plot_df["sink_iso"].notna()
        & ~plot_df["source_iso"].eq("UNK")
        & plot_df["event_date"].notna()
    ].copy()
    norm = mcolors.Normalize(mdates.date2num(DATE_MIN.to_pydatetime()), mdates.date2num(DATE_MAX.to_pydatetime()))
    for _, row in arc_df.iterrows():
        src = pts.get(row["source_iso"])
        sink = pts.get(row["sink_iso"])
        if not src or not sink or any(np.isnan(src)) or any(np.isnan(sink)):
            continue
        lon, lat = curved_path(src[0], src[1], sink[0], sink[1])
        color = DATE_CMAP(norm(mdates.date2num(row["event_date"].to_pydatetime())))
        is_epi = row["source_database"] == "epi_analysis"
        ax.plot(
            lon,
            lat,
            transform=ccrs.PlateCarree(),
            color=color,
            linewidth=1.05 if is_epi else 0.65,
            alpha=0.72 if is_epi else 0.42,
            zorder=3 if is_epi else 2.5,
        )
        add_open_arrowhead(
            ax,
            lon,
            lat,
            color=color,
            linewidth=1.05 if is_epi else 0.65,
            alpha=0.72 if is_epi else 0.42,
            zorder=3 if is_epi else 2.5,
        )

    sink_sizes = (
        plot_df.groupby(["sink_iso", "sink_label"], dropna=True)["plot_size_value"]
        .sum()
        .reset_index()
    )
    sink_sizes["area"] = bubble_area(sink_sizes["plot_size_value"], 22, 520)
    for _, row in sink_sizes.iterrows():
        pt = pts.get(row["sink_iso"])
        if not pt or any(np.isnan(pt)):
            continue
        ax.scatter(
            [pt[0]],
            [pt[1]],
            s=row["area"],
            transform=ccrs.PlateCarree(),
            facecolor=(1, 1, 1, 0.12),
            edgecolor="#444444",
            linewidth=0.8,
            zorder=5,
        )

    ax.set_title("A. Documented measles cross-border transmission evidence", loc="left", fontweight="bold", pad=6)

    bin_handles = [Patch(facecolor=color, edgecolor="none", label=label) for label, color in IMPORT_FILL_COLS.items()]
    leg1 = ax.legend(
        handles=bin_handles,
        title="Import frequency",
        loc="lower left",
        bbox_to_anchor=(0.01, 0.02),
        frameon=False,
        ncol=3,
        handlelength=1.1,
        columnspacing=0.8,
    )
    ax.add_artist(leg1)

    sm = plt.cm.ScalarMappable(cmap=DATE_CMAP, norm=norm)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.035, pad=0.03, shrink=0.48)
    cbar.set_label("Transmission date", fontsize=9)
    cbar.ax.xaxis.set_major_locator(mdates.YearLocator(2))
    cbar.ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    cbar.outline.set_visible(False)

    size_values = [10, 100, 1000]
    size_areas = bubble_area(pd.Series(size_values), 22, 520)
    size_handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=math.sqrt(area), markerfacecolor="white",
               markeredgecolor="#444444", markeredgewidth=0.8, label=f"{value:,}")
        for value, area in zip(size_values, size_areas)
    ]
    ax.legend(
        handles=size_handles,
        title="Total outbreak/import size",
        loc="lower left",
        bbox_to_anchor=(0.01, 0.19),
        frameon=False,
        handletextpad=1,
    )


def plot_time_panel(ax: plt.Axes, df: pd.DataFrame) -> None:
    panel = df[
        df["event_date"].between(DATE_MIN, DATE_MAX)
        & df["sink_label"].notna()
        & df["plot_size_value"].notna()
        & (df["plot_size_value"] > 0)
    ].copy()
    order = (
        panel.groupby("sink_label")["event_date"]
        .min()
        .sort_values()
        .index.tolist()
    )
    y_map = {label: i for i, label in enumerate(order)}
    panel["y"] = panel["sink_label"].map(y_map)
    rng = np.random.default_rng(20260715)
    panel["y_jitter"] = panel["y"] + rng.normal(0, 0.075, len(panel))
    panel["area"] = bubble_area(panel["plot_size_value"], 18, 420)
    panel["fill_color"] = panel["source_region_plot"].map(REGION_COLS).fillna("#D7C8A8")

    ax.axvspan(pd.Timestamp("2018-02-01"), pd.Timestamp("2020-03-31"), color="#F7E9D7", alpha=0.62, zorder=0)
    ax.axvspan(pd.Timestamp("2020-04-01"), pd.Timestamp("2023-04-30"), color="#E7F0F6", alpha=0.62, zorder=0)
    for date in ["2018-02-01", "2020-03-31", "2020-04-01", "2023-04-30"]:
        ax.axvline(pd.Timestamp(date), color="#B8B8B8", linestyle="--", linewidth=0.45, zorder=1)

    external = panel[panel["source_database"].isin(["CDC_MMWR", "JHU_source_documents"])]
    if not external.empty:
        ax.scatter(
            external["event_date"],
            external["y_jitter"],
            s=external["area"],
            c=external["fill_color"],
            edgecolors="#000000",
            linewidths=0.30,
            alpha=0.80,
            zorder=4,
        )
    epi = panel[panel["source_database"].eq("epi_analysis")]
    if not epi.empty:
        ax.scatter(
            epi["event_date"],
            epi["y_jitter"],
            s=epi["area"],
            c=epi["fill_color"],
            edgecolors="#D73027",
            linewidths=0.80,
            alpha=0.92,
            zorder=5,
        )

    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order)
    ax.set_xlim(DATE_MIN, DATE_MAX)
    ax.xaxis.set_major_locator(mdates.YearLocator(1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.tick_params(axis="x", rotation=45)
    ax.set_xlabel("Transmission/report date")
    ax.set_ylabel("Outbreak country")
    ax.set_title("B. Timing of documented import-associated outbreaks", loc="left", fontweight="bold", pad=6)
    ax.grid(axis="x", color="#E3E3E3", linewidth=0.7)
    ax.grid(axis="y", visible=False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#555555")
    ax.spines["bottom"].set_color("#555555")

    region_handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=7, markerfacecolor=REGION_COLS[level],
               markeredgecolor="#555555", markeredgewidth=0.4, label=level)
        for level in REGION_LEVELS
        if level in set(panel["source_region_plot"])
    ]
    source_handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=7, markerfacecolor="white",
               markeredgecolor="#D73027", markeredgewidth=0.8, label="epi_analysis"),
        Line2D([0], [0], marker="o", linestyle="", markersize=7, markerfacecolor="white",
               markeredgecolor="#000000", markeredgewidth=0.3, label="JHU/CDC external evidence"),
    ]
    leg1 = ax.legend(handles=region_handles, title="Source region", loc="center left", bbox_to_anchor=(1.01, 0.55), frameon=False)
    ax.add_artist(leg1)
    ax.legend(handles=source_handles, title="Database outline", loc="center left", bbox_to_anchor=(1.01, 0.13), frameon=False)


def plot_matrix_panel(ax: plt.Axes, df: pd.DataFrame) -> None:
    panel = df[
        df["event_date"].between(DATE_MIN, DATE_MAX)
        & df["source_region_plot"].notna()
        & df["sink_region_plot"].notna()
    ].copy()
    counts = (
        panel.groupby(["source_region_plot", "sink_region_plot"])
        .size()
        .rename("n")
        .reset_index()
    )
    x_levels = [level for level in REGION_LEVELS if level in set(counts["sink_region_plot"])]
    y_levels = [level for level in REGION_LEVELS if level in set(counts["source_region_plot"])]
    y_levels = list(reversed(y_levels))
    x_map = {level: i for i, level in enumerate(x_levels)}
    y_map = {level: i for i, level in enumerate(y_levels)}
    counts["x"] = counts["sink_region_plot"].map(x_map)
    counts["y"] = counts["source_region_plot"].map(y_map)
    counts["area"] = bubble_area(counts["n"], 80, 1100)

    for x in range(len(x_levels)):
        for y in range(len(y_levels)):
            ax.add_patch(plt.Rectangle((x - 0.5, y - 0.5), 1, 1, facecolor="white", edgecolor="#D8D8D8", linewidth=0.55))

    norm = mcolors.Normalize(counts["n"].min(), counts["n"].max())
    for _, row in counts.iterrows():
        color = plt.cm.YlGnBu(norm(row["n"]))
        ax.scatter(row["x"], row["y"], s=row["area"], facecolor=color, edgecolor="#262626", linewidth=0.35, alpha=0.96, zorder=3)
        txt = ax.text(row["x"], row["y"], f"{int(row['n'])}", ha="center", va="center", fontsize=8.5, color="#101010", zorder=4)
        txt.set_path_effects([pe.withStroke(linewidth=2, foreground="white", alpha=0.6)])

    ax.set_xlim(-0.5, len(x_levels) - 0.5)
    ax.set_ylim(-0.5, len(y_levels) - 0.5)
    ax.set_xticks(range(len(x_levels)))
    ax.set_xticklabels(x_levels, rotation=33, ha="right")
    ax.set_yticks(range(len(y_levels)))
    ax.set_yticklabels(y_levels)
    for label in ax.get_xticklabels():
        label.set_color(REGION_COLS.get(label.get_text(), "#555555"))
    for label in ax.get_yticklabels():
        label.set_color(REGION_COLS.get(label.get_text(), "#555555"))
    ax.set_xlabel("Sink region", fontweight="bold")
    ax.set_ylabel("Source region", fontweight="bold")
    ax.set_title("C. Source-to-sink regional transmission matrix", loc="left", fontweight="bold", pad=6)
    ax.set_aspect("equal")
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#555555")
        spine.set_linewidth(0.7)


def main() -> None:
    setup_style()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = prepare_data()
    world = load_world()
    pts = country_points(world)

    for col, point_col in [("source_iso", "source"), ("sink_iso", "sink")]:
        df[f"{point_col}_lon"] = df[col].map(lambda iso: pts.get(iso, (np.nan, np.nan))[0] if iso else np.nan)
        df[f"{point_col}_lat"] = df[col].map(lambda iso: pts.get(iso, (np.nan, np.nan))[1] if iso else np.nan)

    fig = plt.figure(figsize=(15.5, 12.2), facecolor="white")
    gs = fig.add_gridspec(
        2,
        2,
        height_ratios=[1.22, 1.0],
        width_ratios=[1.25, 1.0],
        hspace=0.18,
        wspace=0.50,
    )
    ax_map = fig.add_subplot(gs[0, :], projection=ccrs.PlateCarree())
    ax_time = fig.add_subplot(gs[1, 0])
    ax_matrix = fig.add_subplot(gs[1, 1])

    plot_map(ax_map, df, world, pts)
    plot_time_panel(ax_time, df)
    plot_matrix_panel(ax_matrix, df)

    fig.suptitle(
        "Documented global measles cross-border transmission evidence",
        x=0.06,
        y=0.99,
        ha="left",
        va="top",
        fontsize=16,
        fontweight="bold",
    )
    fig.text(
        0.06,
        0.966,
        "Combined epi_analysis, JHU source-document candidates, and CDC MMWR USA importation components; plotted at 2011-2026 date scale.",
        ha="left",
        va="top",
        fontsize=10,
        color="#4B4B4B",
    )

    pdf_path = OUT_DIR / "epi_evidence_combined_plus_jhu_cdc_v2_core.pdf"
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")

    dated = df[df["event_date"].between(DATE_MIN, DATE_MAX)].copy()


    print("Saved:")
    print(pdf_path)
    print("\nCombined index rows by database:")
    print(df["source_database"].value_counts().to_string())
    print("\nPlotted 2011-2026 rows by database:")
    print(dated["source_database"].value_counts().to_string())


if __name__ == "__main__":
    main()
