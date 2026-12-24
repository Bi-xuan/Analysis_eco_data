"""Plot species-wise normal Q-Q plots from an already cleaned pond table."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import norm


ROOT = Path(__file__).resolve().parent
DEFAULT_INPUT = ROOT / "Dataset/piscines/TableAbundance_filtered_cooccurrence_selected_cleaned.txt"
DENSITY = "totDensity_nr_m3"


def normal_reference(n):
    """Match the sample standardization used for each species at every rank."""
    quantiles = norm.ppf((np.arange(n) + 0.5) / n)
    samples = np.random.default_rng(42).standard_normal((10_000, n))
    samples -= samples.mean(axis=1, keepdims=True)
    samples /= samples.std(axis=1, ddof=1, keepdims=True)
    samples.sort(axis=1)
    lower, upper = np.quantile(samples, [0.025, 0.975], axis=0)
    return quantiles, lower, upper


def plot_date(date, table, reference):
    q, lower, upper = reference
    rows = (len(table.columns) + 3) // 4
    fig, axes = plt.subplots(rows, 4, figsize=(13, 2.35 * rows + 1.4), squeeze=False)
    fig.subplots_adjust(top=0.89, bottom=0.08, left=0.065, right=0.98, hspace=0.48)
    fig.suptitle(f"Normal Q-Q plots   /   {date}", fontsize=17, weight="bold")
    fig.text(0.5, 0.935, f"{len(table)} ponds per species   |   Blue: pointwise 95% band"
             " from 10,000 normal samples   |   Orange: outside band", ha="center")
    fig.supxlabel("Theoretical normal quantile")
    fig.supylabel("Standardized asinh density")
    for ax, (taxon, values) in zip(axes.flat, table.items()):
        ax.set_title(taxon, fontsize=10)
        if values.nunique() == 1:
            ax.text(0.5, 0.5, "Constant density", ha="center", transform=ax.transAxes)
            continue
        z = np.sort((values - values.mean()) / values.std(ddof=1))
        ax.fill_between(q, lower, upper, color="#d8e9f7")
        ax.plot([-2, 2], [-2, 2], color="#37728a", linewidth=1)
        colors = np.where((z < lower) | (z > upper), "#c3451b", "#132f45")
        ax.scatter(q, z, c=colors, s=16, zorder=3)
        ax.set(xlim=(-2, 2), ylim=(-4, 4), yticks=[-4, -2, 0, 2, 4])
        ax.spines[["top", "right"]].set_visible(False)
    for ax in list(axes.flat)[len(table.columns):]:
        ax.remove()
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "Analysis/piscines")
    args = parser.parse_args()
    data = pd.read_csv(args.input, sep="\t")
    tables = {}
    for date, group in data.groupby("date"):
        table = group.pivot(index="lakeNr", columns="taxon", values=DENSITY)
        if len(table) != 16 or not np.isfinite(table.to_numpy()).all():
            raise ValueError(f"{date}: expected 16 finite densities per species")
        tables[date] = table

    args.output_dir.mkdir(parents=True, exist_ok=True)
    reference = normal_reference(16)
    with PdfPages(args.output_dir / "pond_qq.pdf") as pdf:
        for date, table in tables.items():
            fig = plot_date(date, table, reference)
            pdf.savefig(fig)
            fig.savefig(args.output_dir / f"qq_{date}.png", dpi=150)
            plt.close(fig)
            print(f"{date}: plotted {len(table.columns)} species")


if __name__ == "__main__":
    main()
