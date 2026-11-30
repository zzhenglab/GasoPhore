"""Reproduce the README figure from the released observations and acquisition records."""
import argparse
from collections import defaultdict
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from gasophore.dataset import data_directory, read_table


def plot(output, data=None):
    directory = data_directory(data)
    families = {r["material_id"]: r["family"] for r in read_table(directory, "frameworks.csv.gz")}
    hosts = defaultdict(dict)
    for row in read_table(directory, "adsorption.csv.gz"):
        if (row["pressure_Pa"] == "30000" and row["native_status"] == "returned"
                and row["chemically_admitted"] == "True" and row["precision_pass"] == "True"):
            hosts[row["material_id"]][row["gas"]] = float(row["absolute_loading_mmol_g"])
    qualified = {h: v for h, v in hosts.items() if set(v) == {"NO", "CO", "H2S"}}
    series = defaultdict(list)
    for row in read_table(directory, "multiobjective-recovery.csv"):
        series[row["policy"], int(row["acquisition_round"])].append(float(row["frontier_recovery"]))

    style = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 8,
             "axes.edgecolor": "#4D535B", "axes.linewidth": .7, "text.color": "#283038",
             "axes.labelcolor": "#283038", "xtick.color": "#4D535B", "ytick.color": "#4D535B",
             "svg.fonttype": "none", "svg.hashsalt": "gasophore-overview", "axes.unicode_minus": False, "mathtext.default": "regular"}
    with plt.rc_context(style):
        fig, (uptake, discovery) = plt.subplots(1, 2, figsize=(6.5, 2.72))
        fig.subplots_adjust(left=.105, bottom=.24, right=.98, top=.86, wspace=.48)
        for family, color, marker in [("MOF", "#56669E", "o"), ("COF", "#50B9AE", "^")]:
            values = [v for h, v in qualified.items() if families[h] == family]
            uptake.scatter([v["NO"] for v in values], [v["H2S"] for v in values],
                           color=color, alpha=.45, s=9, linewidth=0, marker=marker, label=family)
        uptake.set(xscale="log", yscale="log", xlabel="NO inventory (mmol g$^{-1}$)", ylabel="H$_2$S inventory (mmol g$^{-1}$)")
        uptake.legend(frameon=False, loc="lower right", markerscale=1.5, handletextpad=.2)
        methods = [("harness", "GasoPhore", "#56669E", "o"), ("numerical", "Expected improvement", "#728AB9", "^"),
                   ("proxy", "Geometry", "#AD7186", "s"), ("random", "Random", "#595F63", "x")]
        rounds = sorted({r for _, r in series})
        for method, label, color, marker in methods:
            recovery = [mean(series[method, r]) for r in rounds]
            discovery.plot(rounds, recovery, color=color, marker=marker, markersize=3.4,
                           linewidth=1.25, markerfacecolor="white", label=label)
        discovery.set(xlabel="Acquisition round", ylabel="Frontier members recovered", xticks=rounds,
                      ylim=(-.03, 1.03), yticks=[0, .25, .5, .75, 1])
        discovery.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        discovery.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(.02, .99),
                         handlelength=1.35, borderaxespad=0, labelspacing=.15)
        for ax, letter in [(uptake, "a"), (discovery, "b")]:
            ax.text(-.19, 1.09, letter, transform=ax.transAxes, fontsize=12, fontweight="bold")
            ax.spines[["right", "top"]].set_visible(False)
            ax.tick_params(direction="out", width=.7, length=3)
        metadata = {"Date": None} if output.suffix.lower() == ".svg" else {}
        fig.savefig(output, dpi=600, facecolor="white", metadata=metadata)
        plt.close(fig)
        if output.suffix.lower() == ".svg":
            lines = output.read_text(encoding="utf8").splitlines()
            output.write_bytes(("\n".join(line.rstrip() for line in lines) + "\n").encode("utf8"))
    return len(qualified), len(series)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("overview.svg"))
    parser.add_argument("--data", type=Path)
    args = parser.parse_args()
    host_count, series_count = plot(args.output, args.data)
    print(f"{host_count} qualified frameworks and {series_count} policy/round combinations")
