"""Построение графиков по CSV из poisson.cpp."""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


def plot_results(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError("В CSV нет результатов")

    sizes = sorted({int(row["N"]) for row in rows})
    rb = [row for row in rows if row["method"] == "RB-SOR"]
    threads = sorted({int(row["threads"]) for row in rb})
    colors = ["#2058a4", "#bc4c1b", "#078473", "#7646a3"]
    fig, (time_ax, speed_ax) = plt.subplots(1, 2, figsize=(12, 4.9), layout="constrained")
    for ax in (time_ax, speed_ax):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#afbccb")
        ax.tick_params(which="both", length=0, pad=7, colors="#24364a")
        ax.grid(axis="y", color="#dde4eb")
        ax.set_axisbelow(True)

    time_ax.set_title("Время решения, мс", loc="left", weight="bold", pad=16)
    series = [("SOR", 1, "Построчный ПВР"), ("RB-SOR", 1, "RB-SOR (p = 1)")]
    if len(threads) > 1:
        count = 8 if 8 in threads else threads[-1]
        series.append(("RB-SOR", count, f"RB-SOR (p = {count})"))
    for (method, count, label), color in zip(series, colors):
        times = {int(r["N"]): 1000 * float(r["seconds"]) for r in rows
                 if r["method"] == method and int(r["threads"]) == count}
        time_ax.plot(sizes, [times[n] for n in sizes], "o-", color=color,
                     linewidth=2, label=label)
    time_ax.set_yscale("log")
    time_ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    time_ax.set_xlabel("Число разбиений по оси, N", labelpad=9)
    time_ax.set_xscale("log", base=2)
    time_ax.set_xticks(sizes, [str(n) for n in sizes])
    time_ax.legend(frameon=False, loc="upper left")

    speed_ax.set_title("Ускорение RB-SOR относительно 1 потока", loc="left",
                       weight="bold", pad=16)
    speed_ax.axhline(1, linestyle="--", color="#788697", linewidth=1.2)
    for index, n in enumerate(sizes):
        points = sorted((int(r["threads"]), float(r["speedup"]))
                        for r in rb if int(r["N"]) == n)
        x, y = zip(*points)
        speed_ax.plot(x, y, "o-", color=colors[index % len(colors)],
                      linewidth=2, label=f"N = {n}")
    speed_ax.set_xscale("log", base=2)
    speed_ax.set_xticks(threads, [str(t) for t in threads])
    speed_ax.set_ylim(bottom=0)
    speed_ax.set_xlabel("Число потоков OpenMP", labelpad=9)
    speed_ax.legend(frameon=False, loc="upper left")
    fig.savefig(path.with_suffix(".png"), dpi=160, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


if __name__ == "__main__":
    plot_results(Path(sys.argv[1] if len(sys.argv) > 1 else "results.csv"))
