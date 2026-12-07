"""Две исходные брони, их суммарная высота и изменения."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

from Интервалы import jumps, pieces


def draw():
    bookings = [(1, 4, 1), (2, 5, 1)]
    events = jumps(bookings)
    profile = pieces(events, 0, 6)
    fig, (sources, heights, changes) = plt.subplots(
        3, 1, figsize=(7.8, 5.2), sharex=True, layout="constrained"
    )
    for axis, title in zip((sources, heights, changes),
                           ("Исходные брони", "Занятые номера", "Амплитуды изменений")):
        axis.set_title(title, loc="left", fontsize=12, weight="bold")
        axis.spines[["top", "right"]].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="x", linestyle=":", color="#b4bec5")

    for level, (start, end, _) in zip((1, 0), bookings):
        sources.plot([start, end], [level, level], lw=3, color="#314d69")
        sources.scatter([start, end], [level, level], s=65,
                        facecolors=["#314d69", "white"], edgecolors="#314d69", zorder=3)
    sources.set(yticks=[0, 1], yticklabels=["Б", "А"], ylim=(-0.5, 1.5))
    edges = [left for left, _, _ in profile] + [6]
    heights.stairs([h for _, _, h in profile], edges, baseline=None, lw=2.8, color="#176b70")
    heights.set(yticks=[0, 1, 2], ylim=(-0.2, 2.45))

    changes.axhline(0, color="#58636d", lw=1)
    for p, change in events.items():
        color = "#176b70" if change > 0 else "#9b4726"
        changes.annotate("", (p, change), (p, 0),
                         arrowprops=dict(arrowstyle="-|>", color=color, lw=2,
                                         shrinkA=0, shrinkB=0, mutation_scale=14))
    changes.set(yticks=[-1, 0, 1], yticklabels=["−1", "0", "+1"], ylim=(-1.3, 1.3),
                xlim=(0, 6), xlabel="Граница суток")
    changes.xaxis.set_major_locator(FixedLocator(range(7)))
    root = Path(__file__).resolve().parents[3]
    target = root / "content" / "ru" / "Интервалы и их границы" / "Рисунки"
    target.mkdir(parents=True, exist_ok=True)
    fig.savefig(target / "Две брони и их амплитуды.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw()
