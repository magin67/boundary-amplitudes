"""Иллюстрации для Markdown. Требуется Matplotlib."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon, Rectangle

OUT = Path(__file__).resolve().parents[3] / "content/ru/Амплитудный учёт/Рисунки"
OUT.mkdir(parents=True, exist_ok=True)
BLUE, GREEN, YELLOW, INK = "#4583be", "#7bb39e", "#efc369", "#263748"


def boundary():
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.8), layout="constrained")
    a, b = [(0, 0), (2, 0), (6, 4), (0, 4)], [(3, 1), (8, 1), (8, 3), (5, 3)]
    for ax in axes:
        ax.set_aspect("equal")
        ax.set(
            xlim=(-0.5, 8.5),
            ylim=(-0.4, 4.6),
            xlabel="x",
            ylabel="y",
            xticks=range(0, 9, 2),
            yticks=range(5),
        )
    for poly, color in [(a, GREEN), (b, BLUE)]:
        axes[0].add_patch(Polygon(poly, facecolor=color, edgecolor=INK, alpha=0.85))
        axes[1].add_patch(Polygon(poly, facecolor=GREEN, edgecolor="none", alpha=0.7))
    axes[0].text(1, 2, "A", fontsize=15)
    axes[0].text(6.6, 2, "B", fontsize=15)
    axes[0].set_title("Исходные площадки")
    axes[1].set_title("Скачок на прямой x = y + 2")
    for start, end, j in [(0, 1, -1), (1, 3, 0), (3, 4, -1)]:
        axes[1].plot(
            [2 + start, 2 + end],
            [start, end],
            color=INK,
            linewidth=2.7,
            linestyle="--" if j == 0 else "-",
        )
        mid = (start + end) / 2
        axes[1].text(
            mid + 2.35,
            mid - 0.08,
            str(j).replace("-", "−"),
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 1},
        )
    fig.savefig(OUT / "Частичная общая граница.png", dpi=165)
    plt.close(fig)


def time_slices():
    fig, axes = plt.subplots(1, 4, figsize=(10, 2.95), sharey=True)
    for ax, t, base in zip(axes, [4, 6, 9, 11], [GREEN, GREEN, YELLOW, YELLOW]):
        ax.add_patch(Rectangle((0, 0), 10, 6, facecolor=base))
        ax.add_patch(
            Rectangle(
                (2, 1),
                4,
                3,
                facecolor=BLUE if 5 <= t < 11 else "none",
                edgecolor=INK,
                linestyle="--",
            )
        )
        ax.set(
            aspect="equal",
            xlim=(0, 10),
            ylim=(0, 6),
            title=f"t = {t}",
            xlabel="x",
            xticks=[0, 2, 6, 10],
            yticks=[0, 1, 4, 6],
        )
    axes[0].set_ylabel("y")
    fig.legend(
        handles=[
            Patch(color=c, label=v)
            for c, v in [
                (GREEN, "Зелёный фон"),
                (YELLOW, "Жёлтый фон"),
                (BLUE, "Временный синий"),
            ]
        ],
        loc="lower center",
        ncol=3,
        frameon=False,
    )
    fig.subplots_adjust(left=0.055, right=0.99, top=0.88, bottom=0.28, wspace=0.16)
    fig.savefig(OUT / "Смена фона во время вытеснения.png", dpi=165)
    plt.close(fig)


def bookings():
    fig, (ax, bx) = plt.subplots(
        2,
        1,
        figsize=(7.1, 3.7),
        sharex=True,
        layout="constrained",
        gridspec_kw={"height_ratios": [2, 1]},
    )
    ax.step([0, 1, 2, 3, 4, 5], [0, 1, 2, 1, 0, 0], where="post", color=INK, lw=2.4)
    ax.fill_between(
        [0, 1, 2, 3, 4, 5], [0, 1, 2, 1, 0, 0], step="post", alpha=0.28, color=GREEN
    )
    ax.set(yticks=[0, 1, 2], ylim=(-0.15, 2.45), ylabel="Занятость")
    for x, g in [(1, 1), (2, 1), (3, -1), (4, -1)]:
        bx.annotate(
            "",
            xy=(x, g),
            xytext=(x, 0),
            arrowprops={
                "arrowstyle": "-|>",
                "lw": 2,
                "color": BLUE if g > 0 else "#b6563c",
            },
        )
    bx.axhline(0, color=INK, lw=0.8)
    bx.set(
        ylim=(-1.2, 1.2),
        yticks=[-1, 0, 1],
        xticks=range(6),
        xlabel="Граница суток",
        ylabel="Движение",
    )
    for panel in [ax, bx]:
        panel.spines[["top", "right"]].set_visible(False)
    fig.savefig(OUT / "Движения и занятость.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    boundary()
    time_slices()
    bookings()
