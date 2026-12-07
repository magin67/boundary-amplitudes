"""Рисунки серии «Алгебра амплитуд». Запуск: python Рисунки.py."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

OUT = Path(__file__).resolve().parents[3] / "content/ru/Алгебра амплитуд/Рисунки"
TEAL, RED, BLUE = "#00766d", "#ac472c", "#354e81"


def directions():
    fig = plt.figure(figsize=(10, 4.7), layout="constrained")
    ax = fig.add_subplot(121, aspect="equal")
    x = np.linspace(-.2, 1.65)
    ax.axhline(0, color="0.75", linewidth=1)
    ax.axvline(0, color="0.75", linewidth=1)
    ax.plot(x, x / 2, color="0.35", label="прямая направления")
    ax.plot(x, 1 - x, color=TEAL, label="x + y = 1")
    ax.axvline(1, color=RED, linestyle="--", label="x = 1")
    for p, label, offset, color in [
        ((2/3, 1/3), "(2/3, 1/3)", (-78, -18), TEAL),
        ((1, .5), "(1, 1/2)", (8, -14), RED)
    ]:
        ax.scatter(*p, s=44, color=color, zorder=5)
        ax.annotate(label, p, xytext=offset, textcoords="offset points", color=color)
    ax.set(xlim=(-.2, 1.65), ylim=(-.24, 1.17), xlabel="x", ylabel="y",
           title="Одна прямая, две шкалы")
    ax.legend(loc="upper right", fontsize=9)
    ax = fig.add_subplot(122, projection="3d")
    plane = np.eye(3)
    ax.add_collection3d(Poly3DCollection([plane], facecolor="#8ccbc4",
                                         edgecolor=TEAL, alpha=.36))
    u = np.array([2, 1, 1])
    q = u / sum(u)
    points = np.array([np.zeros(3), .68 * u])
    ax.plot(*points.T, color="0.35")
    ax.quiver(0, 0, 0, *q, color=BLUE, arrow_length_ratio=.12)
    ax.scatter(*q, color=RED, s=40)
    ax.text(*(.75 * u), "u", color=BLUE)
    ax.set(xlabel="x", ylabel="y", zlabel="z", xlim=(0, 1.55), ylim=(0, 1),
           zlim=(0, 1), title="Сечение плоскостью  x + y + z = 1")
    ax.set_box_aspect((1.55, 1, 1))
    ax.view_init(elev=20, azim=-17)
    fig.savefig(OUT / "Нормировка направления.png", dpi=165)
    plt.close(fig)


def broken_line():
    points = np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)], float)
    ell = np.array([1, 2, 3])
    # Одна линейная проекция для вершин, рёбер и векторных амплитуд.
    projection = np.array([[1, .53, -.16], [-.16, .57, 1.]])
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.7), layout="constrained")
    for ax, closed in zip(axes, (False, True)):
        amplitudes = np.zeros_like(points)
        order = [0, 1, 2, 3] + ([0] if closed else [])
        for i, j in zip(order, order[1:]):
            u = points[j] - points[i]
            q = u / (u @ ell)
            amplitudes[i] += q
            amplitudes[j] -= q
        locations = points @ projection.T
        ax.plot(*locations[order].T, ".-", color=BLUE, markersize=9)
        for label, p, v in zip("abcd", locations, amplitudes @ projection.T):
            ax.annotate("", xy=p + .72*v, xytext=p,
                        arrowprops=dict(arrowstyle="-|>", color=RED, lw=2))
            ax.annotate(label, p, xytext=(-9, 6), textcoords="offset points")
        ax.set(aspect="equal", xlim=(-.23, 2.05), ylim=(-.77, 1.7),
               title="После добавления da" if closed else "Ломаная abcd")
        ax.axis("off")
    fig.savefig(OUT / "Амплитуды ломаной.png", dpi=160)
    plt.close(fig)


def branching_square():
    points = np.array([(0, 0), (2, 2), (0, 2), (2, 0)])
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.8), layout="constrained")
    descriptions = ["Исходная линия", "Удвоены bc и ca", "Добавлено ba"]
    for panel, ax in enumerate(axes):
        if panel:
            ax.fill(*points[[0, 3, 1, 2]].T, color="#e1eff0")
            if panel == 1:
                ax.fill(*points[[0, 1, 2]].T, color="#96c9be")
        for i, j in [(1, 2), (2, 0), (0, 3), (3, 1), (0, 1)]:
            if panel == 2 and (i, j) == (0, 1):
                continue
            start, end = points[i], points[j]
            width = 3.6 if panel == 1 and (i, j) in [(1, 2), (2, 0)] else 1.7
            color = RED if (i, j) == (0, 1) else BLUE
            ax.plot(*np.array([start, end]).T, color=color, lw=width)
            ax.annotate("", xy=.4*start + .6*end, xytext=.6*start + .4*end,
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=width))
        for label, point in zip("abcd", points):
            shift = 7 if point[1] else -14
            ax.annotate(label, point, textcoords="offset points", xytext=(-3, shift))
        if panel == 1:
            ax.text(.52, 1.42, "2", fontsize=18)
            ax.text(1.42, .52, "1", fontsize=18)
        if panel == 2:
            ax.text(.95, .95, "1", fontsize=18)
        ax.set(aspect="equal", xlim=(-.2, 2.2), ylim=(-.22, 2.25),
               title=descriptions[panel])
        ax.axis("off")
    fig.savefig(OUT / "Квадрат с диагональю.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    directions()
    broken_line()
    branching_square()
