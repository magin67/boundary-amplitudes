"""Амплитуды ромбов при ℓ=x−iy. Запуск печатает таблицу и строит рисунок."""

from cmath import rect
from math import isclose, pi, sin, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon


def direction(k):
    return rect(1, k * pi / 5)


def rhombus(k, m):
    u, v = direction(k), direction(k + m)
    return [0j, u, u + v, v]


def vertex_amplitude(vertices, index):
    """Формула конуса для выпуклой вершины и двух лучей из неё."""
    p = vertices[index]
    u = vertices[(index + 1) % len(vertices)] - p
    v = vertices[index - 1] - p
    determinant = u.real * v.imag - u.imag * v.real
    return abs(determinant) / (u.conjugate() * v.conjugate())


def slope(k):
    u = direction(k)
    return u.imag / u.conjugate()


def check_amplitudes():
    fields = {}
    for m in (1, 2):
        values = []
        for k in range(5):
            vertices = rhombus(k, m)
            a = vertex_amplitude(vertices, 0)
            expected = rect(sin(m * pi / 5), (2 * k + m) * pi / 5)
            assert abs(a - expected) < 1e-12
            assert abs(a - (slope(k + m) - slope(k))) < 1e-12
            for index in (1, 2, 3):
                assert abs(vertex_amplitude(vertices, index) - (-1)**index * a) < 1e-12
            values.append(a)
        fields[m] = values

    assert isclose(abs(fields[2][0] / fields[1][0]), (1 + sqrt(5)) / 2)
    centre = sum(vertex_amplitude(rhombus(2 * j, 2), 0) for j in range(5))
    assert abs(centre) < 1e-12
    print(" k       узкий ромб              широкий ромб")
    for k, (thin, thick) in enumerate(zip(fields[1], fields[2])):
        print(f"{k:2}  {thin.real: .6f}{thin.imag:+.6f}i     "
              f"{thick.real: .6f}{thick.imag:+.6f}i")
    print(f"|A в центре солнца| = {abs(centre):.3g}")
    return fields


def fill_rhombus(ax, vertices, color):
    points = [(p.real, p.imag) for p in vertices]
    ax.add_patch(Polygon(points, closed=True, facecolor=color, edgecolor="#243745",
                         linewidth=1.6))


def draw(fields, destination):
    blue, orange = "#35618d", "#aa4a26"
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.6), layout="constrained")
    for ax in axes.flat:
        ax.set_aspect("equal")

    axes[0, 0].set_title("Два ромба единичной стороны", loc="left")
    for m, shift, color, label in [(1, 0, "#c8dcec", "36°"), (2, 2.15, "#f7d8c6", "72°")]:
        fill_rhombus(axes[0, 0], [p + shift for p in rhombus(0, m)], color)
        axes[0, 0].text(shift + 0.53, 0.10, label, ha="center", fontsize=11)
    axes[0, 0].set(xlim=(-0.12, 3.65), ylim=(-0.55, 1.65))
    axes[0, 0].axis("off")

    ax = axes[0, 1]
    ax.set_title("Пять направлений рёбер", loc="left")
    for k in range(5):
        u = direction(k)
        ax.plot([-u.real, u.real], [-u.imag, u.imag], color=blue, lw=1.6)
        ax.text(1.13 * u.real, 1.13 * u.imag, f"$u_{k}$", ha="center", va="center")
    ax.set(xlim=(-1.28, 1.28), ylim=(-1.16, 1.3))
    ax.axis("off")

    ax = axes[1, 0]
    ax.set_title("Амплитуды острых вершин", loc="left")
    ax.axhline(0, color="#a6adb3", lw=0.8)
    ax.axvline(0, color="#a6adb3", lw=0.8)
    for m, color, marker, label in [(1, blue, "o", "Узкий"), (2, orange, "D", "Широкий")]:
        values = fields[m] + [fields[m][0]]
        ax.plot([a.real for a in values], [a.imag for a in values], marker=marker,
                markersize=5, color=color, label=label)
    ax.set(xlabel="Re A", ylabel="Im A", xlim=(-1.06, 1.12), ylim=(-1.06, 1.06))
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False)

    ax = axes[1, 1]
    ax.set_title("«Солнце» из пяти широких ромбов", loc="left")
    for j in range(5):
        fill_rhombus(ax, rhombus(2 * j, 2), "#f7d8c6")
    ax.plot(0, 0, "o", color=orange, ms=6)
    ax.text(0, -1.88, "Сумма в центре равна нулю", ha="center")
    ax.set(xlim=(-1.9, 1.9), ylim=(-2.0, 1.75))
    ax.axis("off")

    fig.savefig(destination, dpi=175, facecolor="white", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    amplitudes = check_amplitudes()
    figure_path = Path(__file__).resolve().parents[3] / "content" / "ru" / "Фигуры и их границы" / "Рисунки" / "Ромбы Пенроуза.png"
    draw(amplitudes, figure_path)
