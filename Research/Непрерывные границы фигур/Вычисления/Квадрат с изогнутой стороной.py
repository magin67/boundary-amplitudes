"""Площадь под изогнутой стороной по геометрической мере на шкале x−iy."""

from pathlib import Path

import matplotlib
import numpy as np
from scipy.integrate import quad, quad_vec

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def height(x, a):
    return 1 + a * np.sin(np.pi * x) ** 2


def density_dx(x, a):
    """Мера положительного обхода, записанная на возрастающей оси x."""
    first = a * np.pi * np.sin(2 * np.pi * x)
    second = 2 * a * np.pi**2 * np.cos(2 * np.pi * x)
    return second / (1 - 1j * first) ** 2


def check(a):
    mass, _ = quad_vec(lambda x: density_dx(x, a), 0, 1)

    def area_integrand(x):
        scale = x - 1j * height(x, a)
        return scale**2 * density_dx(x, a) / 2

    upper_area, _ = quad_vec(area_integrand, 0, 1)
    direct_area, _ = quad(lambda x: height(x, a), 0, 1)
    # Считаем угловые веса независимо из касательных двух смежных сторон.
    corners = [0j, 1 + 0j, 1 + 1j, 1j]
    corner_area = 0j
    for k, point in enumerate(corners):
        incoming = point - corners[k - 1]
        outgoing = corners[(k + 1) % 4] - point
        weight = incoming.imag / incoming.conjugate() - outgoing.imag / outgoing.conjugate()
        corner_area += point.conjugate() ** 2 * weight / 2

    assert abs(mass) < 1e-10
    assert abs(corner_area - 1) < 1e-10
    assert abs(upper_area - a / 2) < 1e-10
    assert abs(direct_area - corner_area - upper_area) < 1e-10
    print(f"a = {a:5.2f}   |масса дуги| = {abs(mass):.2e}   "
          f"вклад дуги = {upper_area.real: .6f}   площадь = {direct_area:.6f}")


def draw(destination):
    a = 0.25
    x = np.linspace(0, 1, 801)
    y = height(x, a)
    measure = density_dx(x, a)
    blue, orange = "#35618d", "#aa4a26"
    fig, (shape, components) = plt.subplots(1, 2, figsize=(9.0, 3.9),
                                             layout="constrained")
    shape.fill_between(x, 0, 1, color="#e5edf5")
    shape.fill_between(x, 1, y, color="#f4c9ac")
    shape.plot([0, 0, 1, 1], [1, 0, 0, 1], color=blue, lw=2)
    shape.plot(x, y, color=orange, lw=2)
    shape.plot([0, 1], [1, 1], linestyle="--", color=blue, lw=1)
    shape.scatter([0, 1, 1, 0], [0, 0, 1, 1], color=blue, zorder=3)
    shape.text(0.5, 0.5, "1", ha="center", va="center", fontsize=13)
    shape.text(0.5, 1.10, "+1/8", ha="center", va="center", fontsize=11)
    shape.set(aspect="equal", xlim=(-0.12, 1.12), ylim=(-0.1, 1.4),
              xlabel="$x$", ylabel="$y$", title="Площадь при $a=1/4$")

    components.axhline(0, color="#939ca3", lw=0.8)
    components.plot(x, measure.real, color=blue, lw=2, label=r"$\mathrm{Re}(dA/dx)$")
    components.plot(x, measure.imag, color=orange, lw=2, ls="--",
                    label=r"$\mathrm{Im}(dA/dx)$")
    components.set(xlim=(0, 1), xlabel="$x$", ylabel="$dA/dx$")
    components.legend(loc="lower center", bbox_to_anchor=(0.5, 0.99),
                      ncol=2, frameon=False, fontsize=9)
    components.set_title("Плотность меры на верхней стороне", pad=29)
    for ax in (shape, components):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(destination, dpi=175, facecolor="white", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    for amplitude in (-0.8, 0, 0.25, 0.75):
        check(amplitude)
    image = Path(__file__).resolve().parents[3] / "content" / "ru" / "Непрерывные границы фигур" / "Рисунки" / "Квадрат с изогнутой стороной.png"
    draw(image)
