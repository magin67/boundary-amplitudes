"""PNG по тем же рёбрам, для которых проверены ранги."""
from pathlib import Path
from math import sqrt
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon, Rectangle
import numpy as np
from раскраски import certificates
from поверхности import cube

OUT = Path(__file__).resolve().parents[3] / "content" / "ru" / "Топология амплитуд границ" / "Рисунки"
INK, FILL = "#263b49", "#b5dfe0"
PALETTE = ("#007a89", "#c45918", "#7952a0", "#424d59")
STYLES = ("-", "--", "-.", ":")


def panel(ax, title):
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=11, color=INK)


def save(fig, filename):
    fig.savefig(OUT / filename, dpi=185, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def edge(ax, p, q, k):
    ax.plot(*zip(p, q), color=PALETTE[k], linestyle=STYLES[k], linewidth=2,
            solid_capstyle="round", dash_capstyle="round")


def plane_point(name, v):
    if name == "Куб":
        x, y, z = v
        return (2*x-1)*(1+z), (2*y-1)*(1+z)
    if name == "Октаэдр":
        return [(-2, -1), (2, -1), (.65, .05), (-.65, .05), (0, 2.5), (0, -.55)][v]
    if name == "16 треугольников":
        return v[0]+v[1]/2, v[1]*sqrt(3)/2
    return v


def charts(data):
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.2), layout="constrained")
    for ax, (name, mesh, colors) in zip(axes.flat, data[:7]):
        panel(ax, name)
        for (u, v), k in zip(mesh.edges, colors):
            edge(ax, plane_point(name, u), plane_point(name, v), k)
        ax.scatter(*zip(*(plane_point(name, v) for v in mesh.vertices)), s=11, color=INK, zorder=3)
    ax = axes.flat[-1]
    panel(ax, "Типы рёбер")
    for k in range(3):
        edge(ax, (0, -k), (1, -k), k)
        ax.text(1.3, -k, str(k+1), va="center")
    ax.set_xlim(-.5, 2.5)
    save(fig, "Леса в плоских графах.png")

    fig, axes = plt.subplots(1, 5, figsize=(13, 3.2), layout="constrained")
    for ax, (name, mesh, colors) in zip(axes, data[7:]):
        panel(ax, name)
        twist = name in ("Клейн", "Мёбиус")
        wrap_y = name not in ("Мёбиус", "Цилиндр")

        def vertex(i, j):
            if i == 3:
                i, j = 0, 3-j if twist else j
            return i, j % 3 if wrap_y else j

        mapping = dict(zip(mesh.edges, colors))
        for i in range(4):
            for j in range(4):
                ends = []
                if i < 3:
                    ends.append((i+1, j))
                if j < 3:
                    ends.append((i, j+1))
                if i < 3 and j < 3 and "Триангуляция" in name:
                    ends.append((i+1, j+1))
                for q in ends:
                    key = tuple(sorted((vertex(i, j), vertex(*q))))
                    edge(ax, (i, j), q, mapping[key])
        ax.text(1.5, -.43, "шов с отражением" if twist else "прямой шов", ha="center", fontsize=9)
    save(fig, "Раскраски на развёртках.png")


def strip(ax, values, flipped=False, periodic_y=False):
    n, m = len(values), len(values[0])
    for j, row in enumerate(values):
        for i, v in enumerate(row):
            ax.add_patch(Rectangle((i, j), 1, 1, ec="#74838b", lw=.85,
                                   fc=FILL if v else "white"))
            ax.text(i+.5, j+.5, str(v), ha="center", va="center", fontsize=8)
    for x, reverse in [(-.22, False), (m+.22, flipped)]:
        a, b = (.25, n-.25) if not reverse else (n-.25, .25)
        ax.annotate("", (x, b), (x, a), arrowprops={"arrowstyle": "->", "color": INK})
    if periodic_y:
        for y in (-.22, n+.22):
            ax.annotate("", (m-.2, y), (.2, y), arrowprops={"arrowstyle": "->", "color": INK})
    ax.set(xlim=(-.55, m+.55), ylim=(-.55, n+.55))


def scalar_figures():
    fig, axes = plt.subplots(1, 4, figsize=(11.5, 3), layout="constrained")
    ax = axes[0]
    panel(ax, "Плоскость • диск")
    ax.add_patch(Ellipse((0, 0), 2, 1.65, fc=FILL, ec=PALETTE[0], lw=2))
    ax.text(0, 0, "1", ha="center", va="center")
    ax.text(1.05, .75, "0", ha="center")
    ax.set(xlim=(-1.5, 1.5), ylim=(-1.2, 1.2))
    ax = axes[1]
    panel(ax, "Сфера • полушарие")
    x = np.linspace(-1, 1, 240)
    h = np.sqrt(np.maximum(0, 1-x*x))
    ax.fill_between(x, -.24*h, h, color=FILL)
    ax.add_patch(Ellipse((0, 0), 2, 2, fc="none", ec=INK))
    ax.plot(x, -.24*h, color=PALETTE[0])
    ax.plot(x, .24*h, color=PALETTE[0], ls=":")
    ax.text(0, .52, "1", ha="center")
    ax.text(0, -.62, "0", ha="center")
    ax.set(xlim=(-1.25, 1.25), ylim=(-1.2, 1.2))
    panel(axes[2], "Цилиндр • пояс")
    strip(axes[2], [[0]*4, [1]*4, [0]*4])
    panel(axes[3], "Тор • ряд и столбец")
    strip(axes[3], [[0, 1, 0, 0], [1, 2, 1, 1], [0, 1, 0, 0]], periodic_y=True)
    save(fig, "Скалярные области.png")

    fig, axes = plt.subplots(1, 3, figsize=(9, 3.4), layout="constrained")
    panel(axes[0], "Мёбиус • парные полосы")
    strip(axes[0], [[1]*4, [0]*4, [0]*4, [1]*4], flipped=True)
    panel(axes[1], "Мёбиус • средняя полоса")
    strip(axes[1], [[0]*4, [1]*4, [0]*4], flipped=True)
    panel(axes[2], "Клейн • добавлен столбец")
    strip(axes[2], [[1, 2, 1, 1], [0, 1, 0, 0], [1, 2, 1, 1]], True, True)
    save(fig, "Полосы при отражении.png")


def sphere_grids():
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 2.8), layout="constrained")
    normal = np.array([3., 1.5, 1.])
    normal /= np.linalg.norm(normal)
    right = np.cross([0, 0, 1], normal)
    right /= np.linalg.norm(right)
    up = np.cross(normal, right)

    def curve(ax, points, color):
        # Оборот сферы виден пунктиром, тип линии задаёт цвет.
        front = points @ normal >= 0
        for visible, style, alpha in [(False, ":", .55), (True, "-", 1.)]:
            xy = np.column_stack((points @ right, points @ up))
            xy[front != visible] = np.nan
            ax.plot(*xy.T, color=color, ls=style, lw=1.6, alpha=alpha)

    def parallel(ax, latitude):
        angle = np.linspace(0, 2*np.pi, 251)
        points = np.column_stack((np.cos(angle)*np.cos(latitude),
                                  np.sin(angle)*np.cos(latitude),
                                  np.full_like(angle, np.sin(latitude))))
        curve(ax, points, PALETTE[0])

    for ax, title in zip(axes, ["Два полушария", "Сферический куб", "Пять долек, четыре пояса"]):
        panel(ax, title)
        ax.add_patch(Ellipse((0, 0), 2, 2, fc="none", ec="#8b999f", lw=.9))
        ax.set(xlim=(-1.12, 1.12), ylim=(-1.12, 1.12))
    parallel(axes[0], 0)
    mesh = cube()
    t = np.linspace(0, 1, 121)[:, None]
    for (u, v), k in zip(mesh.edges, mesh.colors):
        pts = (1-t)*(2*np.array(u)-1) + t*(2*np.array(v)-1)
        pts /= np.linalg.norm(pts, axis=1)[:, None]
        curve(axes[1], pts, PALETTE[k])
    for lat in (-np.pi/4, 0, np.pi/4):
        parallel(axes[2], lat)
    lat = np.linspace(-np.pi/2, np.pi/2, 151)
    for lon in 2*np.pi*np.arange(5)/5:
        curve(axes[2], np.column_stack((np.cos(lat)*np.cos(lon),
                                        np.cos(lat)*np.sin(lon), np.sin(lat))), PALETTE[1])
    save(fig, "Три разметки сферы.png")



def join_diagram():
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4), layout="constrained")
    for ax, geometric in zip(axes, (True, False)):
        panel(ax, "Разбиение тетраэдра" if geometric else "Поперечные рёбра")
        a = [(i, .24*i if geometric else 0) for i in range(4)]
        b = [(.4+.37*j if geometric else .5+j, 2+.50*j if geometric else 2) for j in range(3)]
        if geometric:
            ax.add_patch(Polygon([a[0], a[1], b[2]], fc=FILL, ec="none"))
            edge(ax, a[0], a[-1], 0)
            edge(ax, b[0], b[-1], 1)
        for i, p in enumerate(a):
            for j, q in enumerate(b):
                strong = i in (0, 1) and j in (1, 2)
                ax.plot(*zip(p, q), color=PALETTE[0] if strong else "#adb8bd",
                        lw=2 if strong else .8)
        for letter, points, dy in [("a", a, -.22), ("b", b, .19)]:
            for i, (x, y) in enumerate(points):
                ax.scatter(x, y, s=14, color=INK, zorder=4)
                ax.text(x, y+dy, "$%s_%d$" % (letter, i), ha="center", va="center")
        ax.margins(.18, .16)
    save(fig, "Тетраэдр и двудольный граф.png")


if __name__ == "__main__":
    charts(list(certificates()))
    scalar_figures()
    sphere_grids()
    join_diagram()
