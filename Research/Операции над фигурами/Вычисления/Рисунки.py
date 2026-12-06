"""Поясняющие рисунки серии. Запуск: python Рисунки.py"""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import numpy as np

OUT = Path(__file__).resolve().parents[3] / "content/ru/Операции над фигурами/Рисунки"
OUT.mkdir(parents=True, exist_ok=True)
BLUE, GREEN, GOLD, RED, INK = "#215891", "#147968", "#f4be49", "#ac4439", "#233249"
PALE, MINT, PAPER = "#d8e8f4", "#c5e7db", "#ffffff"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.labelcolor": INK,
        "text.color": INK,
        "axes.titleweight": "bold",
        "axes.titlesize": 13,
        "axes.edgecolor": "#9aa8b2",
        "xtick.color": INK,
        "ytick.color": INK,
    }
)


def panels(names, size=None):
    fig, axes = plt.subplots(
        1,
        len(names),
        figsize=size or (4.4 * len(names), 3.8),
        layout="constrained",
        squeeze=False,
    )
    for ax, name in zip(axes[0], names):
        ax.set_title(name, loc="left", pad=12)
        ax.spines[["top", "right"]].set_visible(False)
    return fig, axes[0]


def save(fig, name):
    fig.savefig(OUT / (name + ".png"), dpi=160, facecolor=PAPER)
    plt.close(fig)


def box(ax, x, y, w, h, fill, edge=INK, **kw):
    ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge, lw=1.6, **kw))


def shape(ax, pts, fill, edge=INK, **kw):
    ax.add_patch(
        Polygon(pts, closed=True, facecolor=fill, edgecolor=edge, lw=1.8, **kw)
    )


def plane(ax, x, y, grid=True):
    ax.set_xlim(*x)
    ax.set_ylim(*y)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color="#e0e5e9", lw=0.65)


def label(ax, x, y, s, dx=3, dy=3, **kw):
    ax.annotate(s, (x, y), xytext=(dx, dy), textcoords="offset points", **kw)


def arrow(ax, a, b, color=INK):
    ax.annotate("", b, a, arrowprops={"arrowstyle": "-|>", "lw": 2, "color": color})


def rectangles():
    fig, (a, b) = panels(["Два исходных прямоугольника", "Знаки общей части"])
    for ax in (a, b):
        plane(ax, (-0.5, 5.6), (-0.5, 4.7))
        ax.set(xticks=range(6), yticks=range(5), xlabel="x", ylabel="y")
    box(a, 0, 1, 4, 3, PALE, BLUE)
    box(a, 2, 0, 3, 3, "none", GREEN, hatch="//")
    a.text(0.35, 3.35, "F", color=BLUE)
    a.text(4.4, 1.4, "G", color=GREEN)
    box(b, 2, 1, 2, 2, MINT, GREEN)
    for x, y, sign in [(2, 1, "+1"), (2, 3, "−1"), (4, 1, "−1"), (4, 3, "+1")]:
        b.plot(x, y, "o", color=INK, ms=5)
        label(b, x, y, sign, 6, 5)
    save(fig, "Пересечение по координатам")


def sections():
    fig, (a, b) = panels(["Как движутся два скачка", "Высота на строке y = 2"])
    plane(a, (-0.7, 5.7), (-0.6, 5.6))
    shape(a, [(0, 0), (5, 0), (0, 5)], PALE, BLUE)
    a.axhline(2, color=GOLD, lw=2.8)
    for p, r, s, offset in [
        ((0, 0), (0, 2), "+1", (5, 6)),
        ((5, 0), (3, 2), "−1", (7, 5)),
    ]:
        arrow(a, p, r, GREEN)
        label(a, *r, s, *offset, color=GREEN, weight="bold")
    a.set(xlabel="x", ylabel="y", xticks=range(6), yticks=range(6))
    b.plot([-0.6, 0, 0, 3, 3, 5], [0, 0, 1, 1, 0, 0], color=BLUE, lw=2.8)
    b.fill_between([0, 3], 0, 1, color=PALE)
    b.plot([0, 3], [1, 0], "o", color=BLUE)
    b.plot([0, 3], [0, 1], "o", mfc="white", mec=BLUE)
    b.set(
        xlabel="x",
        ylabel="h(x, 2)",
        xticks=[0, 1, 2, 3, 4, 5],
        yticks=[0, 1],
        ylim=(-0.15, 1.4),
    )
    save(fig, "Две границы среза")


def faces():
    fig, (a, b) = panels(["Проход снизу вверх", "Что измеряется на уровне"])
    box(a, 0, 0, 2, 1, PALE, BLUE)
    for level, delta in [(0, "+1"), (1, "−1")]:
        a.plot([-0.35, 2.4], [level] * 2, color=GREEN, ls="--")
        arrow(a, (1.6, level - 0.22), (1.6, level + 0.25))
        label(a, 2, level, "B = " + delta, 1, 7)
    for y, h in [(-0.32, 0), (0.5, 1), (1.35, 0)]:
        a.text(0.1, y, f"h = {h}")
    plane(a, (-0.45, 3), (-0.55, 1.6), False)
    a.axis("off")
    b.step([-0.4, 0, 1, 1.45], [0, 1, 0, 0], where="post", lw=2.7, color=BLUE)
    b.plot([0, 1], [1, 0], "o", color=BLUE)
    b.plot([0, 1], [0, 1], "o", mfc="white", mec=BLUE)
    b.set(
        xlabel="Уровень z",
        ylabel="Высота на вертикали",
        yticks=[0, 1],
        xticks=[0, 1],
        ylim=(-0.2, 1.4),
    )
    save(fig, "Срез и скачок")


def angles():
    fig, (a, b) = panels(["Две ограничивающие прямые", "Правый край из двух лучей"])
    ys = np.linspace(0, 3, 101)
    for ax in (a, b):
        plane(ax, (-1.3, 4), (-0.3, 3.2))
        ax.plot(2 - ys, ys, color=BLUE, lw=2, ls="--")
        ax.plot(ys, ys, color=RED, lw=2, ls="-.")
        ax.set(xlabel="x", ylabel="y", xticks=[-1, 0, 1, 2, 3, 4], yticks=[0, 1, 2, 3])
    a.fill_betweenx(ys, 2 - ys, 4, color=PALE, alpha=0.7)
    a.fill_betweenx(ys, ys, 4, color="none", edgecolor=RED, hatch="//", linewidth=0)
    label(a, 2.4, 2.4, "x = y", 5, 0, color=RED)
    label(a, -0.5, 2.5, "x = 2 − y", 0, 10, color=BLUE)
    b.fill_betweenx(ys, np.maximum(2 - ys, ys), 4, color=MINT)
    b.plot(np.maximum(2 - ys, ys), ys, lw=3, color=GREEN)
    for x, y, t in [(2, 0, "r"), (1, 1, "s")]:
        b.plot(x, y, "o", color=INK)
        label(b, x, y, t, 6, 3)
    save(fig, "Произведение углов")


def profiles():
    fig, (a, b) = panels(["Часть ниже секущей", "Длина горизонтального среза"])
    plane(a, (-0.4, 5.5), (-0.4, 5.5))
    shape(a, [(0, 0), (5, 0), (0, 5)], PALE, BLUE)
    shape(a, [(0, 0), (5, 0), (3, 2), (0, 2)], MINT, GREEN)
    a.axhline(2, color=RED, ls="--")
    a.text(0.25, 0.7, "S = 8")
    a.set(xlabel="x", ylabel="y")
    b.plot([0, 5], [5, 0], lw=2.4, color=BLUE)
    b.fill_between([0, 2], [5, 3], color=MINT)
    b.vlines(2, 0, 3, color=RED, ls="--")
    b.plot(2, 3, "o", color=RED)
    label(b, 2, 3, "(2, 3)")
    b.set(
        xlabel="Уровень s",
        ylabel="Длина g(s)",
        xticks=range(6),
        yticks=range(6),
        ylim=(0, 5.5),
    )
    save(fig, "Трапеция и профиль")
    fig, (a, b) = panels(["Шкала ℓ = x + 2y", "Площадь ниже уровня"])
    plane(a, (-0.65, 5.9), (-0.6, 5.9))
    shape(a, [(0, 0), (5, 0), (0, 5)], PALE, BLUE)
    for s in [2, 4, 6, 8]:
        x = np.linspace(0, min(s, 10 - s), 20)
        a.plot(x, (s - x) / 2, color=GREEN, lw=1)
    for x, y, s in [(0, 0, "0"), (5, 0, "5"), (0, 5, "10")]:
        label(a, x, y, "ℓ = " + s, 3, 5)
    a.set(xlabel="x", ylabel="y")
    s = np.linspace(-1, 11, 220)
    v = (
        np.maximum(s, 0) ** 2
        - 2 * np.maximum(s - 5, 0) ** 2
        + np.maximum(s - 10, 0) ** 2
    ) / 4
    b.plot(s, v, color=BLUE, lw=2.5)
    b.scatter([0, 5, 10], [0, 6.25, 12.5], color=GREEN)
    b.set(
        xlabel="Уровень s",
        ylabel="Площадь V(s)",
        xticks=[0, 5, 10],
        yticks=[0, 6.25, 12.5],
    )
    save(fig, "Площадь и моменты треугольника")


def stars():
    angle = np.pi / 2 + np.arange(5) * 2 * np.pi / 5

    def points(angles, r):
        return np.stack((r * np.cos(angles), r * np.sin(angles)), axis=1)

    outer = points(angle, 1)
    inner = points(angle + np.pi / 5, np.cos(2 * np.pi / 5) / np.cos(np.pi / 5))
    outline = np.stack((outer, inner), axis=1).reshape(10, 2)
    fig, axes = panels(["Индекс обхода", "Порог h ≥ 1", "Порог h ≥ 2"], (10.2, 3.5))
    for ax in axes:
        plane(ax, (-1.15, 1.15), (-1.1, 1.18), False)
        ax.axis("off")
    shape(axes[0], outline, PALE, BLUE)
    shape(axes[0], inner, GOLD, BLUE)
    path = outer[[0, 2, 4, 1, 3, 0]]
    axes[0].plot(*path.T, color=BLUE, lw=1.3)
    axes[0].text(0, 0, "2", ha="center", va="center")
    axes[0].text(0, 0.63, "1", ha="center")
    shape(axes[1], outline, MINT, GREEN)
    shape(axes[2], outline, "none", "#bdc5cc")
    shape(axes[2], inner, GOLD, RED)
    axes[2].scatter(*inner.T, color=RED, zorder=3, s=22)
    save(fig, "Уровни звезды")


def overlay():
    fig, (a,) = panels(["Как меняется видимая граница"], (8.7, 3.5))

    def bar(x, end, y, c, text):
        box(a, x, y - 0.25, end - x, 0.5, c, "white")
        a.text((x + end) / 2, y, text, ha="center", va="center")

    for x, end, c, t in [(0, 5, PALE, "синий"), (5, 10, MINT, "зелёный")]:
        bar(x, end, 3, c, t)
        bar(x, end, 0, c, t)
    bar(3, 7, 2, GOLD, "жёлтый")
    for x, end, c, t in [
        (0, 3, PALE, "синий"),
        (3, 7, GOLD, "жёлтый"),
        (7, 10, MINT, "зелёный"),
    ]:
        bar(x, end, 1, c, t)
    a.set(
        yticks=[3, 2, 1, 0],
        yticklabels=["Нижний слой", "Верхний слой", "Видно", "После отмены"],
        xticks=[0, 3, 5, 7, 10],
        ylim=(-0.6, 3.6),
        xlim=(-0.2, 10.2),
    )
    a.grid(axis="x", ls=":", color="#96a5b2")
    a.set_axisbelow(True)
    save(fig, "Вытеснение цветов")


def motion():
    fig, (a, b) = panels(["Перенос на (t, t)", "Площадь перекрытия"])
    plane(a, (-0.15, 1.7), (-0.15, 1.7))
    box(a, 0, 0, 1, 1, PALE, BLUE)
    box(a, 0.45, 0.45, 1, 1, "none", GREEN)
    box(a, 0.45, 0.45, 0.55, 0.55, MINT, GREEN)
    arrow(a, (0, 0), (0.45, 0.45), RED)
    a.set(xlabel="x", ylabel="y", xticks=[0, 0.45, 1, 1.45], yticks=[0, 0.45, 1, 1.45])
    t = np.linspace(0, 1.5, 100)
    b.plot(t, np.maximum(1 - t, 0) ** 2, lw=2.8, color=BLUE)
    b.plot(1, 0, "o", color=RED)
    label(b, 1, 0, "касание", 0, 12)
    b.set(
        xlabel="Сдвиг t",
        ylabel="S(t, t)",
        xticks=[0, 0.5, 1, 1.5],
        yticks=[0, 0.25, 0.5, 1],
        ylim=(-0.06, 1.09),
    )
    save(fig, "Движение квадратов")


def balance():
    fig, axes = panels(["Общий баланс равен нулю", "Верхние концы гасят скачки"])
    for i, ax in enumerate(axes):
        plane(ax, (-0.45, 2.52), (-0.65, 3.6))
        h = 4 if i == 0 else 2
        box(ax, 0, 0, 1, h, MINT, GREEN)
        box(ax, 1, 0, 1, h, "#f7d8cb", RED)
        ax.text(0.5, 1, "+1", ha="center")
        ax.text(1.5, 1, "−1", ha="center")
        for x, t in enumerate(["+1", "−2", "+1"]):
            ax.plot(x, 0, "o", color=INK)
            label(ax, x, 0, t, -7, -15)
        if i == 0:
            for x in [0.5, 1.5]:
                arrow(ax, (x, 2.6), (x, 3.45))
        else:
            for x, t in enumerate(["−1", "+2", "−1"]):
                ax.plot(x, 2, "o", color=INK)
                label(ax, x, 2, t, -7, 7)
        ax.set(xticks=[0, 1, 2], yticks=[0, 1, 2, 3], xlabel="x", ylabel="y")
    save(fig, "Баланс на прямых")


def frame(ax, x, y, w, h, opening):
    box(ax, x, y, w, h, PALE, BLUE)
    ox, oy, ow, oh = opening
    box(ax, ox, oy, ow, oh, PAPER, BLUE)


def topology():
    fig, (a, b) = panels(["Горизонтальные срезы рамки", "Граф компонент среза"])
    plane(a, (-0.3, 4.3), (-0.3, 4.3))
    frame(a, 0, 0, 4, 4, (1, 1, 2, 2))
    for y, spans in [(0.5, [(0, 4)]), (2, [(0, 1), (3, 4)]), (3.5, [(0, 4)])]:
        for x1, x2 in spans:
            a.plot([x1, x2], [y, y], color=RED, lw=3.5, solid_capstyle="round")
    a.set(xlabel="x", ylabel="Уровень y")
    for xy in [
        [(0, 0), (0, 1)],
        [(0, 1), (-1, 2), (0, 3)],
        [(0, 1), (1, 2), (0, 3)],
        [(0, 3), (0, 4)],
    ]:
        b.plot(*zip(*xy), color=GREEN, lw=2.7)
    b.scatter([0] * 4, [0, 1, 3, 4], color=INK, zorder=4)
    for y, t in [(1, "разделение"), (3, "соединение")]:
        label(b, 0, y, t, 9, 0)
    b.set(
        xlim=(-1.5, 1.7),
        ylim=(-0.3, 4.3),
        xticks=[],
        yticks=range(5),
        ylabel="Уровень y",
    )
    save(fig, "Рамка и граф срезов")
    fig, axes = panels(
        ["Сплошной куб", "Сквозной канал", "Внутренняя полость"], (10.6, 4.2)
    )
    for i, ax in enumerate(axes):
        for j, y in enumerate([0, 1.25, 2.5]):
            if i == 1 or (i == 2 and j == 1):
                frame(ax, 0, y, 0.95, 0.95, (0.28, y + 0.28, 0.39, 0.39))
            else:
                box(ax, 0, y, 0.95, 0.95, PALE, BLUE)
            ax.text(
                1.15,
                y + 0.47,
                "χ = " + ("0" if i == 1 or (i == 2 and j == 1) else "1"),
                va="center",
            )
        ax.set(
            xlim=(-0.15, 2.1),
            ylim=(-0.1, 3.55),
            aspect="equal",
            xticks=[],
            yticks=[0.47, 1.72, 2.97],
            yticklabels=["низ", "середина", "верх"] if i == 0 else [],
        )
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    save(fig, "Три куба в сечении")


def tetrahedron():
    fig = plt.figure(figsize=(8, 4), layout="constrained")
    a = fig.add_subplot(121, projection="3d")
    b = fig.add_subplot(122)
    pts = np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)])
    for i, p in enumerate(pts):
        for q in pts[i + 1 :]:
            a.plot(*np.array([p, q]).T, color=BLUE, lw=1.6)
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    cut = [(0, 0, 0.4), (0.6, 0, 0.4), (0, 0.6, 0.4)]
    a.add_collection3d(
        Poly3DCollection([cut], facecolor=MINT, edgecolor=GREEN, alpha=0.9)
    )
    a.set(
        xlabel="x",
        ylabel="y",
        zlabel="z",
        xticks=[0, 1],
        yticks=[0, 1],
        zticks=[0, 0.4, 1],
        title="Плоскость z = 0,4",
    )
    a.set_box_aspect((1, 1, 1))
    a.view_init(22, -62)
    shape(b, [(0, 0), (0.6, 0), (0, 0.6)], MINT, GREEN)
    shape(b, [(0, 0), (1, 0), (0, 1)], "none", BLUE, ls="--")
    arrow(b, (1, 0), (0.6, 0), RED)
    arrow(b, (0, 1), (0, 0.6), RED)
    plane(b, (-0.15, 1.13), (-0.14, 1.13))
    b.set(
        title="Вид сверху",
        xlabel="x",
        ylabel="y",
        xticks=[0, 0.6, 1],
        yticks=[0, 0.6, 1],
    )
    save(fig, "Срез тетраэдра")


def seasons():
    fig, (ax,) = panels(["Один оборот годовой шкалы"], (9.8, 3.1))
    first = {1, 2, 3, 11, 12}
    second = set(range(2, 13))
    for y, active, fill in [
        (2, first, PALE),
        (1, second, "#fde5ae"),
        (0, first & second, MINT),
    ]:
        for i in range(1, 13):
            box(
                ax,
                i - 0.5,
                y - 0.29,
                1,
                0.58,
                fill if i in active else "#f2f4f6",
                "white",
            )
    ax.set(
        yticks=[0, 1, 2],
        yticklabels=["Пересечение", "Февраль – декабрь", "Ноябрь – март"],
        xticks=range(1, 13),
        xticklabels="янв фев мар апр май июн июл авг сен окт ноя дек".split(),
        xlim=(0.35, 12.65),
        ylim=(-0.5, 2.52),
    )
    ax.tick_params(length=0)
    save(fig, "Годовые сезоны")


def wedge_triangle():
    fig, axes = panels(
        ["Левый скачок +1", "Правый скачок −1", "Сумма на каждой строке"], (11.9, 3.6)
    )
    for ax in axes:
        plane(ax, (-0.5, 6), (-0.5, 5.7))
        ax.set(xticks=[0, 3, 5], yticks=[0, 2, 5], xlabel="x", ylabel="y")
    box(axes[0], 0, 0, 6.6, 5, PALE, BLUE)
    shape(axes[1], [(5, 0), (6.6, 0), (6.6, 5), (0, 5)], "#f7d8cb", RED)
    shape(axes[2], [(0, 0), (5, 0), (0, 5)], MINT, GREEN)
    for ax, lo, hi in zip(axes, [0, 3, 0], [6, 6, 3]):
        ax.axhline(2, color=INK, lw=0.8, ls=":")
        ax.plot([lo, hi], [2, 2], color=INK, lw=2.8)
    save(fig, "Сложение углов треугольника")


def leibniz():
    fig, axes = panels(
        ["Верхняя полуплоскость f", "Левая полуплоскость g", "Произведение fg"],
        (11.5, 3.6),
    )
    for ax, (x, y, w, h) in zip(axes, [(-1, 0, 2, 1), (-1, -1, 1, 2), (-1, 0, 1, 1)]):
        plane(ax, (-1, 1), (-1, 1), False)
        box(ax, x, y, w, h, MINT, GREEN)
        ax.axhline(0, color=INK, lw=1)
        ax.axvline(0, color=INK, lw=1)
        ax.set(xticks=[], yticks=[])
        for xx in [-0.5, 0.5]:
            for yy in [-0.5, 0.5]:
                ax.text(
                    xx,
                    yy,
                    str(int(x < xx < x + w and y < yy < y + h)),
                    ha="center",
                    va="center",
                )
    arrow(axes[0], (-0.6, 0), (0.7, 0), BLUE)
    arrow(axes[1], (0, -0.6), (0, 0.7), RED)
    axes[2].plot(0, 0, "o", color=RED)
    label(axes[2], 0, 0, "−1/ζ", 5, 6, color=RED)
    save(fig, "Скачки на пересечении")


def local_euler():
    fig, axes = panels(["Одна клетка", "Три клетки", "Диагональная пара"], (10, 3.5))
    for ax, cells, weight in zip(
        axes,
        [[(0, 0)], [(0, 0), (0, 1), (1, 0)], [(0, 0), (1, 1)]],
        ["+1/4", "−1/4", "−1/2"],
    ):
        for x in range(2):
            for y in range(2):
                box(ax, x, y, 1, 1, MINT if (x, y) in cells else PAPER, "#8897a5")
        ax.plot(1, 1, "o", color=RED)
        ax.text(1, -0.28, "Вклад узла  " + weight, ha="center")
        plane(ax, (-0.15, 2.15), (-0.52, 2.12), False)
        ax.axis("off")
    save(fig, "Вклады узла в характеристику Эйлера")


def critical_sections():
    from itertools import combinations
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    fig = plt.figure(figsize=(10.5, 5.1), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=(2.7, 1))
    base = [(0, 0, 0), (2, 0, 0), (0, 2, 0)]
    for col, name in enumerate(["Общая вершина", "Общее ребро", "Общая грань"]):
        common = base[: col + 1]
        lower = np.array(
            common + [(0, 0, -1)] + [(x, y, -1) for x, y, z in base[col + 1 :]]
        )
        upper = lower * np.array([1, 1, -1])
        ax = fig.add_subplot(grid[0, col], projection="3d")
        for tetra, shade in [(lower, BLUE), (upper, GREEN)]:
            triangles = [tetra[list(ids)] for ids in combinations(range(4), 3)]
            ax.add_collection3d(
                Poly3DCollection(
                    triangles,
                    facecolor=shade,
                    edgecolor=shade,
                    linewidth=0.95,
                    alpha=0.12,
                )
            )
        if col == 0:
            ax.scatter([0], [0], [0], color=RED, s=42)
        elif col == 1:
            ax.plot([0, 2], [0, 0], [0, 0], color=RED, lw=3)
        else:
            ax.add_collection3d(
                Poly3DCollection([common], facecolor=GOLD, edgecolor=RED, alpha=0.78)
            )
        ax.set(xlim=(-0.2, 2.1), ylim=(-0.2, 2.1), zlim=(-1, 1), title=name)
        ax.view_init(elev=15, azim=-65)
        ax.set_box_aspect((1, 1, 1))
        ax.set_axis_off()
        layer = fig.add_subplot(grid[1, col])
        if col == 0:
            layer.plot(0, 0, "o", color=RED, ms=8)
        elif col == 1:
            layer.plot([0, 2], [0, 0], "o-", color=RED, lw=2)
        else:
            shape(layer, [(0, 0), (2, 0), (0, 2)], GOLD, RED)
        layer.set(xlim=(-0.25, 2.25), ylim=(-0.3, 2.25), aspect="equal")
        layer.axis("off")
        layer.set_title(
            ["Точка", "Отрезок", "Треугольник"][col] + "   ·   χ = 1", fontsize=11
        )
    fig.suptitle(
        "Два тетраэдра и их замкнутый срез при z = 0", fontsize=15, weight="bold"
    )
    save(fig, "Критический срез тетраэдров")


if __name__ == "__main__":
    rectangles()
    sections()
    faces()
    angles()
    profiles()
    stars()
    overlay()
    motion()
    balance()
    topology()
    tetrahedron()
    seasons()
    wedge_triangle()
    leibniz()
    local_euler()
    critical_sections()
