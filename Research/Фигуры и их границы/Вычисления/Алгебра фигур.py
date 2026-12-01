"""Примеры к заметке «Алгебра фигур». Для запуска нужен Python 3 с SymPy."""

from collections import defaultdict
from importlib import import_module

import sympy as sp

vertex_data = import_module("Интегрирование границ").vertex_data


def join_product(first, second):
    """Произведение двух скалярных точечных записей на общей прямоугольной сетке."""
    result = defaultdict(int)
    for (ax, ay), g in first.items():
        for (bx, by), k in second.items():
            result[max(ax, bx), max(ay, by)] += g * k
    return {point: value for point, value in result.items() if value != 0}


def mixed_difference(cells):
    """Скачки из высот ячеек единичной сетки с нулевым фоном."""
    nodes = {
        (i + dx, j + dy) for i, j in cells for dx in (0, 1) for dy in (0, 1)
    }
    result = {}
    for i, j in nodes:
        row_change = cells.get((i, j), 0) - cells.get((i - 1, j), 0)
        previous_row_change = cells.get((i, j - 1), 0) - cells.get((i - 1, j - 1), 0)
        value = row_change - previous_row_change
        if value:
            result[i, j] = value
    return result


def check_grid():
    r = {(x, y): 1 for x in range(3) for y in range(1, 3)}
    s = {(x, y): 1 for x in range(1, 4) for y in range(2)}
    result = join_product(mixed_difference(r), mixed_difference(s))
    assert result == {(1, 1): 1, (3, 1): -1, (1, 2): -1, (3, 2): 1}
    cases = [
        (r, s),
        (r, r),
        (r, {(3, 1): 2}),  # Общая сторона, общей двумерной ячейки нет.
        (r, {}),
        ({(-1, 0): 2, (0, 0): -3, (0, 1): 4}, {(-1, 0): -2, (0, 0): 5}),
    ]
    for first, second in cases:
        cells = {p: first[p] * second[p] for p in first.keys() & second.keys()}
        from_corners = join_product(mixed_difference(first), mixed_difference(second))
        assert from_corners == mixed_difference(cells)


def check_triangles():
    v = sp.ImmutableMatrix
    s, t = sp.symbols("s t")
    axes = v([s, t])
    a, b, c, d, p = map(v, [(0, 0), (2, 0), (2, 2), (0, 2), (1, 1)])
    first, second = [a, b, c], [a, b, d]
    bottom, right, left = [a, b, p], [b, c, p], [d, a, p]
    original_sum = vertex_data([(1, first), (1, second)], axes)
    by_height = vertex_data([(2, bottom), (1, right), (1, left)], axes)
    common = vertex_data([(1, bottom)], axes)
    union = vertex_data([(1, bottom), (1, right), (1, left)], axes)
    assert p not in original_sum and p not in by_height
    amplitude = 2 / (t**2 - s**2)
    assert sp.cancel(common[p] - amplitude) == 0
    assert sp.cancel(union[p] + amplitude) == 0
    for point in (a, b, c, d, p):
        total = original_sum.get(point, 0)
        assert sp.cancel(total - by_height.get(point, 0)) == 0
        assert sp.cancel(total - union.get(point, 0) - common.get(point, 0)) == 0


def check_parcel_coverage():
    v = sp.ImmutableMatrix
    axes = v(sp.symbols("s t"))

    def quadrilateral(points, height=1):
        a, b, c, d = map(v, points)
        return [(height, [a, b, c]), (height, [a, c, d])]

    village = quadrilateral([(0, 0), (60, 0), (60, 50), (0, 50)], height=-1)
    road = quadrilateral([(0, 0), (60, 0), (60, 10), (0, 10)])
    west = quadrilateral([(0, 10), (30, 10), (30, 50), (0, 50)])
    east = quadrilateral([(30, 10), (60, 10), (60, 50), (30, 50)])
    base = village + road + west
    assert vertex_data(base + east, axes) == {}

    z1, z2, z3 = sp.symbols("z1 z2 z3")
    labelled = [(weight, vertices) for weight, parcel in [(z1, west), (z2, east), (z3, road)]
                for _, vertices in parcel]
    amplitudes = vertex_data(labelled, axes)
    s, t = axes
    assert sp.cancel(amplitudes[v([30, 10])] - (z2 - z1) / (s*t)) == 0
    weighted_area = sum(value * axes.dot(point)**2 for point, value in amplitudes.items()) / 2
    assert sp.cancel(weighted_area - (1200*z1 + 1200*z2 + 600*z3)) == 0

    shifted_east = quadrilateral([(28, 10), (60, 10), (60, 50), (32, 50)])
    residual = vertex_data(base + shifted_east, axes)
    overlap = list(map(v, [(28, 10), (30, 10), (30, 30)]))
    gap = list(map(v, [(30, 30), (32, 50), (30, 50)]))
    assert residual and residual == vertex_data([(1, overlap), (-1, gap)], axes)
    for a, b, c in [overlap, gap]:
        assert abs(sp.Matrix.hstack(b - a, c - a).det()) / 2 == 20


def check_jumps():
    f0, f1, h0, h1 = sp.symbols("f0 f1 h0 h1")
    change = (f1 + f0) * (h1 - h0) / 2 + (h1 + h0) * (f1 - f0) / 2
    assert sp.expand(change - (f1 * h1 - f0 * h0)) == 0


if __name__ == "__main__":
    check_triangles()
    check_grid()
    check_parcel_coverage()
    check_jumps()
    print("Проверены амплитуды треугольников, разбиение посёлка, произведение на сетке и правило для скачков.")
