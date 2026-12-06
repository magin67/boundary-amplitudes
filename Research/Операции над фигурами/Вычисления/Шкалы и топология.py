"""Независимые проверки на клетках и их замкнутых гранях. Только стандартная библиотека."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from random import Random


def diff(field, d):
    out = defaultdict(int)
    for p, w in field.items():
        for u in product((0, 1), repeat=d):
            out[tuple(i + j for i, j in zip(p, u))] += (-1) ** sum(u) * w
    return {p: w for p, w in out.items() if w}


def grid():
    rng = Random(1703)
    for d in (1, 2, 3):
        points = list(product(range(3), repeat=d))
        for _ in range(12):
            f = {p: rng.randint(-2, 3) for p in points}
            g = {p: rng.randint(-1, 2) for p in points}
            fa, ga = diff(f, d), diff(g, d)
            res = defaultdict(int)
            for p, w in fa.items():
                for q, v in ga.items():
                    res[tuple(map(max, p, q))] += w * v
            assert {p: w for p, w in res.items() if w} == diff(
                {p: f[p] * g[p] for p in points}, d
            )
            assert (-1) ** d * sum(w * prod(p) for p, w in fa.items()) == sum(
                f.values()
            )
            # Движение на целые и полуцелые шаги. Все длины в числителях удвоены.
            offset = [rng.randint(-3, 4) for i in range(d)]
            by_cells = sum(
                w
                * v
                * prod(
                    max(0, 2 - abs(2 * (x - y) - s)) for x, y, s in zip(p, q, offset)
                )
                for p, w in f.items()
                for q, v in g.items()
            )
            by_vertices = sum(
                w * v * prod(abs(2 * (x - y) - s) for x, y, s in zip(p, q, offset))
                for p, w in fa.items()
                for q, v in ga.items()
            )
            assert 2**d * by_cells == (-1) ** d * by_vertices

    def local(q):
        sw, se, nw, ne = q
        return (
            ne - nw - se + sw,
            Q(sum(q), 4),
            Q(se - sw + ne - nw, 2),
            Q(nw - sw + ne - se, 2),
        )

    for f in product((0, 1), repeat=4):
        for g in product((-1, 2), repeat=4):
            af, mf, xf, yf = local(f)
            ag, mg, xg, yg = local(g)
            assert (
                local([x * y for x, y in zip(f, g)])[0]
                == af * mg + mf * ag + xf * yg + yf * xg
            )
    season1 = [m <= 3 or m >= 11 for m in range(1, 13)]
    season2 = [m >= 2 for m in range(1, 13)]
    assert [i + 1 for i, (f, g) in enumerate(zip(season1, season2)) if f * g] == [
        2,
        3,
        11,
        12,
    ]
    for h in (season1, season2):
        jumps = [x - h[i - 1] for i, x in enumerate(h)]
        assert sum(h) == 12 * h[-1] - sum(i * v for i, v in enumerate(jumps, 1))
    layers = [(0, 5, "синий"), (5, 10, "зелёный"), (3, 7, "жёлтый")]

    def boundaries(active):
        values = [
            next((v for a, b, v in reversed(active) if a <= x < b), None)
            for x in range(-1, 11)
        ]
        return [i for i in range(11) if values[i + 1] != values[i]]

    assert boundaries(layers) == [0, 3, 7, 10] and boundaries(layers[:2]) == [0, 5, 10]
    print(
        "Три размерности: произведения и ковариограммы для 36 знаковых полей, четыре соседние ячейки, сезоны и приоритеты: OK."
    )


def euler(cubes, d):
    """Каждая грань помечена начальной вершиной и свободными координатами."""
    faces = set()
    for p in cubes:
        for from_cell in product((0, 1, 2), repeat=d):
            free = tuple(i for i, tag in enumerate(from_cell) if tag == 2)
            loc = tuple(x + int(tag == 1) for x, tag in zip(p, from_cell))
            faces.add((loc, free))
    return sum((-1) ** len(free) for _, free in faces)


def groups(nodes, edges):
    parent = {v: v for v in nodes}

    def root(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for v, w in edges:
        parent[root(v)] = root(w)
    return len({root(v) for v in parent})


def runs(xs):
    out = []
    for x in sorted(set(xs)):
        if out and x == out[-1][1]:
            out[-1] = (out[-1][0], x + 1)
        else:
            out.append((x, x + 1))
    return out


def slice_graph(cells):
    """Вставлена вершина также в каждый регулярный интервал каждого этажа."""
    vertices = []
    for level in range(7):
        xs = [x for x, y in cells if 2 * y <= level <= 2 * y + 2]
        vertices.extend((level, i, j) for i, j in runs(xs))
    edges = [
        (p, q)
        for p, q in combinations(vertices, 2)
        if q[0] == p[0] + 1 and max(p[1], q[1]) <= min(p[2], q[2])
    ]
    return groups(vertices, edges), len(vertices) - len(edges)


def closed_components(cells):
    return groups(
        cells,
        (
            (p, q)
            for p, q in combinations(cells, 2)
            if max(abs(x - y) for x, y in zip(p, q)) <= 1
        ),
    )


def cavities(cells, d):
    outside = set(product(range(-1, 4), repeat=d)) - cells
    edges = (
        (p, q)
        for p, q in combinations(outside, 2)
        if sum(abs(x - y) for x, y in zip(p, q)) == 1
    )
    return groups(outside, edges) - 1


def topology():
    pixels = list(product(range(3), repeat=2))
    for bits in product((0, 1), repeat=9):
        cells = {p for p, bit in zip(pixels, bits) if bit}
        count = 0
        for x, y in product(range(4), repeat=2):
            q = [(x - i, y - j) in cells for i, j in product((0, 1), repeat=2)]
            if sum(q) == 1:
                count += 1
            if sum(q) == 3:
                count -= 1
            if sum(q) == 2 and q[0] == q[3]:
                count -= 2
        chi = euler(cells, 2)
        components = closed_components(cells)
        assert count == 4 * chi and (components, chi) == slice_graph(cells)
        assert components - cavities(cells, 2) == chi
    cube = set(product(range(3), repeat=3))
    tunnel = {p for p in cube if p[:2] != (1, 1)}
    hollow = cube - {(1, 1, 1)}
    for cells, betti in [(cube, (1, 0, 0)), (tunnel, (1, 1, 0)), (hollow, (1, 0, 1))]:
        slabs = [{(x, y) for x, y, z in cells if z == i} for i in range(3)]
        assert all(closed_components(s) == 1 for s in slabs)
        padded = [set(), *slabs, set()]
        critical = [p | q for p, q in zip(padded, padded[1:])]
        chi = sum(euler(s, 2) for s in critical) - sum(euler(s, 2) for s in slabs)
        assert chi == euler(cells, 3)
        b0, b2 = closed_components(cells), cavities(cells, 3)
        assert (b0, b0 + b2 - chi, b2) == betti
    print(
        "Все 512 масок 3×3: Эйлер, граф срезов и открытое дополнение согласованы. Три объёмные модели: OK."
    )


def critical_tetrahedra():
    """Сверяем слои по открытым симплексам с включением-исключением для замкнутых тел."""
    base = [(0, 0, 0), (2, 0, 0), (0, 2, 0)]
    below = [(0, 0, -1), (2, 0, -1), (0, 2, -1)]
    for common_size, shift in [(1, 0), (2, 0), (3, 0), (1, 4)]:
        common = base[:common_size]
        # Оставшиеся точки лежат на z=-1, их проекции дополняют общую грань.
        lower = common + [below[0]] + below[common_size:]
        upper = [(x + shift, y, -z) for x, y, z in lower]
        shared = set(lower) & set(upper)
        faces = {
            frozenset(face)
            for tetra in [lower, upper]
            for size in range(1, 5)
            for face in combinations(tetra, size)
        }
        body_chi = sum((-1) ** (len(face) - 1) for face in faces)
        assert body_chi == 2 - int(bool(shared))

        for vertical in [(0, 0, 1), (0, 1, 1), (1, 3, 9)]:

            def level(p):
                return sum(x * w for x, w in zip(p, vertical))

            def spans(points, s):
                heights = [level(p) for p in points]
                return bool(heights) and min(heights) <= s <= max(heights)

            def sliced(s):
                value = 0
                for face in faces:
                    heights = [level(p) for p in face]
                    lo, hi = min(heights), max(heights)
                    if lo == hi == s:
                        value += (-1) ** (len(face) - 1)
                    elif lo < s < hi:
                        value += (-1) ** (len(face) - 2)
                # Пересечение слоя с каждым замкнутым симплексом выпукло.
                oracle = (
                    int(spans(lower, s)) + int(spans(upper, s)) - int(spans(shared, s))
                )
                assert value == oracle
                return value

            levels = sorted({level(p) for p in lower + upper})
            mids = [Q(a + b, 2) for a, b in zip(levels, levels[1:])]
            assert sum(map(sliced, levels)) - sum(map(sliced, mids)) == body_chi
            if vertical == (0, 0, 1):
                assert sliced(0) == (2 if shift else 1)
                # Обе точки, либо их общая точка/ребро имеют нулевую площадь.
                if common_size < 3:
                    assert not any(
                        len(face) >= 3 and all(level(p) == 0 for p in face)
                        for face in faces
                    )
    print(
        "Тетраэдры с общей точкой, ребром, гранью и с разнесёнными вершинами, три направления среза: OK."
    )


if __name__ == "__main__":
    grid()
    topology()
    critical_tetrahedra()
