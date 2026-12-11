"""Сравнение срезов покрытия. Python 3.10+, Shapely 2.x. Входные контуры идут против часовой стрелки."""

import platform
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from functools import partial
from itertools import accumulate
from math import gcd
from multiprocessing import get_context
from pathlib import Path
from random import Random
from statistics import median
from sys import argv
from time import perf_counter_ns
from tracemalloc import get_traced_memory, start, stop

import numpy as np
import shapely
from shapely import Point, Polygon, STRtree, union_all


def rectangle(x, y, w, h):
    return [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]


def events(polygons):
    rows = Counter()
    for ring in polygons:
        for (x, y), (xx, yy) in zip(ring, ring[1:] + ring[:1]):
            if y == yy:
                continue
            dx, dy = xx - x, yy - y
            d = gcd(dx, dy) * (1 if dy > 0 else -1)
            u, v = dx // d, dy // d
            B = v * x - u * y
            jump = 1 if dy < 0 else -1
            rows[u, v, B, min(y, yy)] += jump
            rows[u, v, B, max(y, yy)] -= jump
    return {k: n for k, n in rows.items() if n}


def point_query(rows, x, y):
    return sum(g for (u, v, B, t), g in rows.items() if t <= y and B <= v * x - u * y)


def prefix(pairs):
    ordered = sorted(pairs)
    return [t for t, _ in ordered], list(accumulate(g for _, g in ordered))


def at(series, key):
    keys, values = series
    index = bisect_right(keys, key)
    return values[index - 1] if index else 0


def lines(rows):
    channels = defaultdict(list)
    for (u, v, B, t), g in rows.items():
        channels[u, v, B].append((t, g))
    return {key: prefix(pairs) for key, pairs in channels.items()}


def line_query(channels, x, y):
    return sum(
        at(series, y) for (u, v, B), series in channels.items() if B <= v * x - u * y
    )


def direction_index(rows):
    # Дерево Фенвика по B. Узел хранит префиксные суммы по t в своём диапазоне B.
    groups = defaultdict(list)
    for (u, v, B, t), g in rows.items():
        groups[u, v].append((B, t, g))
    index = {}
    for direction, records in groups.items():
        keys = sorted({B for B, _, _ in records})
        nodes = [Counter() for _ in range(len(keys) + 1)]
        for B, t, g in records:
            i = bisect_left(keys, B) + 1
            while i < len(nodes):
                nodes[i][t] += g
                i += i & -i
        index[direction] = keys, [prefix(node.items()) for node in nodes]
    return index


def direction_query(index, x, y):
    height = 0
    for (u, v), (keys, nodes) in index.items():
        i = bisect_right(keys, v * x - u * y)
        while i:
            height += at(nodes[i], y)
            i -= i & -i
    return height


def geometry(polygons):
    return STRtree([Polygon(ring) for ring in polygons])


def geo_query(tree, x, y):
    return len(tree.query(Point(x, y), predicate="within"))


def duration(fn, repeat=5):
    samples = []
    for _ in range(repeat):
        t = perf_counter_ns()
        fn()
        samples.append((perf_counter_ns() - t) / 1000)
    return round(median(samples), 1)


def build_metrics(builder):
    time = duration(builder)
    start()
    obj = builder()
    _, peak = get_traced_memory()
    stop()
    return obj, time, round(peak / 1024, 1)


def compare(name, polygons):
    # Двоичные дроби представимы в double точно. На границах GEOS within
    # использует другое соглашение, поэтому такие точки проверяются отдельно.
    rng = Random(134)
    tree = geometry(polygons)
    points = []
    while len(points) < 256:
        x, y = rng.randrange(0, 3200) / 32, rng.randrange(0, 3200) / 32
        if not len(tree.query(Point(x, y), predicate="touches")):
            points.append((x, y))
    direct = [geo_query(tree, *p) for p in points]

    def native_batch():
        locations = shapely.points(points)
        indices, _ = tree.query(locations, predicate="within")
        return np.bincount(indices, minlength=len(points)).tolist()

    assert native_batch() == direct
    rows = events(polygons)
    balances = Counter()
    levels = Counter()
    for (u, v, B, t), g in rows.items():
        balances[u, v, B] += g
        levels[t] += g
    assert not any(balances.values()) and not any(levels.values())
    channels = lines(rows)
    print(
        name,
        "объекты, вершины, строки, прямые, направления, ненулевые участки",
        len(polygons),
        sum(map(len, polygons)),
        len(rows),
        len(channels),
        len({(u, v) for u, v, _, _ in rows}),
        sum(sum(j != 0 for j in js) for _, js in channels.values()),
    )
    methods = [
        (lambda: geometry(polygons), geo_query),
        (lambda: events(polygons), point_query),
        (lambda: lines(events(polygons)), line_query),
        (lambda: direction_index(events(polygons)), direction_query),
    ]
    for builder, query in methods:
        index, setup, peak = build_metrics(builder)

        def batch(query=query, index=index):
            return [query(index, *p) for p in points]

        assert batch() == direct
        print(
            query.__name__,
            setup,
            peak,
            duration(partial(query, index, *points[0]), 31),
            duration(batch),
        )
    print("STRtree одним пакетным вызовом, мкс", duration(native_batch))


def model_memory(method, polygons):
    # Отдельный свежий процесс на метод. В собственные страницы процесса
    # попадают как объекты Python, так и геометрии, выделенные внутри GEOS.
    def private_kib():
        lines = Path("/proc/self/smaps_rollup").read_text().splitlines()
        return sum(
            int(line.split()[1])
            for line in lines
            if line.startswith(("Private_Clean:", "Private_Dirty:"))
        )

    def build():
        if method == "STRtree":
            tree = geometry(polygons)
            tree.query(Point(50, 50))
            return tree
        rows = events(polygons)
        if method == "точки":
            return rows
        if method == "прямые":
            return lines(rows)
        return direction_index(rows)

    models = [build() for _ in range(8)]
    before = private_kib()
    models.extend(build() for _ in range(128))
    return method, round((private_kib() - before) / 128, 1)


def tile_change(tiles):
    # Удаляем внутреннюю площадку. В этом опыте внутренности площадок дизъюнктны.
    polys = [Polygon(ring) for ring in tiles]
    whole = union_all(polys)
    target = polys[44]
    assert whole.equals(Polygon(rectangle(0, 0, 100, 100)))
    assert whole.difference(target).equals(union_all(polys[:44] + polys[45:]))
    rows = events(tiles)
    removal = events([tiles[44]])
    reference = events(tiles[:44] + tiles[45:])

    def change(sign):
        for key, g in removal.items():
            rows[key] = rows.get(key, 0) + sign * g
            if not rows[key]:
                del rows[key]

    def roundtrip():
        change(-1)
        change(1)

    change(-1)
    assert rows == reference and len(reference) == 8
    change(1)
    print(
        "Сетка: исходное объединение, мкс",
        duration(lambda: union_all(polys)),
        "амплитуды",
        duration(lambda: events(tiles)),
    )
    print(
        "удаление и возврат: геометрия, мкс",
        duration(lambda: whole.difference(target).union(target)),
        "амплитуды",
        duration(roundtrip, 31),
    )
    print(
        "перестроение линейных итогов, мкс",
        duration(lambda: lines(reference)),
        "индекса направлений",
        duration(lambda: direction_index(reference)),
    )


def partial_boundary():
    a = [(0, 0), (2, 0), (6, 4), (0, 4)]
    b = [(3, 1), (8, 1), (8, 3), (5, 3)]
    rows = events([a, b])
    ts, heights = lines(rows)[1, 1, 2]
    assert (ts, heights) == ([0, 1, 3, 4], [-1, 0, -1, 0])
    union = Polygon(a).union(Polygon(b))
    assert union.area == Polygon(a).area + Polygon(b).area == 24
    for y in range(4):
        for x in range(9):
            pt = (x + 0.25, y + 0.5)
            assert point_query(rows, *pt) == int(union.contains(Point(*pt)))
    tri = [(0, 0), (4, 0), (2, 2)]
    record = events([tri])
    # Сравнение частичных дробей с амплитудой конуса в каждой вершине.
    # Три регулярных значения достаточно для этих числителей степени <= 2.
    for z in [0, 2, 3]:
        for i, (x, y) in enumerate(tri):
            prev, nxt = tri[i - 1], tri[(i + 1) % 3]
            dx, dy = prev[0] - x, prev[1] - y
            ex, ey = nxt[0] - x, nxt[1] - y
            cone = Fraction(abs(dx * ey - dy * ex), (dx + z * dy) * (ex + z * ey))
            residues = sum(
                Fraction(g * v, z * v + u)
                for (u, v, B, t), g in record.items()
                if t == y and B == v * x - u * y
            )
            assert cone == residues
    for y in range(-1, 4):
        for x in range(-1, 6):
            assert point_query(record, x, y) == int(0 <= y < 2 and y <= x < 4 - y)
    print("Общая прямая", list(zip(ts, heights)), "площадь", union.area)
    print(
        "две площадки: полигональное объединение, события, итоги (мкс)",
        duration(lambda: Polygon(a).union(Polygon(b))),
        duration(lambda: events([a, b])),
        duration(lambda: lines(events([a, b]))),
    )


if __name__ == "__main__":
    print(
        platform.python_version(),
        "Shapely",
        shapely.__version__,
        "GEOS",
        shapely.geos_version_string,
    )
    tiles = [
        rectangle(x, y, 10, 10) for x in range(0, 100, 10) for y in range(0, 100, 10)
    ]
    tile_change(tiles)
    partial_boundary()
    rng = Random(413)
    separate = [
        rectangle(x, y, 4, 4) for x in range(0, 100, 10) for y in range(0, 100, 10)
    ]
    slanted = [
        [(x, y), (x + 18, y), (x + 28, y + 10), (x + 10, y + 10)]
        for x in range(0, 85, 9)
        for y in range(0, 82, 9)
    ]
    varied = [
        [(x, y), (x + 35, y), (x + rng.randint(-12, 33), y + rng.randint(9, 39))]
        for x, y in [(rng.randrange(65), rng.randrange(65)) for _ in range(100)]
    ]
    print("Построение мкс, пик Python КиБ, один запрос мкс, 256 запросов мкс")
    for name, rings in [
        ("Смежные", tiles),
        ("Раздельные", separate),
        ("Наклонные", slanted),
        ("Пересечения", varied),
    ]:
        compare(name, rings)
    if "--memory" in argv and Path("/proc/self/smaps_rollup").is_file():
        with get_context("spawn").Pool(1, maxtasksperchild=1) as pool:
            measurements = pool.starmap(
                model_memory,
                [(m, varied) for m in ("STRtree", "точки", "прямые", "направления")],
                chunksize=1,
            )
        print(
            "Пересечения: прирост собственных страниц, КиБ на представление",
            measurements,
        )
