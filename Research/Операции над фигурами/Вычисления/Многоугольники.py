"""Полные плоские амплитуды: углы против независимого расчёта на отрезках."""

from collections import defaultdict
from fractions import Fraction as Q
from random import Random


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def move(p, v, t):
    return tuple(x + t * y for x, y in zip(p, v))


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def edges(figure):
    for weight, points in figure:
        for a, b in zip(points, points[1:] + points[:1]):
            if a != b:
                yield a, b, weight


def compact(data):
    return {key: value for key, value in data.items() if value}


def edge_terms(terms, a, b, weight):
    dx, dy = sub(b, a)
    if dy:
        k = Q(dx, dy)
        terms[a, k] -= weight
        terms[b, k] += weight


def amplitudes(figure):
    terms = defaultdict(int)
    for a, b, w in edges(figure):
        edge_terms(terms, a, b, w)
    return compact(terms)


def wedges_product(f, g):
    out = defaultdict(int)
    for (p, k), a in f.items():
        for (q, l), b in g.items():
            start = max(p[1], q[1])
            x = p[0] + k * (start - p[1])
            y = q[0] + l * (start - q[1])
            (right, first), (left, last) = sorted([(x, k), (y, l)], reverse=True)
            out[(right, start), first] += a * b
            if last > first:
                dt = Q(right - left, last - first)
                node = (right + first * dt, start + dt)
                out[node, first] -= a * b
                out[node, last] += a * b
    return compact(out)


def height(figure, p):
    """Индекс ориентированного контура лучевым тестом в точке вне границы."""
    value = 0
    for a, b, w in edges(figure):
        side = cross(sub(b, a), sub(p, a))
        if a[1] <= p[1] < b[1] and side > 0:
            value += w
        if b[1] <= p[1] < a[1] and side < 0:
            value -= w
    return value


def split_segments(segments):
    pieces = set()
    for a, b in segments:
        v = sub(b, a)
        axis = 0 if v[0] else 1
        cuts = {Q(0), Q(1)}
        for c, d in segments:
            w = sub(d, c)
            det = cross(v, w)
            delta = sub(c, a)
            if det:
                t = Q(cross(delta, w), det)
                s = Q(cross(delta, v), det)
                if 0 <= t <= 1 and 0 <= s <= 1:
                    cuts.add(t)
            elif cross(delta, v) == 0:
                for p in (c, d):
                    t = Q(p[axis] - a[axis], v[axis])
                    if 0 < t < 1:
                        cuts.add(t)
        points = [move(a, v, t) for t in sorted(cuts)]
        for p, q in zip(points, points[1:]):
            pieces.add(tuple(sorted((p, q))))
    return pieces


def traces(f, g):
    """Ограничиваем пробный шаг ближайшей чужой несущей прямой."""
    segments = [(a, b) for a, b, w in edges(f + g)]
    for p, q in split_segments(segments):
        v = sub(q, p)
        normal = (-v[1], v[0])
        mid = move(p, v, Q(1, 2))
        distances = [Q(1)]
        for a, b in segments:
            w = sub(b, a)
            numer = cross(sub(a, mid), w)
            denom = cross(normal, w)
            if numer and denom:
                distances.append(abs(Q(numer, denom)))
        eps = min(distances) / 2
        left = move(mid, normal, eps)
        right = move(mid, normal, -eps)
        yield p, q, height(f, left), height(f, right), height(g, left), height(g, right)


def boundary_product(f, g):
    terms = defaultdict(int)
    for p, q, fl, fr, gl, gr in traces(f, g):
        jump = Q((gl + gr) * (fl - fr) + (fl + fr) * (gl - gr), 2)
        assert jump == fl * gl - fr * gr
        edge_terms(terms, p, q, jump)
    return compact(terms)


def transformed_boundary(f, phi):
    terms = defaultdict(int)
    for p, q, fl, fr, _, _ in traces(f, []):
        edge_terms(terms, p, q, phi(fl) - phi(fr))
    return compact(terms)


def section(data, s):
    line = defaultdict(int)
    for (p, k), a in data.items():
        if p[1] <= s:
            line[p[0] + k * (s - p[1])] += a
    return compact(line)


def cut(data, s):
    result = defaultdict(int)
    for (p, k), a in data.items():
        if p[1] < s:
            result[p, k] += a
            result[(p[0] + k * (s - p[1]), s), k] -= a
    return compact(result)


def triangle(rng):
    while True:
        pts = [(rng.randint(-4, 4), rng.randint(-4, 4)) for i in range(3)]
        turn = cross(sub(pts[1], pts[0]), sub(pts[2], pts[0]))
        if turn:
            return [(rng.choice([-2, -1, 1, 3]), pts if turn > 0 else pts[::-1])]


def run():
    tri = [(1, [(0, 0), (5, 0), (0, 5)])]
    data = amplitudes(tri)
    assert section(data, 2) == {0: 1, 3: -1}
    assert section(data, 0) == {0: 1, 5: -1}
    assert section(data, 5) == {}
    trapezoid = [(1, [(0, 0), (5, 0), (3, 2), (0, 2)])]
    assert cut(data, 2) == amplitudes(trapezoid)
    box = [(1, [(0, 0), (4, 0), (4, 4), (0, 4)])]
    hole = box + [(-1, [(1, 1), (3, 1), (3, 3), (1, 3)]), (2, [(5, 0), (7, 0), (5, 2)])]
    star = [(1, [(0, 5), (-3, -4), (5, 1), (-5, 1), (3, -4)])]
    if height(star, (0, 0)) < 0:
        star = [(1, star[0][1][::-1])]
    assert height(star, (0, 0)) == 2
    raw = amplitudes(star)
    square = wedges_product(raw, raw)
    level = compact(
        {k: Q(square.get(k, 0) - raw.get(k, 0), 2) for k in raw.keys() | square.keys()}
    )
    assert level == transformed_boundary(star, lambda h: int(h >= 2))
    assert len({p for p, k in level} - {p for p, k in raw}) == 5
    cases = [
        (tri, tri),
        (tri, box),
        (star, star),
        (hole, tri),
        (box, [(1, [(4, 0), (5, 0), (5, 4), (4, 4)])]),
        (tri, [(1, [(0, 5), (2, 6), (0, 7)])]),
    ]
    rng = Random(413)
    cases.extend((triangle(rng), triangle(rng)) for _ in range(60))
    for f, g in cases:
        fa, ga = amplitudes(f), amplitudes(g)
        assert wedges_product(fa, ga) == boundary_product(f, g)
        for data in [fa, ga]:
            by_line = defaultdict(int)
            by_level = defaultdict(int)
            for (p, k), a in data.items():
                by_line[k, p[0] - k * p[1]] += a
                by_level[p[1]] += a
            assert not compact(by_line) and not compact(by_level)
        for _ in range(4):
            p = (Q(rng.randrange(-50, 51), 13), Q(rng.randrange(-50, 51), 17))
            if any(cross(sub(b, a), sub(p, a)) == 0 for a, b, _ in edges(f + g)):
                continue
            assert sum(v for x, v in section(fa, p[1]).items() if x <= p[0]) == height(
                f, p
            )
    print(
        f"Произведение: совпали полные списки для {len(cases)} пар. Срезы, отсечение и пять новых вершин звезды: OK."
    )


if __name__ == "__main__":
    run()
