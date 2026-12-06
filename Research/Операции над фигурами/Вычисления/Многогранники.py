"""Точные функциональные тождества. Нужен SymPy."""

from collections import defaultdict
from itertools import combinations, product
import sympy as sp

a, b, c = sp.symbols("alpha beta gamma")
XI = (a, b, c)
ZERO = (0, 0, 0)
TETRA = (ZERO, (1, 0, 0), (0, 1, 0), (0, 0, 1))


def delta(p, q):
    return sp.Matrix(p) - sp.Matrix(q)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def simplex(points, xi):
    result = {}
    for p in points:
        rays = [delta(q, p) for q in points if q != p]
        det = sp.Matrix.hstack(*rays).det()
        result[p] = abs(det) / sp.prod(dot(u, xi) for u in rays)
    return result


def clean(data):
    return {p: w for p, raw in data.items() if (w := sp.cancel(raw)) != 0}


def same(first, second):
    assert not clean(
        {p: first.get(p, 0) - second.get(p, 0) for p in first.keys() | second.keys()}
    )


def pole_directions(value, xi):
    """Направления из сокращённой дроби. Локальная конусная допустимость предполагается."""
    denominator = sp.cancel(value).as_numer_denom()[1]
    for factor, multiplicity in sp.factor_list(denominator, *xi)[1]:
        linear = sp.Poly(factor, *xi)
        if multiplicity != 1 or linear.total_degree() != 1 or linear.TC() != 0:
            raise ValueError(
                f"Ожидался простой однородный линейный множитель: {factor}^{multiplicity}"
            )
        vector = tuple(linear.coeff_monomial(x) for x in xi)
        scale = next(v for v in vector if v)
        yield tuple(v / scale for v in vector)


def horizontal(data, points=None, s=None, cut=False, *, xi=XI):
    """Разложение по последнему параметру. Горизонтальные рёбра остаются в остатках."""
    # В первой редакции между данными и уровнем передавался список вершин.
    if s is None:
        s = points
    result = defaultdict(int)
    gamma = xi[-1]
    for p, val in data.items():
        if p[-1] > s or (cut and p[-1] == s):
            continue
        rebuilt = 0
        for u in pole_directions(val, xi):
            if not u[-1]:
                continue
            k = tuple(v / u[-1] for v in u[:-1])
            tangent = dot(k, xi[:-1])
            den = gamma + tangent
            residue = sp.cancel((den * val)).subs(gamma, -tangent)
            residue = sp.cancel(residue)
            rebuilt += residue / den
            address = tuple(x + v * (s - p[-1]) for x, v in zip(p[:-1], k))
            if cut:
                result[p] += residue / den
                result[(*address, s)] -= residue / den
            else:
                result[address] += residue
        assert sp.cancel(rebuilt - val) == 0
    return clean(result)


def polygon_amplitudes(points):
    """Разбиваем выпуклый многоугольник на треугольники веером."""
    from sympy.geometry import Point, convex_hull

    hull = convex_hull(*[Point(*p) for p in points])
    if not isinstance(hull, sp.Polygon):
        return {}
    vertices = [tuple(p) for p in hull.vertices]
    result = defaultdict(int)
    for i in range(1, len(vertices) - 1):
        for p, w in simplex(
            [vertices[0], vertices[i], vertices[i + 1]], (a, b)
        ).items():
            result[p] += w
    return clean(result)


def simplex_section(points, s):
    result = set()
    for p, q in combinations(points, 2):
        if p[2] > q[2]:
            p, q = q, p
        if p[2] < s < q[2]:
            frac = sp.Rational(s - p[2], q[2] - p[2])
            result.add(tuple(p[j] + frac * (q[j] - p[j]) for j in (0, 1)))
    return polygon_amplitudes(result) if len(result) >= 3 else {}


def line_balance(data, points=None, *, xi=XI):
    """Ненулевые суммы остатков по аффинным прямым для локально допустимых данных."""
    # points сохраняет прежний интерфейс. Все направления извлекаются из дробей.
    groups = defaultdict(int)
    for p, w in data.items():
        for u in pole_directions(w, xi):
            j = next(i for i, v in enumerate(u) if v)
            den = dot(xi, u)
            residue = sp.cancel(den * w).subs(xi[j], xi[j] - den)
            base = tuple(x - p[j] * v for x, v in zip(p, u))
            groups[u, base] += residue
    return clean(groups)


def verify():
    data = simplex(TETRA, XI)
    cube = {p: (-1) ** sum(p) / (a * b * c) for p in product((0, 1), repeat=3)}
    for amps in [data, cube]:
        assert not line_balance(amps)
        damaged = dict(amps)
        del damaged[ZERO]
        assert line_balance(damaged)
    assert sp.limit(c * data[ZERO], c, sp.oo) == 1 / (a * b)
    bottom = simplex([(0, 0), (1, 0), (0, 1)], (a, b))
    same(
        {p[:2]: sp.limit(c * w, c, sp.oo) for p, w in data.items() if p[2] == 0}, bottom
    )
    s = sp.Rational(2, 5)
    same(
        horizontal(cube, s),
        {p[:2]: w * c for p, w in cube.items() if p[2] == 0},
    )
    same(horizontal(cube, 1), {})
    small_cube = {
        p: (-1) ** sum(int(x != 0) for x in p) / (a * b * c)
        for p in product((0, 1), (0, 1), (0, s))
    }
    same(horizontal(cube, s=s, cut=True), small_cube)
    for points in [TETRA, ((1, -1, 0), (4, 1, 1), (0, 3, 3), (-1, 1, 5))]:
        original = simplex(points, XI)
        levels = sorted({p[2] for p in points})
        for lo, hi in zip(levels, levels[1:]):
            middle = sp.Rational(lo + hi, 2)
            same(horizontal(original, middle), simplex_section(points, middle))
    cap = [(0, 0, s), (1 - s, 0, s), (0, 1 - s, s), (0, 0, 1)]
    removed = simplex(cap, XI)
    truncated = {
        p: data.get(p, 0) - removed.get(p, 0) for p in data.keys() | removed.keys()
    }
    same(horizontal(data, s=s, cut=True), truncated)

    # Тот же усечённый тетраэдр через Лейбница. w=e_z убирает вертикальные грани.
    # Направленный поток через наклонную грань равен минус мере её xy-проекции.
    # На исходном основании B=+1, на новой крышке B=-1.
    facet_sum = defaultdict(int)
    for p, w in bottom.items():
        facet_sum[(*p, 0)] += w / c
    top = polygon_amplitudes([p[:2] for p in cap[:3]])
    for p, w in top.items():
        facet_sum[(*p, s)] -= w / c
    slope = polygon_amplitudes([(1, 0), (0, 1), (0, 1 - s), (1 - s, 0)])
    for p, w in slope.items():
        restricted = w.subs({a: a - c, b: b - c}, simultaneous=True)
        facet_sum[(*p, 1 - sum(p))] -= restricted / c
    same(facet_sum, truncated)
    cone = sp.Matrix([[1, 0, 0], [0, 1, 0], [1, 1, 1]])
    direct = abs(cone.det()) / sp.prod(dot(u, XI) for u in cone.columnspace())
    assert sp.cancel(direct - 1 / (c * (a + c) * (b + c))) == 0

    # Площади и моменты треугольника сверяются с обычным двойным интегралом.
    xy = [(0, 0), (5, 0), (0, 5)]
    values = simplex(xy, (a, b))
    x, y = sp.symbols("x y")
    for m in range(3):
        moment = (
            sum(w * dot(p, (a, b)) ** (m + 2) for p, w in values.items())
            * sp.factorial(m)
            / sp.factorial(m + 2)
        )
        direct = sp.integrate((a * x + b * y) ** m, (x, 0, 5 - y), (y, 0, 5))
        assert sp.cancel(moment - direct) == 0
    for m in range(3):
        moment = (
            -sum(w * dot(p, XI) ** (m + 3) for p, w in data.items())
            * sp.factorial(m)
            / sp.factorial(m + 3)
        )
        z = sp.Symbol("z")
        direct = sp.integrate(
            (a * x + b * y + c * z) ** m, (z, 0, 1 - x - y), (y, 0, 1 - x), (x, 0, 1)
        )
        assert sp.cancel(moment - direct) == 0
    # Накопленная площадь при уровнях внутри и вне диапазона.
    for level in (-1, 0, 2, 5, 7, 10, 12):
        weighted = sum(
            w.subs({a: 1, b: 2}) * max(0, level - p[0] - 2 * p[1]) ** 2 / 2
            for p, w in values.items()
        )
        if level <= 0:
            direct = sp.Integer(0)
        elif level <= 5:
            direct = sp.Rational(level**2, 4)
        elif level < 10:
            direct = sp.Rational(25, 2) - sp.Rational((10 - level) ** 2, 4)
        else:
            direct = sp.Rational(25, 2)
        assert weighted == direct
    # Аффинная ковариантность, включая обращение ориентации и сдвиг.
    M = sp.Matrix([[-2, 1, 0], [0, 1, 1], [0, 0, 3]])
    shift = sp.Matrix([3, -2, 1])
    moved = {p: tuple(M * sp.Matrix(p) + shift) for p in TETRA}
    same(
        simplex(list(moved.values()), XI),
        {
            moved[p]: abs(M.det()) * w
            for p, w in simplex(TETRA, M.T * sp.Matrix(XI)).items()
        },
    )
    print(
        "Куб, два тетраэдра, полные амплитуды срезов и отсечений, остатки, грани, моменты и аффинный образ: OK."
    )


if __name__ == "__main__":
    verify()
