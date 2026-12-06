"""Независимые геометрические эталоны для среза, предела грани и правила Лейбница."""

from functools import cache
from itertools import product, combinations

import sympy as sp

from Многогранники import delta, dot, horizontal, line_balance, same, simplex

XI = sp.symbols("alpha beta gamma delta")
# Горизонтальные уровни вершин 0,1,2,3,4. В средних интервалах срез имеет шесть вершин.
SIMPLEX = ((0, 0, 0, 0), (1, 0, 0, 1), (0, 1, 0, 2), (0, 0, 1, 3), (0, 0, 0, 4))


def geometric_section(points, level, xi):
    """Рёбра пересекают плоскость. Две вершины среза соседние в одной 2-грани симплекса."""
    crossing = {}
    for i, j in combinations(range(len(points)), 2):
        p, q = points[i], points[j]
        if (p[-1] - level) * (q[-1] - level) < 0:
            t = sp.Rational(level - p[-1], q[-1] - p[-1])
            crossing[frozenset((i, j))] = tuple(
                x + t * (y - x) for x, y in zip(p[:-1], q[:-1])
            )
    result = {}
    for edge, p in crossing.items():
        rays = [delta(q, p) for other, q in crossing.items() if len(edge & other) == 1]
        assert len(rays) == len(xi)
        result[p] = abs(sp.Matrix.hstack(*rays).det()) / sp.prod(
            dot(xi, v) for v in rays
        )
    return result


def sections_and_poles():
    data = simplex(SIMPLEX, XI)
    for level, count in zip(
        map(sp.Rational, ["-1", "1/2", "3/2", "5/2", "7/2", "5"]), [0, 4, 6, 6, 4, 0]
    ):
        expected = geometric_section(SIMPLEX, level, XI[:-1])
        assert len(expected) == count
        same(horizontal(data, level, xi=XI), expected)

    a, b, c = XI[:3]
    apex = -1 / (c * (a - c) * (b - c))
    assert sp.factor(apex.subs(b, a)) == -1 / (c * (a - c) ** 2)
    assert (
        sp.cancel(sp.limit(apex * (c - a) ** 2, c, a)) == 0
    )  # при независимых a,b полюс простой
    assert sp.limit(apex.subs(b, a) * (c - a) ** 2, c, a) == -1 / a


def facet_limits():
    data = simplex(SIMPLEX, XI)
    t = sp.Symbol("t", positive=True)
    for removed in SIMPLEX:
        face = [p for p in SIMPLEX if p != removed]
        frame = sp.Matrix.hstack(*(delta(p, face[0]) for p in face[1:]))
        normal = frame.T.nullspace()[0]
        if dot(normal, delta(removed, face[0])) < 0:
            normal = -normal
        length = sp.sqrt(dot(normal, normal))
        tangent = sp.Matrix(XI) - normal * dot(XI, normal) / length**2
        for sign in (-1, 1):
            shifted = dict(zip(XI, tangent + t * sign * normal))
            for p in face:
                vectors = [delta(q, p) for q in face if q != p]
                E = sp.Matrix.hstack(*vectors)
                intrinsic = sp.sqrt((E.T * E).det()) / sp.prod(
                    dot(tangent, v) for v in vectors
                )
                limit = sp.limit(t * data[p].subs(shifted, simultaneous=True), t, sp.oo)
                assert sp.cancel(length * limit - sign * intrinsic) == 0
    # Это сечение через вершину, но ни одна фасета локального конуса в нём не лежит.
    p = SIMPLEX[0]
    shifted = dict(zip(XI, (x + t for x in XI)))
    assert sp.limit(t * data[p].subs(shifted, simultaneous=True), t, sp.oo) == 0


def recursive_product(matrix, xi, weights, left, right):
    """В координатах столбцов matrix. Амплитуды нормированы на объём координатной ячейки."""
    d = matrix.cols
    forms = tuple(dot(xi, v) for v in matrix.columnspace())

    @cache
    def coefficient(axes, f, g):
        if not axes:
            return f[0] * g[0]
        total = 0
        for j, i in enumerate(axes):
            rest = axes[:j] + axes[j + 1 :]
            stride = 2 ** (len(axes) - 1 - j)
            minus = [k for k in range(len(f)) if not k & stride]
            df = tuple(f[k + stride] - f[k] for k in minus)
            dg = tuple(g[k + stride] - g[k] for k in minus)
            mf = tuple((f[k + stride] + f[k]) / 2 for k in minus)
            mg = tuple((g[k + stride] + g[k]) / 2 for k in minus)
            total += weights[i] * (
                coefficient(rest, df, mg) + coefficient(rest, mf, dg)
            )
        denominator = sum(weights[i] * forms[i] for i in axes)
        assert denominator != 0
        return sp.cancel(total / denominator)

    return abs(matrix.det()) * coefficient(
        tuple(range(d)), tuple(map(sp.Integer, left)), tuple(map(sp.Integer, right))
    )


def leibniz():
    # В трёх измерениях две грани первой фигуры образуют ребро.
    # Его пересечение с наклонной гранью второй фигуры создаёт новую вершину.
    skew = sp.Matrix([[1, 0, 0], [0, 1, 0], [1, 1, 1]])
    octants = list(product((-1, 1), repeat=3))
    f3 = [int(s[0] == s[1] == 1) for s in octants]
    g3 = [int(s[2] == 1) for s in octants]
    a, b, c = XI[:3]
    for w in [(1, 1, 1), (-1, 2, -3)]:
        answer = recursive_product(skew, (a, b, c), w, f3, g3)
        assert sp.cancel(answer - 1 / (c * (a + c) * (b + c))) == 0
    # Новая вершина при пересечении двух клиньев, два совпадающих скачка,
    # касание по гиперплоскости и произвольная знаковая высота на секторах.
    matrix = sp.Matrix([[1, 1, 0, 0], [0, 2, 1, 0], [1, 0, 1, 1], [0, 0, 0, 2]])
    signs = list(product((-1, 1), repeat=4))
    signed = [(i * 7 % 11) - 5 for i in range(16)]
    cases = [
        (
            [int(a == b == 1) for a, b, c, d in signs],
            [int(c == d == 1) for a, b, c, d in signs],
        ),
        (signed, signed),
        ([int(a == 1) for a, b, c, d in signs], [int(a == -1) for a, b, c, d in signs]),
        (signed, [(i * i % 7) - 2 for i in range(16)]),
    ]
    denominator = sp.prod(dot(XI, v) for v in matrix.columnspace())
    for f, g in cases:
        # Прямое интегрирование на каждом симплициальном ортанте.
        expected = (
            abs(matrix.det())
            * sum(sp.prod(s) * v * w for s, v, w in zip(signs, f, g))
            / denominator
        )
        for weights in [(1, 2, 3, 4), (-2, 1, 3, -1)]:
            answer = recursive_product(matrix, XI, weights, f, g)
            assert sp.cancel(answer - expected) == 0


def compactness():
    assert not line_balance(simplex(SIMPLEX, XI), xi=XI)
    origin = (0,) * 4
    cone = 1 / sp.prod(XI)
    assert len(line_balance({origin: cone}, xi=XI)) == 4
    # Глобальная сумма всех амплитуд нулевая. Параллельные прямые попарно различны.
    assert len(line_balance({origin: cone, (1, 1, 1, 1): -cone}, xi=XI)) == 8
    for d in (1, 2, 3, 4):
        xi = XI[:d]
        box = {p: (-1) ** sum(p) / sp.prod(xi) for p in product((0, 1), repeat=d)}
        assert not line_balance(box, xi=xi)
        del box[(1,) * d]
        assert len(line_balance(box, xi=xi)) == d
    # Два наклонных края пересекаются в одном срезе. Над ним ненулевая полоса.
    a, b = XI[:2]
    band = {(0, 0): 1 / (a * (a + b)), (2, 0): -1 / (a * (b - a))}
    assert not horizontal(band, 1, xi=(a, b))
    assert horizontal(band, 2, xi=(a, b)) and line_balance(band, xi=(a, b))


if __name__ == "__main__":
    sections_and_poles()
    facet_limits()
    leibniz()
    compactness()
    print(
        "Срезы 4-симплекса, пять фасет с обеими ориентациями, рекурсия 4→0 и остатки в размерностях 1–4: OK."
    )
