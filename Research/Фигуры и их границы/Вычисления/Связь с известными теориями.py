"""Шесть вершин: ранг комплексной записи и независимая проверка моментов."""

from itertools import combinations

import sympy as sp


def triangle_column(indices, vertices):
    """Действительные и мнимые части амплитуд в шести адресах."""
    values = [sp.S.Zero] * len(vertices)

    def characteristic(edge):
        return sp.simplify(sp.expand_complex(edge / sp.conjugate(edge)))

    for j, index in enumerate(indices):
        point = vertices[index]
        incoming = point - vertices[indices[j - 1]]
        outgoing = vertices[indices[(j + 1) % 3]] - point
        values[index] = (characteristic(outgoing) - characteristic(incoming)) / 2
    return sp.Matrix([sp.re(z) for z in values] + [sp.im(z) for z in values])


def radial_moment(polygon):
    """Интеграл x²+y² по треугольникам с общей вершиной в центре."""
    r, s = sp.symbols("r s", real=True)
    total = 0
    for j, start in enumerate(polygon):
        end = polygon[(j + 1) % len(polygon)]
        u = sp.Matrix(start.as_real_imag())
        v = sp.Matrix(end.as_real_imag())
        point = r * u + s * v
        jacobian = abs(sp.det(sp.Matrix.hstack(u, v)))
        total += jacobian * sp.integrate(point.dot(point), (s, 0, 1-r), (r, 0, 1))
    return sp.simplify(total)


if __name__ == "__main__":
    vertices = [sp.cos(k*sp.pi/3) + sp.I*sp.sin(k*sp.pi/3) for k in range(6)]
    basis = [(0, i, j) for i, j in combinations(range(1, 6), 2)]
    matrix = sp.Matrix.hstack(*(triangle_column(indices, vertices) for indices in basis))
    assert matrix.shape == (12, 10) and matrix.rank() == 7

    # Веер из первой вершины разбивает шестиугольник на четыре треугольника.
    hexagon = sum((triangle_column((0, i, i+1), vertices) for i in range(1, 5)), sp.zeros(12, 1))
    pair = triangle_column((0, 2, 4), vertices) + triangle_column((1, 3, 5), vertices)
    assert (hexagon - pair).applyfunc(sp.simplify) == sp.zeros(12, 1)

    h = radial_moment(vertices)
    t = radial_moment(vertices[::2]) + radial_moment(vertices[1::2])
    assert sp.simplify(h - 5*sp.sqrt(3)/8) == 0
    assert sp.simplify(t - 3*sp.sqrt(3)/8) == 0
    print("Ранг 7, размерность ядра 3. Радиальные моменты:", h, t)
