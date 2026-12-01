"""Точные проверки к заметке «Моменты фигур». Для запуска нужен Python 3 с SymPy."""

from importlib import import_module

import sympy as sp

vertex_data = import_module("Интегрирование границ").vertex_data
V = sp.ImmutableMatrix


def vertex_moment(data, scale, degree):
    return sp.cancel(sum(value * scale.dot(point)**degree for point, value in data.items()))


def integral_from_vertices(data, scale, degree):
    dimension = len(scale)
    factor = (-1)**dimension * sp.factorial(degree) / sp.factorial(dimension + degree)
    return sp.expand(factor * vertex_moment(data, scale, dimension + degree))


def check_triangle():
    s, t, x, y = sp.symbols("s t x y", real=True)
    scale = V([s, t])
    vertices = [V([0, 0]), V([2, 0]), V([1, 1])]
    data = vertex_data([(1, vertices)], scale)
    assert [vertex_moment(data, scale, j) for j in range(3)] == [0, 0, 2]
    for k in range(4):
        direct = sp.integrate((s*x + t*y)**k, (x, y, 2-y), (y, 0, 1))
        assert sp.expand(integral_from_vertices(data, scale, k) - direct) == 0
    assert integral_from_vertices(data, scale, 1) == s + t/3
    assert integral_from_vertices(data, scale, 2) == (7*s**2 + 4*s*t + t**2).expand()/6
    # Значение вдоль y берём после сокращения дробей в общей сумме.
    assert vertex_moment(data, scale, 4).subs({s: 0, t: 1}) == 2


def check_tetrahedron():
    x, y, z = sp.symbols("x y z", real=True)
    axes = V([1, 2, 3])
    vertices = [V([0, 0, 0]), V([1, 0, 0]), V([0, 1, 0]), V([0, 0, 1])]
    data = vertex_data([(1, vertices)], axes)
    assert [vertex_moment(data, axes, j) for j in range(4)] == [0, 0, 0, -1]
    for k in range(3):
        direct = sp.integrate((x + 2*y + 3*z)**k, (z, 0, 1-x-y), (y, 0, 1-x), (x, 0, 1))
        assert integral_from_vertices(data, axes, k) == direct


def check_signed_intervals():
    a, b, c = V([0]), V([1]), V([2])
    scale = V([1])
    data = vertex_data([(1, [a, b]), (-1, [b, c])], scale)
    assert integral_from_vertices(data, scale, 0) == 0
    assert integral_from_vertices(data, scale, 1) == -1


def check_nonuniform_rods():
    x = sp.Symbol("x", real=True)
    scale = V([1])
    half = sp.Rational(1, 2)
    for distance, inertia in [(1, sp.Rational(121, 6)), (2, sp.Rational(157, 6))]:
        interfaces = [-3, -distance-half, -distance+half, distance-half, distance+half, 3]
        # Базовый материал и две добавки к его плотности на участках вкладышей.
        layers = [(1, [V([-3]), V([3])])]
        for center in (-distance, distance):
            layers.append((1, [V([center-half]), V([center+half])]))
        data = vertex_data(layers, scale)
        assert [data[V([point])] for point in interfaces] == [1, 1, -1, 1, -1, -1]
        # Независимый интеграл по пяти участкам с их фактической плотностью.
        for degree, expected in enumerate([8, 0, inertia]):
            direct = sum(density * sp.integrate(x**degree, (x, left, right))
                         for left, right, density in zip(interfaces, interfaces[1:], [1, 2, 1, 2, 1]))
            assert integral_from_vertices(data, scale, degree) == direct == expected


def check_grid_rectangle():
    s, t = sp.symbols("s t")
    a, b, c, d = sp.symbols("a b c d", real=True)
    corners = {V([a, c]): 1, V([b, c]): -1, V([b, d]): 1, V([a, d]): -1}
    full = {p: g / (s*t) for p, g in corners.items()}
    weighted_area = sum(g * p[0] * p[1] for p, g in corners.items())
    assert sp.factor(integral_from_vertices(full, V([s, t]), 0) - weighted_area) == 0
    assert sp.factor(weighted_area - (b-a)*(d-c)) == 0


def check_regular_polygons():
    for sides in (3, 4, 6, 8):
        angle = 2*sp.pi/sides
        vertices = [V([sp.cos(k*angle), sp.sin(k*angle)]) for k in range(sides)]
        scale = V([1, -sp.I])
        # Вычисление по рёбрам, без формулы через синус внутреннего угла.
        contributions = []
        for j, p in enumerate(vertices):
            u = vertices[j-1] - p
            v = vertices[(j+1) % sides] - p
            area = abs(sp.Matrix.hstack(u, v).det())
            term = area * scale.dot(p)**2 / (scale.dot(u) * scale.dot(v))
            contributions.append(sp.simplify(sp.expand_complex(term)))
        assert all(sp.simplify(term - sp.sin(angle)) == 0 for term in contributions)
        # Независимая площадь по координатам (сумма ориентированных определителей).
        area = sum(sp.Matrix.hstack(p, vertices[(j+1) % sides]).det()
                   for j, p in enumerate(vertices)) / 2
        assert sp.simplify(sum(contributions)/2 - area) == 0


if __name__ == "__main__":
    check_triangle()
    check_tetrahedron()
    check_signed_intervals()
    check_nonuniform_rods()
    check_grid_rectangle()
    check_regular_polygons()
    print("Проверены треугольник, тетраэдр, два неоднородных стержня, прямоугольник, знакопеременная высота и четыре правильных многоугольника.")
