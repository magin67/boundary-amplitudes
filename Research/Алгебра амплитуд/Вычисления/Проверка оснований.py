"""Символьные примеры к плану серии. Запуск с Python 3 и SymPy."""

from itertools import product
from math import factorial
from sympy import Matrix, Rational, S, cancel, exp, integrate, prod, symbols


def vertex_coefficients(points, scale):
    """Координаты амплитуд ориентированного треугольника в базисе e1 ∧ e2."""
    a, b, c = map(Matrix, points)
    area_element = Matrix.hstack(b - a, c - a).det()
    levels = [scale.dot(Matrix(p)) for p in points]
    return {
        p: area_element / prod(levels[j] - level for j in range(3) if j != i)
        for i, (p, level) in enumerate(zip(points, levels))
    }


def triangle_sum(triangles, scale):
    result = {}
    for weight, points in triangles:
        for p, value in vertex_coefficients(points, scale).items():
            result[p] = result.get(p, 0) + weight * value
    return {p: cancel(value) for p, value in result.items()}


def check_square():
    a, b, c, d = (0, 0), (1, 0), (1, 1), (0, 1)
    s, t = symbols("s t")
    scale = Matrix([s, t])
    left = triangle_sum([(1, (a, b, c)), (1, (a, c, d))], scale)
    right = triangle_sum([(1, (a, b, d)), (1, (b, c, d))], scale)
    assert left == right
    assert left[a] == 1 / (s * t)
    first = triangle_sum([(2, (a, b, c))], scale)
    second = triangle_sum([(1, (a, b, d)), (1, (a, c, d))], scale)
    for p, value in zip([a, b, c, d], [Rational(2, 3), -1, Rational(1, 3), 0]):
        for figure in [first, second]:
            assert figure.get(p, S.Zero).subs({s: 1, t: 2}) == value
    assert first[a].subs({s: 1, t: 3}) == Rational(1, 2)
    assert second[a].subs({s: 1, t: 3}) == Rational(5, 12)


def check_standard_simplex(k):
    # На стандартном симплексе берём шкалу с уровнями 0,...,k.
    # В барицентрических координатах переходим к накопленным суммам:
    # область 0 <= y_k <= ... <= y_1 <= 1, шкала равна сумме y_j.
    # Симметрия интегранта разбивает единичный куб на k! равных вкладов.
    x, z, w = symbols("x z w", positive=True)
    integral = integrate(exp(-z * x), (x, 0, 1)) ** k / factorial(k)
    weights = [
        S.One / prod(j - i for j in range(k + 1) if j != i)
        for i in range(k + 1)
    ]
    polynomial = sum(weight * w**i for i, weight in enumerate(weights))
    assert cancel(integral * z**k - polynomial.subs(w, exp(-z))) == 0
    for degree in range(k + 1):
        moment = sum(weight * i**degree for i, weight in enumerate(weights))
        assert moment == (-1)**k * int(degree == k)


def check_tetrahedron_boundary():
    # Грани abd, adc, bcd выражаем в циклическом базисе бивекторов
    # через три двумерные проекции. Сравниваем с прямым обходом края abc.
    points = [Matrix(p) for p in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    ell = Matrix(symbols("s t r"))
    surface = [Matrix.zeros(3, 1) for p in points]
    for face in [(0, 1, 3), (0, 3, 2), (1, 2, 3)]:
        a, b, c = [points[i] for i in face]
        bivector = (b - a).cross(c - a)
        for i in face:
            denominator = prod(ell.dot(points[j] - points[i]) for j in face if i != j)
            surface[i] += bivector / denominator
    edge = [Matrix.zeros(3, 1) for p in points]
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        u = points[j] - points[i]
        edge[i] += u / ell.dot(u)
        edge[j] -= u / ell.dot(u)
    for bivector, vector in zip(surface, edge):
        assert (ell.cross(bivector) - vector).applyfunc(cancel) == Matrix.zeros(3, 1)


def check_coincident_vertices():
    # Две плоскости треугольников, общая вспомогательная точка на H: x+y=0.
    x, y, z = Matrix.eye(3).columnspace()
    alpha, beta, gamma = symbols("alpha beta gamma")
    ell = Matrix([alpha, beta, gamma])
    rho = x + y
    origin = Matrix.zeros(3, 1)
    for axis, level in [(x, alpha), (y, beta)]:
        vertices = [-2 * axis, -axis, -3 * axis + z]
        contributions = []
        for i, p in enumerate(vertices):
            lifted = [p]
            for offset in (1, 2):
                ray = vertices[(i + offset) % 3] - p
                lifted.append(p - rho.dot(p) * ray / rho.dot(ray))
            if origin in lifted:
                numerator = (lifted[1] - p).cross(lifted[2] - p)
                denominator = prod(ell.dot(q) for q in lifted if q != origin)
                contributions.append((numerator / denominator).applyfunc(cancel))
        expected = axis.cross(z) / (level * gamma)
        assert contributions == [-expected, expected]


def check_cube():
    # Сравниваем интеграл-произведение, 12 треугольников и обходы рёбер.
    ell = Matrix([1, 2, 3])
    vertices = list(product((0, 1), repeat=3))
    for removed in [set(), {(0, 0)}, {(0, 0), (1, 0)}, {(0, 0), (0, 1)}]:
        surface = {p: Matrix.zeros(3, 1) for p in vertices}
        rim = {p: Matrix.zeros(3, 1) for p in vertices}
        for axis, side in product(range(3), (0, 1)):
            if (axis, side) in removed:
                continue
            face = []
            for j, k in [(0, 0), (1, 0), (1, 1), (0, 1)]:
                point = [side] * 3
                point[(axis + 1) % 3] = j
                point[(axis + 2) % 3] = k
                face.append(tuple(point))
            if side == 0:
                face.reverse()
            for b, c in [(face[1], face[2]), (face[2], face[3])]:
                triangle = [face[0], b, c]
                a = Matrix(face[0])
                area = (Matrix(b) - a).cross(Matrix(c) - a)
                for p in triangle:
                    surface[p] += area / prod(ell.dot(Matrix(q) - Matrix(p))
                                              for q in triangle if q != p)
            for p, q in zip(face, face[1:] + face[:1]):
                ray = Matrix(q) - Matrix(p)
                rim[p] += ray / ell.dot(ray)
                rim[q] -= ray / ell.dot(ray)
        for p in vertices:
            coefficient = Rational((-1)**sum(p), 6)
            missing = Matrix([ell[i] if (i, p[i]) in removed else 0 for i in range(3)])
            assert surface[p] == coefficient * (missing - ell)
            assert rim[p] == ell.cross(surface[p])


def check_cone_and_affine_map():
    a, b, c = (0, 0), (1, 0), (0, 1)
    s, t = symbols("s t")
    ell = Matrix([s, t])
    original = vertex_coefficients([a, b, c], ell)
    ray = Matrix(c) - Matrix(b)
    for p, line_value in [(b, ray / ell.dot(ray)), (c, -ray / ell.dot(ray))]:
        radial = Matrix(p) - Matrix(a)
        cone_value = -Matrix.hstack(radial / ell.dot(radial), line_value).det()
        assert cancel(original[p] - cone_value) == 0
    q, r, h = (3, 0), (0, Rational(3, 2)), (-1, 2)
    restored = triangle_sum([(1, (a, q, r)), (1, (b, h, q)), (1, (c, r, h))], ell)
    assert all(cancel(restored[p] - original.get(p, 0)) == 0 for p in restored)
    shift = Matrix([3, -2])
    for linear in [Matrix([[1, 1], [0, 1]]), Matrix([[-1, 0], [0, 1]])]:
        image = [tuple(linear * Matrix(p) + shift) for p in (a, b, c)]
        transformed = vertex_coefficients(image, ell)
        pulled_back = vertex_coefficients([a, b, c], linear.T * ell)
        for p, new in zip((a, b, c), image):
            assert cancel(transformed[new] - linear.det() * pulled_back[p]) == 0


def check_closed_areas():
    # Квадрат с диагональю при двух способах замыкания и самопересечение.
    a, b, c, d = (0, 0), (2, 2), (0, 2), (2, 0)
    ell = Matrix([1, 2])
    for walk, expected in [([a, b, c, a, d, b, a], 4),
                           ([a, b, c, a, d, b, c, a], 6),
                           ([a, b, c, d, a], 0)]:
        amplitudes = {p: Matrix.zeros(2, 1) for p in walk}
        oriented_area = 0
        for p, q in zip(walk, walk[1:]):
            ray = Matrix(q) - Matrix(p)
            amplitudes[p] += ray / ell.dot(ray)
            amplitudes[q] -= ray / ell.dot(ray)
            oriented_area += Matrix.hstack(Matrix(p), Matrix(q)).det() / 2
        moment = -sum(ell.dot(Matrix(p)) * Matrix.hstack(Matrix(p), value).det()
                      for p, value in amplitudes.items()) / 2
        assert all(ell.dot(value) == 0 for value in amplitudes.values())
        assert oriented_area == moment == expected


if __name__ == "__main__":
    check_square()
    for dimension in range(1, 6):
        check_standard_simplex(dimension)
    check_tetrahedron_boundary()
    check_coincident_vertices()
    check_cube()
    check_cone_and_affine_map()
    check_closed_areas()
    print("Проверены симплексы 1–5, разбиения, восстановление, границы, площади и преобразования.")
