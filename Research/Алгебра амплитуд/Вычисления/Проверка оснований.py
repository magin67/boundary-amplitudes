"""Символьные примеры к плану серии. Запуск с Python 3 и SymPy."""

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


if __name__ == "__main__":
    check_square()
    for dimension in range(1, 6):
        check_standard_simplex(dimension)
    check_tetrahedron_boundary()
    check_coincident_vertices()
    print("Совпадающие вершины, квадрат, симплексы порядков 1–5 и край трёх граней тетраэдра: проверки прошли.")
