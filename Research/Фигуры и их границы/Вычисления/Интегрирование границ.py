"""Проверки заметки «Интегрирование границ». Запуск: Python 3 и SymPy."""

from collections import defaultdict
from typing import NamedTuple

import sympy as sp

V = sp.ImmutableMatrix
s, t, u = sp.symbols("s t u", real=True)
eta = sp.Symbol("eta", real=True)


class Segment(NamedTuple):
    start: V
    end: V
    normal: V
    jump: sp.Expr


def canonical(vector):
    """Один представитель обоих направлений прямой."""
    return vector / next(value for value in vector if value != 0)


def directions(fraction, variables):
    denominator = sp.denom(sp.cancel(fraction))
    for factor, power in sp.factor_list(denominator, *variables)[1]:
        assert power == 1 and sp.Poly(factor, *variables).total_degree() == 1
        yield canonical(V([factor.diff(variable) for variable in variables]))


def vertex_data(simplices, variables):
    """Прямой расчёт служит только для подготовки входных данных."""
    result = defaultdict(int)
    for height, vertices in simplices:
        for point in vertices:
            edges = [other - point for other in vertices if other != point]
            volume = abs(sp.Matrix.hstack(*edges).det())
            result[point] += height * volume / sp.prod(variables.dot(e) for e in edges)
    return {p: sp.cancel(value) for p, value in result.items() if sp.cancel(value) != 0}


def edge_intervals(data, variables):
    """Выход: направление, начало, конец, поперечная амплитуда на интервале."""
    lines = defaultdict(list)
    for point, amplitude in data.items():
        for direction in directions(amplitude, variables):
            unit = direction.normalized()
            pole = variables.dot(unit)
            pivot = next(x for x in variables if pole.diff(x) != 0)
            on_plane = -pole.subs(pivot, 0) / pole.diff(pivot)
            residue = sp.cancel((pole * amplitude).cancel().subs(pivot, on_plane))
            foot = point - direction * (point.dot(direction) / direction.dot(direction))
            lines[direction, foot].append((point, residue))

    for (direction, _), events in lines.items():
        events.sort(key=lambda event: event[0].dot(direction))
        current = 0
        for index, (point, increment) in enumerate(events):
            current = sp.cancel(current + increment)
            if current != 0 and index + 1 < len(events):
                yield direction, point, events[index + 1][0], current
        assert current == 0, "После последней точки ребро должно закончиться"


def jumps_in_plane(data):
    variables = V([s, t])
    segments = []
    for direction, p, q, weight in edge_intervals(data, variables):
        normal = V([-direction[1], direction[0]]).normalized()
        jump = sp.simplify(weight.subs(dict(zip(variables, normal))))
        segments.append(Segment(p, q, normal, jump))
    return segments


def face_boundaries(data):
    """Для каждой плоскости получаем границу её поля скачков."""
    variables = V([s, t, u])
    planes = defaultdict(list)
    for direction, p, q, weight in edge_intervals(data, variables):
        unit = direction.normalized()
        for transverse in directions(weight, variables):
            # На функционалах, обнуляющих direction, можно отбросить
            # продольную составляющую transverse.
            normal = canonical(direction.cross(transverse)).normalized()
            across = normal.cross(unit)
            covector = normal + eta * across
            restricted = weight.subs(dict(zip(variables, covector)))
            jump = sp.simplify(sp.cancel(eta * restricted).subs(eta, 0))
            planes[normal, normal.dot(p)].append(Segment(p, q, across, jump))
    return planes


def sum_crossings(point, ray, segments):
    """Сумма от минус бесконечности до point для трансверсального луча."""
    value = 0
    for start, end, normal, jump in segments:
        speed = normal.dot(ray)
        assert speed != 0, "Выберите направление, поперечное рёбрам"
        time = normal.dot(start - point) / speed
        if time > 0:
            continue
        along = (point + time * ray - start).dot(end - start)
        length2 = (end - start).dot(end - start)
        assert along not in (0, length2), "Луч попал в вершину"
        if 0 < along < length2:
            assert time != 0, "Конечная точка лежит на границе"
            value += sp.sign(speed) * jump
    return sp.simplify(value)


def volume_height(point, planes, ray):
    value = 0
    times = set()
    for (normal, offset), boundary in planes.items():
        speed = normal.dot(ray)
        assert speed != 0
        time = (offset - normal.dot(point)) / speed
        if time >= 0:
            assert time != 0, "Выберите точку вне плоскостей граней"
            continue
        assert time not in times, "Луч встретил пересечение двух плоскостей"
        times.add(time)
        hit = point + time * ray
        probe = V([2, 5, 11])  # Проекция задаёт пробный луч в плоскости грани.
        in_plane = probe - normal * probe.dot(normal)
        value += sp.sign(speed) * sum_crossings(hit, in_plane, boundary)
    return sp.simplify(value)


def from_simplices(point, simplices):
    """Независимый ответ по барицентрическим координатам."""
    result = 0
    for height, vertices in simplices:
        base, *others = vertices
        matrix = sp.Matrix.hstack(*(p - base for p in others))
        weights = list(matrix.inv() * (point - base))
        weights.append(1 - sum(weights))
        assert not (min(weights) == 0), "Контрольная точка на границе симплекса"
        if min(weights) > 0:
            result += height
    return result


def check():
    a, b, c, d = map(V, [(0, 0), (2, 0), (2, 2), (0, 2)])
    triangles = [(1, [a, b, c]), (1, [a, b, d])]
    data = vertex_data(triangles, V([s, t]))
    cards = {
        a: (s + 2 * t) / (s * t * (s + t)),
        b: (2 * t - s) / (s * t * (s - t)),
        c: 1 / (t * (s + t)),
        d: -1 / (t * (s - t)),
    }
    assert set(data) == set(cards)
    assert all(sp.cancel(data[p] - cards[p]) == 0 for p in cards)
    assert (a + c) / 2 not in data
    edges = jumps_in_plane(cards)
    expected_edges = {(a, b): 2, (b, c): 1, (a, d): -1, (a, c): -1, (d, b): -1}
    assert {(p, q): jump for p, q, _, jump in edges} == expected_edges
    for y in (sp.Rational(1, 2), sp.Rational(3, 2)):
        for x in (-1, sp.Rational(1, 4), 1, sp.Rational(7, 4), 3):
            point = V([x, y])
            # Горизонтальные рёбра не встречаются на этих двух высотах.
            transverse = [edge for edge in edges if edge.normal[0] != 0]
            assert sum_crossings(point, V([1, 0]), transverse) == from_simplices(point, triangles)

    o, b, c, d, f = map(V, [(0, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1)])
    for lower in (0, 1, 2):
        cells = [(1, [o, b, c, d]), (lower, [o, b, c, f])]
        planes = face_boundaries(vertex_data(cells, V([s, t, u])))
        common_plane = (V([0, 0, 1]), 0)
        assert (common_plane in planes) == (lower != 1)
        if common_plane in planes:
            interior = V([sp.Rational(1, 3), sp.Rational(1, 4), 0])
            assert sum_crossings(interior, V([2, 5, 0]), planes[common_plane]) == 1 - lower
        for xyz in [(3, 4, 2), (3, 4, -2), (37, 4, 2), (41, 3, -2), (-3, 2, 1)]:
            point = V(xyz) / 20
            assert volume_height(point, planes, V([3, 7, 13])) == from_simplices(point, cells)
    print("Проверены пять рёбер, десять высот на плоскости и пятнадцать высот в пространстве.")


if __name__ == "__main__":
    check()
