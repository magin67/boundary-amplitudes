"""Эксперимент без шума. На входе решателя только (точка, плотность) и радиус.

Известная модель дуги — четверть окружности между осевыми касательными.
Ориентация для записи восстановленной дуги всегда против часовой стрелки.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import atan2, cos, isclose, pi, sin, sqrt
from random import Random

R = 0.5
QUARTER = pi / 2
AXES = (1, 1j, -1, -1j)
POLYGONS = [
    ([(0, 0), (12, 0), (12, 5), (7, 5), (7, 10), (0, 10)], 1),
    ([(2, 2), (6, 2), (6, 4), (2, 4)], -1),
    ([(4, 0), (10, 0), (10, 4), (4, 4)], 2),
]


@dataclass(frozen=True)
class Arc:
    center: complex
    quadrant: int
    jump: int


@dataclass(frozen=True)
class Segment:
    vertical: bool
    line: float
    start: float
    end: float
    jump: int


def quarter_index(z):
    return int((atan2(z.imag, z.real) % (2*pi)) / QUARTER) % 4


def source_corners(vertices):
    points = [complex(*v) for v in vertices]
    for k, p in enumerate(points):
        u = p - points[k-1]
        v = points[(k+1) % len(points)] - p
        u, v = u / abs(u), v / abs(v)
        turn = int((u.conjugate() * v).imag)
        center = p + R*(v-u)
        yield p, center, turn


def sample_input():
    samples = []
    for vertices, layer in POLYGONS:
        for p, center, turn in source_corners(vertices):
            q = quarter_index(p-center)
            for k in range(9):
                phi = (q + (k+0.5)/9) * QUARTER
                n = complex(cos(phi), sin(phi))
                samples.append((center + R*n, layer * turn * n**2 / R))
    Random(671).shuffle(samples)
    return samples


def recover_arcs(samples, radius):
    # Фаза плотности даёт четыре кандидата на направление к центру.
    votes = defaultdict(list)
    for index, (point, rho) in enumerate(samples):
        axis = (rho / abs(rho))**0.5
        for direction in AXES:
            candidate = point + radius * direction * axis
            key = complex(round(candidate.real, 9), round(candidate.imag, 9))
            votes[key].append(index)
    groups = defaultdict(list)
    for center, ids in votes.items():
        if len(ids) >= 3:
            for index in ids:
                point, rho = samples[index]
                n = (point-center) / radius
                jump = radius*rho / n**2
                assert abs(jump-round(jump.real)) < 1e-8
                groups[Arc(center, quarter_index(n), round(jump.real))].append(index)
    assigned = Counter(i for ids in groups.values() for i in ids)
    assert assigned == Counter(range(len(samples)))
    return sorted(groups, key=lambda a: (a.center.real, a.center.imag, a.quadrant))


def recover_segments(arcs, radius):
    events = defaultdict(Counter)
    for arc in arcs:
        for k, change in [(arc.quadrant, -arc.jump), (arc.quadrant+1, arc.jump)]:
            n = AXES[k % 4]
            p = arc.center + radius*n
            vertical = n.imag == 0
            line, position = (p.real, p.imag) if vertical else (p.imag, p.real)
            events[vertical, line][position] += change
    segments = []
    for (vertical, line), changes in sorted(events.items()):
        jump = 0
        start = None
        for position, change in sorted(changes.items()):
            if change == 0:
                continue
            if jump:
                segments.append(Segment(vertical, line, start, position, jump))
            jump += change
            start = position
        assert jump == 0
    return segments


def recovered_height(point, arcs, segments, radius):
    # Горизонтальный луч слева; точки проверки вне уровней концов.
    x, y = point.real, point.imag
    height = -sum(s.jump for s in segments
                  if s.vertical and s.start < y < s.end and s.line < x)
    for a in arcs:
        dy = y-a.center.imag
        if abs(dy) >= radius:
            continue
        dx = sqrt(radius**2 - dy**2)
        for side in (-1, 1):
            n = complex(side*dx, dy)
            if quarter_index(n) == a.quadrant and a.center.real + n.real < x:
                height -= side*a.jump
    return height


def reference_height(point):
    # Независимый тест принадлежности исходным скруглённым многоугольникам.
    x, y = point.real, point.imag
    result = 0
    for vertices, layer in POLYGONS:
        inside = False
        for (x0, y0), (x1, y1) in zip(vertices, vertices[1:] + vertices[:1]):
            if x0 == x1 and min(y0, y1) < y < max(y0, y1) and x0 < x:
                inside = not inside
        for p, c, turn in source_corners(vertices):
            in_box = (min(p.real, c.real) < x < max(p.real, c.real)
                      and min(p.imag, c.imag) < y < max(p.imag, c.imag))
            if in_box and abs(point-c) > R:
                inside = turn < 0
        result += layer*inside
    return result


def measures(arcs, segments, radius):
    area = sum(s.jump*s.line*(s.end-s.start) for s in segments if s.vertical)
    perimeter = sum(abs(s.jump)*(s.end-s.start) for s in segments)
    for arc in arcs:
        lo = arc.quadrant * QUARTER
        hi = lo + QUARTER
        # Интеграл x dy на четверти окружности.
        area += arc.jump*(radius*arc.center.real*(sin(hi)-sin(lo))
                          + radius**2*QUARTER/2)
        perimeter += abs(arc.jump)*radius*QUARTER
    return area, perimeter


if __name__ == "__main__":
    samples = sample_input()
    arcs = recover_arcs(samples, R)
    segments = recover_segments(arcs, R)
    print("Точки, дуги, отрезки:", len(samples), len(arcs), len(segments))
    for y in (0, 4):
        print("y =", y, [(s.start, s.end, s.jump) for s in segments if not s.vertical and s.line == y])
    area, perimeter = measures(arcs, segments, R)
    assert isclose(area, 133+pi/2, abs_tol=1e-10, rel_tol=0)
    assert isclose(perimeter, 76+9*pi/2, abs_tol=1e-10, rel_tol=0)
    print("Площадь и взвешенная длина:", area, perimeter)
    rng = Random(672)
    for _ in range(3000):
        p = complex(rng.uniform(-1, 13), rng.uniform(-1, 11))
        assert recovered_height(p, arcs, segments, R) == reference_height(p)
    print("Совпадений высот: 3000 из 3000")
