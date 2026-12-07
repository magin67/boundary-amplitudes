"""Шесть контрольных примеров. Запуск: python Интервалы.py"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, pairwise, product


def nonzero(events):
    return {point: jump for point, jump in sorted(events.items()) if jump}


def jumps(intervals):
    events = Counter()
    for start, end, weight in intervals:
        assert start <= end
        events[start] += weight
        events[end] -= weight
    return nonzero(events)


def at(events, point, initial=0):
    return initial + sum(jump for pos, jump in events.items() if pos <= point)


def pieces(events, start, end, initial=0):
    """Постоянные участки внутри непустого окна, включая нулевые."""
    assert start < end
    points = [start, *sorted(p for p in events if start < p < end and events[p]), end]
    height = at(events, start, initial)
    result = []
    for left, right in pairwise(points):
        if left != start:
            height += events[left]
        result.append((left, right, height))
    return result


def multiply(a, b, left=0, right=0):
    events = Counter()
    for p, ap in a.items():
        events[p] += right * ap
        for q, bq in b.items():
            events[max(p, q)] += ap * bq
    for q, bq in b.items():
        events[q] += left * bq
    return left * right, nonzero(events)


def clip(events, start, end, initial=0):
    assert start <= end
    if start == end:
        return {}
    result = {p: v for p, v in events.items() if start < p < end}
    result[start] = at(events, start, initial)
    result[end] = -(initial + sum(v for p, v in events.items() if p < end))
    return nonzero(result)


def example_profile():
    rooms = [(1, 4, 1), (2, 5, 1)]
    events = jumps(rooms)
    assert events == {1: 1, 2: 1, 4: -1, 5: -1}
    normalized = pieces(events, 1, 5)
    assert normalized == [(1, 2, 1), (2, 4, 2), (4, 5, 1)]
    assert jumps(normalized) == jumps([(1, 5, 1), (2, 4, 1)]) == events
    print("1. Участки загрузки:", normalized)


def example_product():
    # Все пары трёхъячеечных профилей высоты -1, 0, 1 с нулевым фоном.
    points = (0, 1, 3, 6)
    profiles = list(product((-1, 0, 1), repeat=3))
    for f, g in product(profiles, repeat=2):
        a = jumps(zip(points, points[1:], f))
        b = jumps(zip(points, points[1:], g))
        heights = [x*y for x, y in zip(f, g)]
        expected = jumps(zip(points, points[1:], heights))
        assert multiply(a, b) == (0, expected)
        dyads = Counter()
        for p, q in combinations(points, 2):
            weight = Fraction(a.get(p, 0)*b.get(q, 0) + a.get(q, 0)*b.get(p, 0), 2)
            dyads[p] -= weight
            dyads[q] += weight
        assert nonzero(dyads) == expected
        left = right = 0
        for p in points:
            u, v = a.get(p, 0), b.get(p, 0)
            after_f, after_g = left + u, right + v
            jump = expected.get(p, 0)
            assert jump == u*right + v*left + u*v
            assert jump == u*after_g + v*after_f - u*v
            assert 2*jump == u*(right + after_g) + v*(left + after_f)
            left, right = after_f, after_g
        area = sum((q-p)*h for (p, q), h in zip(pairwise(points), f))
        inner = sum((q-p)*h for (p, q), h in zip(pairwise(points), heights))
        assert area == -sum(p*v for p, v in a.items())
        assert 2*inner == -sum(u*v*abs(p-q) for p, u in a.items() for q, v in b.items())
    print("2. Произведение, моменты и грамиан:", len(profiles)**2, "пар профилей")


def example_window():
    events = jumps([(1, 4, 1), (2, 5, 1)])
    assert clip(events, 2, 4) == {2: 2, 4: -2}
    for start, end in combinations(range(7), 2):
        window = jumps([(start, end, 1)])
        assert multiply(events, window, left=3)[1] == clip(events, start, end, 3)
    assert clip(events, 4, 4) == {}
    print("3. Окно [2,4):", clip(events, 2, 4))


def example_seasons():
    winter, long_season = {4: -1, 11: 1}, {1: -1, 2: 1}
    initial, events = multiply(winter, long_season, 1, 1)
    assert initial == 1 and sum(events.values()) == 0
    months = [m for m in range(1, 13) if at(events, m, initial)]
    assert months == [2, 3, 11, 12]
    assert multiply({}, winter, 1, 1) == (1, winter)
    print("4. Месяцы пересечения:", months)


def effective_values(records):
    """Один канал. Идентификаторы уникальны; при равенстве приоритетов побеждает больший ID."""
    changes = defaultdict(list)
    for key, start, end, value, priority in records:
        if end is not None:
            assert start < end
            changes[end].append((key, False, priority, value))
        changes[start].append((key, True, priority, value))
    active = {}
    result = []
    points = sorted(changes)
    for pos, end in zip(points, [*points[1:], None]):
        for key, opening, priority, value in changes[pos]:
            if opening:
                active[key] = (priority, key, value)
            else:
                del active[key]
        if active:
            value = max(active.values())[2]
            if result and result[-1][1:] == (pos, value):
                result[-1] = (result[-1][0], end, value)
            else:
                result.append((pos, end, value))
    return result


def example_attributes():
    base = [(1, 1, None, "красный", 1)]
    blue = (3, 5, 11, "синий", 2)
    result = effective_values([*base, blue])
    assert result == [(1, 5, "красный"), (5, 11, "синий"), (11, None, "красный")]
    adjacent = [(1, 1, 8, "красный", 1), (2, 8, 15, "зелёный", 1)]
    assert effective_values([*adjacent, blue])[-1] == (11, 15, "зелёный")
    assert effective_values(adjacent) == [(1, 8, "красный"), (8, 15, "зелёный")]
    assert effective_values([(1, 2, 4, None, 1)]) == [(2, 4, None)]
    assert effective_values([*base, (2, 5, 9, None, 1)])[1] == (5, 9, None)
    print("5. Действующие значения:", result)


def free_runs(profile, capacity):
    runs = []
    for start, end, load in profile:
        if load < capacity:
            if runs and runs[-1][1] == start:
                runs[-1] = (runs[-1][0], end)
            else:
                runs.append((start, end))
    return [end - start for start, end in runs]


def availability(lengths, duration):
    assert duration > 0
    total = sum(lengths)
    effective = Fraction(total**2, sum(n*n for n in lengths)) if lengths else 0
    starts = sum(max(0, n-duration+1) for n in lengths)
    disjoint = sum(n // duration for n in lengths)
    return effective, starts, disjoint, max(lengths, default=0)


def example_bookings():
    events = jumps([(1, 4, 1), (2, 5, 1)])
    profile = pieces(events, 0, 7)
    assert max(h for _, _, h in profile) == 2
    assert free_runs(profile, 2) == [2, 3]
    assert availability([2, 3], 2) == (Fraction(25, 13), 3, 2, 3)
    for lengths, expected in [([12], (1, 9, 3, 12)), ([6, 6], (2, 6, 2, 6)),
                              ([3]*4, (4, 0, 0, 3)), ([], (0, 0, 0, 0))]:
        assert availability(lengths, 4) == expected
    print("6. Свободные участки при вместимости 2:", free_runs(profile, 2))


if __name__ == "__main__":
    example_profile()
    example_product()
    example_window()
    example_seasons()
    example_attributes()
    example_bookings()
