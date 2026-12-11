"""Три формы хранения на конечных целочисленных шкалах. Python 3.10+."""

from collections import Counter
from itertools import product
from random import Random
from statistics import median
from time import perf_counter_ns
from tracemalloc import get_traced_memory, start, stop

SIZE, END = 16, 20
CELLS = list(product(range(SIZE), repeat=2))


def active(rule, x, y, t):
    a, b, c, d, on, off = rule
    return a <= x < b and c <= y < d and on <= t < off


def corners(rule):
    a, b, c, d, on, off = rule
    for i, j, k in product(range(2), repeat=3):
        yield ((a, b)[i], (c, d)[j], (on, off)[k]), (-1) ** (i + j + k)


def update(rows, rule, sign):
    for key, g in corners(rule):
        rows[key] = rows.get(key, 0) + sign * g
        if not rows[key]:
            del rows[key]


def movements(rules):
    rows = {}
    for rule in rules:
        update(rows, rule, 1)
    return rows


def snapshots(rules):
    return [
        [sum(active(r, x, y, t) for r in rules) for x, y in CELLS] for t in range(END)
    ]


def update_snap(shots, rule, sign):
    a, b, c, d, on, off = rule
    for t, x, y in product(range(on, off), range(a, b), range(c, d)):
        shots[t][x * SIZE + y] += sign


def move_slice(rows, t):
    # Один проход по событиям и двумерная префиксная сумма по ячейкам.
    grid = [[0] * (SIZE + 1) for _ in range(SIZE + 1)]
    for (x, y, time), g in rows.items():
        if time <= t:
            grid[x][y] += g
    for x, y in CELLS:
        if x:
            grid[x][y] += grid[x - 1][y]
        if y:
            grid[x][y] += grid[x][y - 1]
        if x and y:
            grid[x][y] -= grid[x - 1][y - 1]
    return [grid[x][y] for x, y in CELLS]


def move_history(rows, x, y):
    increments = Counter()
    for (a, c, t), g in rows.items():
        if a <= x and c <= y:
            increments[t] += g
    value = 0
    history = []
    for t in range(END):
        value += increments[t]
        history.append(value)
    return history


def elapsed(fn, times=5):
    samples = []
    for _ in range(times):
        t = perf_counter_ns()
        fn()
        samples.append((perf_counter_ns() - t) / 1000)
    return round(median(samples), 1)


def experiment():
    rng = Random(404)
    rules = []
    for _ in range(32):
        x, y = rng.randrange(10), rng.randrange(10)
        t = rng.randrange(12)
        rules.append(
            (
                x,
                x + rng.randint(1, 6),
                y,
                y + rng.randint(1, 6),
                t,
                t + rng.randint(1, 8),
            )
        )
    special = (2, 6, 1, 4, 5, 11)
    rows = movements([special])
    assert len(rows) == 8 and sum(sum(move_slice(rows, t)) for t in range(END)) == 72
    for t in range(END):
        for x, y in [(3, 2), (0, 0), (2, 1), (6, 2)]:
            blue = move_history(rows, x, y)[t]
            assert blue == active(special, x, y, t)
            observed = "С" if blue else "З" if t < 8 else "Ж"
            visible_inside = "З" * 5 + "С" * 6 + "Ж" * (END - 11)
            visible_outside = "З" * 8 + "Ж" * (END - 8)
            expected = visible_inside if (x, y) in [(3, 2), (2, 1)] else visible_outside
            assert observed == expected[t]
    ops = movements(rules)
    shots = snapshots(rules)
    for t in range(END):
        assert move_slice(ops, t) == shots[t]
    for x, y in CELLS:
        assert move_history(ops, x, y) == [s[x * SIZE + y] for s in shots]

    # Интеграл независимыми способами. На области [0,SIZE)^2 × [0,END)
    # вклад угла равен произведению трёх оставшихся длин.
    def by_rules():
        return sum((b - a) * (d - c) * (off - on) for a, b, c, d, on, off in rules)

    def by_moves():
        return sum(
            g * (SIZE - x) * (SIZE - y) * (END - t) for (x, y, t), g in ops.items()
        )

    assert by_rules() == by_moves() == sum(map(sum, shots))
    t, x, y = 8, 5, 5

    def snap_edit():
        update_snap(shots, special, 1)
        update_snap(shots, special, -1)

    def move_edit():
        update(ops, special, 1)
        update(ops, special, -1)

    def rule_edit():
        rules.append(special)
        rules.pop()

    methods = [
        (
            "Интервалы",
            lambda: list(rules),
            rule_edit,
            lambda: [sum(active(r, i, j, t) for r in rules) for i, j in CELLS],
            lambda: [sum(active(r, x, y, k) for r in rules) for k in range(END)],
            by_rules,
        ),
        (
            "Снимки",
            lambda: snapshots(rules),
            snap_edit,
            lambda: shots[t].copy(),
            lambda: [s[x * SIZE + y] for s in shots],
            lambda: sum(map(sum, shots)),
        ),
        (
            "Амплитуды",
            lambda: movements(rules),
            move_edit,
            lambda: move_slice(ops, t),
            lambda: move_history(ops, x, y),
            by_moves,
        ),
    ]
    print(
        "Число правил, ячеек снимков, ненулевых движений:",
        len(rules),
        SIZE * SIZE * END,
        len(ops),
    )
    print("Интеграл:", by_moves())
    print(
        "Построение, изменение туда и обратно, срез на дату, история, интеграл: мкс; пик Python: КиБ"
    )
    for name, build, edit, date, history, integral in methods:
        start()
        obj = build()
        _, peak = get_traced_memory()
        stop()
        assert (
            obj is not None
            and date() == shots[t]
            and history() == [s[x * SIZE + y] for s in shots]
        )
        print(
            name,
            *(elapsed(f) for f in [build, edit, date, history, integral]),
            round(peak / 1024, 1),
        )


if __name__ == "__main__":
    experiment()
