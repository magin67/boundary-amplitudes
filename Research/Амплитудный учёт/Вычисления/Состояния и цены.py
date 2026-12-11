"""Точные проверки истории и моделей прейскурантов. Стандартная библиотека."""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random


def difference(old, new):
    change = Counter([new])
    change.subtract([old])
    return change


def move(history):
    total = Counter()
    for change in history:
        total.update(change)
    return total


def states():
    def profile(bookings, opening):
        net = Counter()
        for arrival, departure in bookings:
            net[arrival] += 1
            net[departure] -= 1
        return [
            opening + sum(g for t, g in net.items() if t <= day) for day in range(6)
        ]

    assert (
        profile([(1, 3), (2, 4)], 0)
        == profile([(1, 4), (2, 3)], 0)
        == [0, 1, 2, 1, 0, 0]
    )
    assert profile([(1, 3), (2, 4)], 2) == [2, 3, 4, 3, 2, 2]
    rights = Counter(["Доступ", "Доступ"])
    rights.subtract(["Доступ"])
    assert rights["Доступ"] == 1
    for path in product("ABC", repeat=5):
        history = [difference(a, b) for a, b in zip(("O",) + path, path)]
        for n in range(1, 6):
            assert move(history[:n]) == difference("O", path[n - 1])
        for n in range(5, 1, -1):
            # Каждый вызов начинает новый слой. Перевод в нём меняет конечную точку.
            translated = move([history[n - 1], difference(path[n - 1], "D")])
            returned = move(history[: n - 1] + [translated])
            returned.subtract(translated)
            assert returned == difference("O", path[n - 2])
        assert move(history + [difference(path[-1], "O")]) == Counter()
    red, yellow, blue = "Красный", "Жёлтый", "Синий"
    old = [Counter([red]), difference(red, blue)]
    bad = move([old[0], difference(red, yellow), old[1]])
    assert sum(bad.values()) == 1 and bad[red] == -1
    assert move([old[0], difference(red, yellow), difference(yellow, blue)]) == Counter(
        [blue]
    )
    for day in range(1, 21):
        base = red if day < 10 else "Зелёный"
        activity = int(day >= 5) - int(day >= 15)
        assert (blue if activity else base) == (
            red if day < 5 else blue if day < 15 else "Зелёный"
        )
    print("243 истории из пяти состояний, вставка задним числом, временное правило")


def components(table):
    # Преобразование Мёбиуса относительно нулевой категории каждой оси.
    coeff = table.copy()
    for axis in range(len(next(iter(table)))):
        for cell in coeff:
            if cell[axis] != 0:
                base = cell[:axis] + (0,) + cell[axis + 1 :]
                coeff[cell] -= coeff[base]
    return {cell: n for cell, n in coeff.items() if n}


def restore(coeff, cell):
    levels = [(0, i) if i else (0,) for i in cell]
    return sum(coeff.get(term, 0) for term in product(*levels))


def minors(table):
    return [table[0, 0] * v - table[0, j] * table[i, 0] for (i, j), v in table.items()]


def prices():
    # Исчерпывающая проверка 2x3, включая нули. Для общего ранга <=1
    # с нулевой опорой проверяются ВСЕ миноры, а не только миноры с этой опорой.
    for values in product(range(3), repeat=6):
        a, b, c, d, e, f = values
        delta = (e - d - b + a, f - e - c + b)
        assert (delta == (0, 0)) == all(x - y == d - a for x, y in [(e, b), (f, c)])
        table = dict(zip(product(range(2), range(3)), values))
        if a:
            assert (not any(minors(table))) == all(
                Fraction(table[i, 0] * table[0, j], a) == v
                for (i, j), v in table.items()
            )
        all_minors = (a * e - b * d, a * f - c * d, b * f - c * e)
        pivot = next((p for p, v in table.items() if v), None)
        if pivot is not None:
            r, s = pivot
            assert (not any(all_minors)) == all(
                table[i, s] * table[r, j] == v * table[pivot]
                for (i, j), v in table.items()
            )
    rooms = [4000, 4800, 7000]
    additive = {(i, j): v + 1200 * j for i, v in enumerate(rooms) for j in range(2)}
    multiple = {(i, j): v * (4 + j) // 4 for i, v in enumerate(rooms) for j in range(2)}
    assert all(additive[i, 1] - additive[i, 0] == 1200 for i in range(3)) and not any(
        minors(multiple)
    )
    combo = {
        (i, t, s): rooms[i] * (5 if s == 1 else 4) // 4 + 1200 * t
        for i, t, s in product(range(2), range(2), range(3))
    }
    # Из опорного слоя извлекаем тариф и сезон, из пары программ — доплату.
    bases = [combo[i, 0, 0] for i in range(2)]
    seasons = [Fraction(combo[0, 0, s], bases[0]) for s in range(3)]
    extra = combo[0, 1, 0] - bases[0]
    predict = {(i, t, s): bases[i] * seasons[s] + extra * t for i, t, s in combo}
    assert predict == combo
    unusual = combo.copy()
    unusual[1, 1, 1] += 300
    assert {c: v - predict[c] for c, v in unusual.items() if v != predict[c]} == {
        (1, 1, 1): 300
    }
    rng = Random(82)
    dense = {c: rng.randrange(1000, 9000) for c in combo}
    for name, table in [
        ("Аддитивная", additive),
        ("Произведение", multiple),
        ("Смешанная", combo),
        ("Исключение", unusual),
        ("Произвольная", dense),
    ]:
        coeff = components(table)
        assert all(restore(coeff, c) == v for c, v in table.items())
        print(name, "значения, ненулевые опорные коэффициенты:", len(table), len(coeff))
    print("729 таблиц 2×3, точное восстановление пяти прейскурантов")


if __name__ == "__main__":
    states()
    prices()
