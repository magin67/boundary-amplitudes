"""Сертификаты раскрасок. Все ранги берутся над рациональными числами."""
from collections import defaultdict, deque
from itertools import product

from поверхности import cube, grid, ordinary, rank


def forest_packing(edges, count):
    """Добавляем ребро по кратчайшей цепочке обменов между лесами."""
    colors = [-1] * len(edges)
    for start in range(len(edges)):
        graphs = [defaultdict(list) for _ in range(count)]
        for i, ((u, v), k) in enumerate(zip(edges, colors)):
            if k >= 0:
                graphs[k][u].append((v, i))
                graphs[k][v].append((u, i))
        queue = deque([start])
        parent = {start: None}
        inserted = False
        while queue and not inserted:
            e = queue.popleft()
            u, v = edges[e]
            for k, graph in enumerate(graphs):
                if k == colors[e]:
                    continue
                prev = {u: None}
                todo = [u]
                while todo and v not in prev:
                    p = todo.pop()
                    for q, f in graph[p]:
                        if q not in prev:
                            prev[q] = p, f
                            todo.append(q)
                if v not in prev:
                    while True:
                        colors[e] = k
                        if e == start:
                            break
                        e, k = parent[e]
                    inserted = True
                    break
                q = v
                while q != u:
                    q, f = prev[q]
                    if f not in parent:
                        parent[f] = e, k
                        queue.append(f)
    return colors


def planar_examples():
    tri = ordinary([[(0, 0), (1, 0), (0, 1)]])
    pair = ordinary([[(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)]])
    cells = []
    for i, j in product(range(4), repeat=2):
        if i+j < 4:
            cells.append([(i, j), (i+1, j), (i, j+1)])
        if i+j < 3:
            cells.append([(i+1, j), (i+1, j+1), (i, j+1)])
    triangle_grid = ordinary(cells)
    hexes = ordinary([[(x+i, y+j) for i, j in
                       [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]]
                      for x, y in [(0, 0), (3, 1), (0, 2)]])
    octa = ordinary([[pole, (i+offset) % 4, (i+1-offset) % 4]
                     for i in range(4) for pole, offset in [(4, 0), (5, 1)]])
    return [("Треугольник", tri, 2), ("Два треугольника", pair, 2),
            ("Прямоугольники", grid(3, 2), 2), ("Шестиугольники", hexes, 2),
            ("Куб", cube(), 2), ("Октаэдр", octa, 3),
            ("16 треугольников", triangle_grid, 3)]


def certificates():
    for name, mesh, count in planar_examples():
        colors = forest_packing(mesh.edges, count)
        assert -1 not in colors
        assert mesh.invariants(colors)[1:3] == (0, 0)
        yield name, mesh, colors
    for name, mesh, count in [
            ("Цилиндр", grid(3, 3, True), 2),
            ("Мёбиус", grid(3, 3, True, twist=True), 2),
            ("Триангуляция тора", grid(3, 3, True, True, triangles=True), 4)]:
        colors = forest_packing(mesh.edges, count)
        assert -1 not in colors
        assert mesh.invariants(colors)[1:3] == (0, 0)
        yield name, mesh, colors
    for name, twisted, word in [
            ("Тор", False, "110001101000110100"),
            ("Клейн", True, "101000110010110101")]:
        mesh = grid(3, 3, True, True, twisted)
        colors = list(map(int, word))
        assert len(colors) == len(mesh.edges)
        b2, c, r, k = mesh.invariants(colors)
        assert k == b2 == 1 and c == r
        yield name, mesh, colors


if __name__ == "__main__":
    for name, mesh, colors in certificates():
        print(name, "".join(map(str, colors)), "ранг", rank(mesh.amplitudes(colors)))
