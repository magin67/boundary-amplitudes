"""Точные матрицы клеточных поверхностей. Запуск: python поверхности.py"""
from collections import defaultdict
from itertools import product

from sympy import Matrix, SparseMatrix, zeros


def rank(matrix):
    return matrix.to_DM().rank()


def columns(matrix, indices):
    return matrix.extract(range(matrix.rows), indices)


def join(parts, rows):
    return Matrix.hstack(zeros(rows, 0), *parts)


class Surface:
    """Углы многоугольника заданы парами (имя вершины, знак её карты)."""

    def __init__(self, faces, types):
        vertices = sorted({v for face in faces for v, sign in face})
        self.vertices = vertices
        self.faces = faces
        vertex_index = {v: i for i, v in enumerate(vertices)}
        incidence = {}
        edges = {}
        entries = defaultdict(int)
        for j, face in enumerate(faces):
            for (u, a), (v, b) in zip(face, face[1:] + face[:1]):
                assert u != v
                first, last = sorted((u, v))
                edge = first, last
                i = edges.setdefault(edge, len(edges))
                transport = a * b
                if edge in incidence:
                    assert incidence[edge] == transport
                incidence[edge] = transport
                entries[i, j] += a if u == first else -b
        self.edges = list(edges)
        self.colors = [types(*edge) for edge in edges]
        self.d2 = SparseMatrix(len(edges), len(faces), entries)
        entries = {}
        for edge, i in edges.items():
            first, last = map(vertex_index.get, edge)
            entries[first, i] = -1
            entries[last, i] = incidence[edge]
        self.d1 = SparseMatrix(len(vertices), len(edges), entries)
        assert (self.d1 * self.d2).is_zero_matrix

    def blocks(self, colors):
        groups = defaultdict(list)
        for i, color in enumerate(colors):
            groups[color].append(i)
        return groups.values()

    def amplitudes(self, colors):
        return Matrix.vstack(*(columns(self.d1, g) * self.d2[g, :]
                               for g in self.blocks(colors)))

    def invariants(self, colors):
        cycles = []
        for g in self.blocks(colors):
            for vector in columns(self.d1, g).nullspace():
                column = zeros(len(self.edges), 1)
                for i, coeff in zip(g, vector):
                    column[i] = coeff
                cycles.append(column)
        boundary_rank = rank(self.d2)
        b2 = len(self.faces) - boundary_rank
        r = rank(self.d2.row_join(join(cycles, len(self.edges)))) - boundary_rank
        kernel = len(self.faces) - rank(self.amplitudes(colors))
        assert kernel == b2 + len(cycles) - r
        return b2, len(cycles), r, kernel


def ordinary(faces, types=lambda u, v: 0):
    return Surface([[(v, 1) for v in face] for face in faces], types)


def grid(m, n, wrap_x=False, wrap_y=False, twist=False, triangles=False):
    """Отражение при x=m посылает уровень j в n-j, полосу j в n-1-j."""
    assert not twist or wrap_x
    assert (not wrap_x or m >= 3) and (not wrap_y or n >= 3)

    def lift(i, j):
        seam = wrap_x and i == m
        if seam and twist:
            j = n - j
        return ((0 if seam else i, j % n if wrap_y else j),
                -1 if seam and twist else 1)

    faces = []
    for i, j in product(range(m), range(n)):
        a, b, c, d = (lift(i, j), lift(i+1, j), lift(i+1, j+1), lift(i, j+1))
        faces.extend([[a, b, c], [a, c, d]] if triangles else [[a, b, c, d]])
    return Surface(faces, lambda u, v: int(u[0] == v[0]))


def globe(m, n):
    def point(i, j):
        return (0 if j in (0, n) else i % m, j)

    faces = []
    for i, j in product(range(m), range(n)):
        face = [point(i, j), point(i+1, j), point(i+1, j+1), point(i, j+1)]
        faces.append(list(dict.fromkeys(face)))
    return ordinary(faces, lambda u, v: int(u[1] == v[1]))


def cube():
    faces = []
    for axis, side in product(range(3), range(2)):
        face = []
        for a, b in [(0, 0), (1, 0), (1, 1), (0, 1)]:
            v = [0, 0, 0]
            v[axis], v[(axis+1) % 3], v[(axis+2) % 3] = side, a, b
            face.append(tuple(v))
        faces.append(face if side else face[::-1])
    return ordinary(faces, lambda u, v: next(k for k in range(3) if u[k] != v[k]))


def check_cover(m, n, closed):
    """Сравнение границ во всех размерностях с обычными границами на накрытии."""
    base = grid(m, n, True, closed, twist=True)
    cover = grid(2*m, n, True, closed)

    def project(p):
        i, j = p
        if i < m:
            return (i, j), 1
        return (i-m, (n-j) % n if closed else n-j), -1

    lifts = zeros(len(cover.vertices), len(base.vertices))
    for row, v in enumerate(cover.vertices):
        point, sign = project(v)
        lifts[row, base.vertices.index(point)] = sign
    lifted_edges = zeros(len(cover.edges), len(base.edges))
    for row, (u, v) in enumerate(cover.edges):
        first, a = project(u)
        last, b = project(v)
        edge = tuple(sorted((first, last)))
        lifted_edges[row, base.edges.index(edge)] = a if first < last else -b
    heights = zeros(len(cover.faces), len(base.faces))
    for i, j in product(range(2*m), range(n)):
        base_j = j if i < m else n-1-j
        heights[i*n+j, (i % m)*n+base_j] = 1
    assert cover.d1*lifted_edges == lifts*base.d1
    assert cover.d2*heights == lifted_edges*base.d2
    assert rank(cover.amplitudes(cover.colors)*heights) == rank(base.amplitudes(base.colors))



def check():
    equator = list(range(5))
    cases = [
        ("Плоскость", grid(4, 3), (0, 0, 0, 0)),
        ("Диск одного типа", ordinary([equator]), (0, 1, 0, 1)),
        ("Полушария", ordinary([equator, equator[::-1]]), (1, 1, 0, 2)),
        ("Куб", cube(), (1, 0, 0, 1)),
        ("Меридианы", globe(5, 4), (1, 7, 0, 8)),
    ]
    for n in (3, 4, 5):
        m = 4
        for closed in (False, True):
            check_cover(m, n, closed)
        cases.extend([
            ("Цилиндр", grid(m, n, True), (0, n+1, 1, n)),
            ("Тор", grid(m, n, True, True), (1, m+n, 2, m+n-1)),
            ("Мёбиус", grid(m, n, True, twist=True), (0, (n+1)//2, 0, (n+1)//2)),
            ("Клейн", grid(m, n, True, True, True),
             (1, m+(n-1)//2, 1, m+(n+1)//2-1)),
        ])
    for name, mesh, expected in cases:
        result = mesh.invariants(mesh.colors)
        assert result == expected, (name, result, expected)
        print(name, len(mesh.faces), result)


if __name__ == "__main__":
    check()
