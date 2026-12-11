"""Независимые проверки тетраэдров, пустоты, формулы Стокса и критерия Радо."""
from itertools import combinations, product
from math import prod
from random import Random

from sympy import Matrix, SparseMatrix, diag, eye, zeros

from поверхности import columns, cube, ordinary, rank
from раскраски import forest_packing


def simplices(top):
    cells = [sorted({s for cell in top for s in combinations(cell, k)})
             for k in range(1, len(top[0])+1)]
    boundaries = []
    for lower, upper in zip(cells, cells[1:]):
        index = {s: i for i, s in enumerate(lower)}
        entries = {(index[cell[:k]+cell[k+1:]], j): (-1)**k
                   for j, cell in enumerate(upper) for k in range(len(cell))}
        boundaries.append(SparseMatrix(len(lower), len(upper), entries))
    for a, b in zip(boundaries, boundaries[1:]):
        assert (a*b).is_zero_matrix
    return cells, boundaries


def tetrahedra(m, n):
    split = m+1
    cells, (d1, d2, d3) = simplices([(i, i+1, split+j, split+j+1)
                                      for i, j in product(range(m), range(n))])
    faces_a = [i for i, f in enumerate(cells[2]) if f[1] < split]
    u = columns(d2, faces_a)*d3[faces_a, :]
    cross = [i for i, (a, b) in enumerate(cells[1]) if a < split <= b]
    internal = sorted(set(range(d1.cols))-set(cross))
    assert u[internal, :].is_zero_matrix and (d1*u).is_zero_matrix
    assert rank(u) == len(cross)-rank(columns(d1, cross)) == m*n
    # Целочисленное округление дроби вверх.
    t = (len(cross)+m+n)//(m+n+1)
    colors = forest_packing([cells[1][i] for i in cross], t)
    assert -1 not in colors
    blocks = []
    for k in range(t):
        indices = [i for i, color in zip(cross, colors) if color == k]
        blocks.append(columns(d1, indices)*u[indices, :])
    assert rank(Matrix.vstack(*blocks)) == m*n
    return t, d1, u


def cavity():
    boxes = list(product(range(3), repeat=3))
    # В графе областей центр является пустотой, вершина None обозначает внешность.
    faces = {}
    neighbors = {}
    for box in boxes:
        for axis, side in product(range(3), range(2)):
            base = list(box)
            base[axis] += side
            key = axis, tuple(base)
            polygon = []
            for a, b in [(0, 0), (1, 0), (1, 1), (0, 1)]:
                p = base.copy()
                p[(axis+1) % 3] += a
                p[(axis+2) % 3] += b
                polygon.append(tuple(p))
            faces[key] = polygon
            neighbors.setdefault(key, [None, None])[1-side] = box
    mesh = ordinary(list(faces.values()))
    dual = list(neighbors.values())
    regions = [None] + boxes
    jump = zeros(len(dual), len(regions))
    for j, (left, right) in enumerate(dual):
        jump[j, regions.index(left)] = 1
        jump[j, regions.index(right)] = -1
    physical = [regions.index(p) for p in boxes if p != (1, 1, 1)]
    d3 = columns(jump, physical)
    assert (mesh.d2*jump).is_zero_matrix
    assert rank(d3) == 26 and rank(jump) == mesh.d2.cols-rank(mesh.d2) == 27
    tree = forest_packing(dual, 2)
    assert tree.count(0) == tree.count(1) == len(regions)-1
    colors = [max(0, k) for k in tree]
    for g in mesh.blocks(colors):
        assert rank(columns(mesh.d2, g)) == len(g)
    return len(mesh.faces), len(regions)


def stokes(n):
    rng = Random(n)
    vertices = [zeros(n, 1)] + [eye(n)[:, i] for i in range(n)]
    ell = Matrix([[2**i for i in range(n)]])
    cells, boundaries = simplices([tuple(range(n+1))])
    checked = 0
    while checked < 2:
        flag = ell.col_join(Matrix(n-1, n, [rng.randrange(-5, 6) for _ in range(n*(n-1))]))
        det = flag.det()
        if not det:
            continue
        flag[-1, :] = flag[-1, :]/det
        weights = []
        for k in range(1, n):
            level = []
            for face in cells[k]:
                basis = Matrix.hstack(*(vertices[i]-vertices[face[0]] for i in face[1:]))
                denom = (flag[:k, :]*basis).det()
                if not denom:
                    break
                level.append((flag[1:k+1, :]*basis).det()/denom)
            if len(level) != len(cells[k]):
                break
            weights.append(diag(*level))
        if len(weights) < n-1:
            continue
        u = boundaries[-1]
        for k in reversed(range(n-1)):
            u = boundaries[k]*weights[k]*u
        for i, p in enumerate(vertices):
            value = (-1)**n
            for j, q in enumerate(vertices):
                if i != j:
                    value /= (ell*(q-p))[0]
            assert u[i] == value
        checked += 1


def cube_normalizations():
    """Сеточный скачок, коэффициент интеграла и цепочка Стокса в восьми вершинах."""
    surface = cube()
    flag = Matrix([[1, 2, 3], [1, 1, 1], [0, 0, -1]])
    assert flag.det() == 1
    scale = flag[0, :]
    edge_weights = [flag[1, axis] / scale[axis] for axis in surface.colors]
    face_weights = []
    for face in surface.faces:
        points = [Matrix(vertex) for vertex, _ in face]
        basis = Matrix.hstack(points[1] - points[0], points[-1] - points[0])
        numerator = (flag[1:, :] * basis).det()
        denominator = (flag[:2, :] * basis).det()
        face_weights.append(numerator / denominator)
    # Грани в cube() уже ориентированы наружу, их веса в границе куба равны +1.
    chain = surface.d1 * diag(*edge_weights) * surface.d2 * Matrix(face_weights)
    for vertex, chain_value in zip(surface.vertices, chain):
        grid_jump = (-1)**sum(vertex)
        volume_value = prod((1 / s, -1 / s)[end] for s, end in zip(scale, vertex))
        assert prod(scale) * volume_value == grid_jump
        assert chain_value == -volume_value


def mixed_cube(m, n, p):
    """Матрица смешанной разности из восьми вкладов каждой ячейки тора."""
    sites = list(product(range(m), range(n), range(p)))
    index = {v: i for i, v in enumerate(sites)}
    entries = {}
    for j, (x, y, z) in enumerate(sites):
        for a, b, c in product(range(2), repeat=3):
            i = index[(x+a) % m, (y+b) % n, (z+c) % p]
            entries[i, j] = (-1)**(a+b+c)
    difference = SparseMatrix(len(sites), len(sites), entries)
    assert rank(difference) == (m-1)*(n-1)*(p-1)



def rado_small(d, u, t):
    """Фактор по U представляем матрицей, строки которой аннулируют U."""
    quotient = Matrix.hstack(*u.T.nullspace()).T
    edges = range(d.cols)
    feasible = True
    for size in range(1, d.cols+1):
        for subset in combinations(edges, size):
            outside = [i for i in edges if i not in subset]
            in_u = rank(u)-rank(u[outside, :])
            ds = columns(d, subset)
            qs = columns(quotient, subset)
            families = []
            for k in range(t):
                rows = [ds if j == k else zeros(ds.rows, size) for j in range(t)]
                families.append(Matrix.vstack(*rows, qs))
            assert rank(Matrix.hstack(*families)) == size-in_u+(t-1)*rank(ds)
            feasible &= in_u <= (t-1)*rank(ds)
    # Независимый полный перебор на этих малых графах.
    for colors in product(range(t), repeat=d.cols):
        blocks = []
        for k in range(t):
            group = [i for i in edges if colors[i] == k]
            blocks.append(columns(d, group)*u[group, :])
        if rank(Matrix.vstack(*blocks)) == rank(u):
            assert feasible
            return
    assert not feasible


if __name__ == "__main__":
    for m, n, expected in [(1, 1, 2), (2, 2, 2), (3, 3, 3), (4, 4, 3),
                           (5, 5, 4), (10, 10, 6), (2, 5, 3)]:
        t, d, u = tetrahedra(m, n)
        assert t == expected
        print(m, n, "вершин", d.rows, "ячеек", u.cols, "типов рёбер", t)
        if m == n == 1:
            rado_small(d, u, 1)
            rado_small(d, u, t)
    cube_normalizations()
    mixed_cube(3, 4, 5)
    triangle = ordinary([[0, 1, 2], [0, 2, 3]])
    rado_small(triangle.d1, triangle.d2, 2)
    print("Оболочка с пустотой (граней, областей)", cavity())
    for n in (2, 3, 4):
        stokes(n)
    print("Флаги и знаки Стокса проверены в размерностях 2, 3, 4")
