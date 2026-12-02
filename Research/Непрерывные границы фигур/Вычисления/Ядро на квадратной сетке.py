"""Точные амплитуды 36 треугольников. Все координаты удвоены."""
import sympy as sp


def complex_direction(p, q):
    edge = sp.Integer(q[0] - p[0]) + sp.I * (q[1] - p[1])
    return sp.cancel(edge / sp.conjugate(edge))


def grid_matrix():
    triangles = []
    for y in range(0, 6, 2):
        for x in range(0, 6, 2):
            corners = [(x, y), (x + 2, y), (x + 2, y + 2), (x, y + 2)]
            for k, p in enumerate(corners):
                triangles.append((p, corners[(k + 1) % 4], (x + 1, y + 1)))
    vertices = sorted({p for triangle in triangles for p in triangle})
    matrix = sp.zeros(2 * len(vertices), len(triangles))
    for col, triangle in enumerate(triangles):
        for k, p in enumerate(triangle):
            g = (complex_direction(p, triangle[(k + 1) % 3])
                 - complex_direction(triangle[k - 1], p)) / 2
            row = 2 * vertices.index(p)
            matrix[row, col], matrix[row + 1, col] = g.as_real_imag()
    return matrix


if __name__ == "__main__":
    matrix = grid_matrix()
    basis = matrix.nullspace()
    vector = basis[0]
    vector *= sp.ilcm(*[v.q for v in vector])
    assert any(vector) and matrix * vector == sp.zeros(matrix.rows, 1)
    print("Размер, ранг, размерность ядра:", matrix.shape, matrix.rank(), len(basis))
    for row in range(3):
        print([list(vector[i:i+4]) for i in range(12*row, 12*(row+1), 4)])
