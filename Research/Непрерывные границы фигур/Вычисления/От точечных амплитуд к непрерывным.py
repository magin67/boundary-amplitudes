"""Проверка знаков на рёбрах квадрата, на срезе и на дуге."""

import sympy as sp


def amplitude(incoming, outgoing, lam, mu):
    """Формула (1) для векторов, направленных по ходу обхода."""
    ux, uy = incoming
    vx, vy = outgoing
    determinant = ux * vy - uy * vx
    return sp.cancel(-determinant / ((lam * ux + mu * uy) * (lam * vx + mu * vy)))


if __name__ == "__main__":
    lam, mu = sp.symbols("lambda mu")
    right, up, left, down = (1, 0), (0, 1), (-1, 0), (0, -1)
    cut = (1, -1)
    corner = amplitude(down, right, lam, mu)
    at_a = amplitude(down, cut, lam, mu)
    at_b = amplitude(cut, right, lam, mu)
    assert sp.cancel(at_a + at_b - corner) == 0

    scale = {lam: 1, mu: -sp.I}
    square = [amplitude(u, v, 1, -sp.I) for u, v in
              [(down, right), (right, up), (up, left), (left, down)]]
    assert square == [sp.I, -sp.I, sp.I, -sp.I]
    cut_weights = [sp.simplify(weight.subs(scale)) for weight in (at_a, at_b)]
    assert cut_weights == [(1 + sp.I) / 2, (-1 + sp.I) / 2]

    theta = sp.symbols("theta", real=True)
    arc = sp.integrate(-sp.exp(2 * sp.I * theta), (theta, -sp.pi / 2, 0))
    assert arc == sum(cut_weights) == square[0]
    print("Квадрат:", square)
    print("Концы среза:", cut_weights)
    print("Дуга:", arc)
