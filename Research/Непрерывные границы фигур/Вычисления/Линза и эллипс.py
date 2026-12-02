"""Квадратуры по границе и независимые расчёты по геометрии."""
import mpmath as mp

mp.mp.dps = 35
circle = [0, mp.pi / 2, mp.pi, 3 * mp.pi / 2, 2 * mp.pi]


def close(value, expected):
    assert abs(value - expected) < mp.mpf("1e-28"), (value, expected)


def ellipse(a, b):
    def speed(t):
        return mp.sqrt((a*mp.sin(t))**2 + (b*mp.cos(t))**2)

    def amplitude(t):
        return a*b / (b*mp.cos(t) - 1j*a*mp.sin(t))**2

    def ell(t):
        return a*mp.cos(t) - 1j*b*mp.sin(t)

    area = mp.quad(lambda t: ell(t)**2 * amplitude(t) / 2, circle)
    length = mp.quad(lambda t: (a*b)**2 / speed(t)**3, circle)
    close(mp.quad(amplitude, circle), 0)
    close(area, mp.pi*a*b)
    close(length, mp.quad(speed, circle))
    close(length, 4*a*mp.ellipe(1-(b/a)**2))
    print("Эллипс", a, b, mp.nstr(area.real, 16), mp.nstr(length, 16))


def lens(R, c):
    alpha = mp.acos(c/R)
    H = R*mp.sin(alpha)
    sin2 = mp.sin(2*alpha)
    limits = [-alpha, 0, alpha]
    # Полуоборот совмещает дуги и сохраняет их вклады во второй момент.
    area_arcs = mp.quad(lambda t: (-c + R*mp.exp(-1j*t))**2 * mp.exp(2j*t), limits)
    area_atoms = H**2 * sin2
    length_arcs = 2*mp.quad(lambda t: R - c*mp.cos(t), limits)
    length_atoms = 4*H*mp.cos(alpha)
    close(area_arcs + area_atoms, 4*mp.quad(lambda x: mp.sqrt(R**2-(x+c)**2), [0, R-c]))
    close(length_arcs + length_atoms, 4*R*alpha)
    close(mp.quad(lambda t: mp.exp(2j*t), limits), sin2)
    print("Линза, площадь дуг и углов:", mp.nstr(area_arcs.real, 16), mp.nstr(area_atoms, 16))
    print("Линза, периметр дуг и углов:", mp.nstr(length_arcs, 16), mp.nstr(length_atoms, 16))


if __name__ == "__main__":
    ellipse(1, 1)
    ellipse(2, 1)
    lens(1, mp.mpf("0.5"))
