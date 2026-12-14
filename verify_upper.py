"""Exact finite arithmetic for the universal bound in UPPER.md.

Python 3.8+, standard library only. All lengths use the original units.
Areas in the proof and here are divided by pi.
"""
from fractions import Fraction as F
from math import ceil

BASE = F(227, 20)
PI_LO = F(314, 100)


def interior_area(t, d, e, alpha):
    """Minimum area contribution forced inside one bounded face.

    y = e - d. Adding n vertices produces y' = y + n.
    This monotonicity permits iteration using only lower bounds.
    """
    y = e - d
    area = 0
    for j in range(1, ceil(t)):
        s = t - j
        if s in alpha:
            a = alpha[s]
            n = ceil((3 + a) * y / (3 + 2*a))
        else:
            n = ceil(F(y, 2))
        area += n * s**2
        y += n
    return area


def first_possible(t, bonus, alpha):
    """First d not excluded by the area test. Larger d only weaken bonus/d."""
    d = 1  # d = 0 is excluded analytically for t >= 2.35
    while True:
        perimeter = (2*d + 4) * (2*t + 1) + (4 if bonus <= 3 else 0)
        area = (d + 1) * t**2 + interior_area(t, d, 3*d + bonus, alpha)
        if perimeter**2 >= 4 * PI_LO**2 * area:
            return d
        d += 1


def layer_counts():
    alpha = {}
    print('t | first possible d for bonuses 1 to 6 | alpha')
    for i in range(9, 2, -1):
        t = BASE - i
        costs = [first_possible(t, bonus, alpha) for bonus in range(1, 7)]
        alpha[t] = max(F(bonus, d) for bonus, d in enumerate(costs, 1))
        print(t, costs, alpha[t])

    counts = [1, 3, 7]
    area = sum(n * (BASE-j)**2 for j, n in enumerate(counts))
    print('level | lower bound on level size | first permitted outer d | cumulative area / pi')
    for i in range(3, 11):
        t = BASE - i
        v = sum(counts)
        n = ceil(F(v+4, 2))
        while True:
            d_total = 2*n - v - 4
            for d_outer in range(d_total + 1):
                h = 2*d_outer + 4
                perimeter = h * (2*BASE - 1)
                if t in alpha:
                    # Lower bound on e_outer - 3*d_outer.
                    g = 3*(v + 4 - n) - alpha[t]*(d_total - d_outer)
                    if g > 6:
                        continue
                    missing = min(h//2, (6-g) // 3)
                    perimeter = min(perimeter, h*(2*t+1) + 4*(i//2)*missing)
                # Coefficients of the necessary area comparison at BASE + x.
                bound = BASE + perimeter/(2*PI_LO)
                slope = 1 + h/PI_LO
                if (bound**2 >= area + n*t**2 or
                        bound*slope > sum(m*(BASE-j) for j,m in enumerate(counts)) + n*t or
                        slope**2 > v+n):
                    break
            else:
                n += 1
                continue
            break
        counts.append(n)
        area += n * t**2
        print(i, n, d_outer, area)
    return counts


def verify():
    counts = layer_counts()
    # Coefficients in ascending powers of x = R - BASE >= 0.
    H = 21*BASE - 110
    L = 2*BASE - 1
    # Upper estimate H^2 - (12/35)*L*(H-L), expanded at BASE.
    upper = [H*H - L*(H-L)*F(12,35), 42*H - (2*(H-L) + 19*L)*F(12,35), F(441) - F(38*12, 35)]
    lower = [sum(n*(BASE-i)**2 for i, n in enumerate(counts)),
             sum(2*n*(BASE-i) for i, n in enumerate(counts)), sum(counts)]
    diff = [a-b for a, b in zip(lower, upper)]
    if not all(c > 0 for c in diff):
        raise ArithmeticError('No contradiction')
    print('Counts:', counts)
    print('Area difference coefficients:', ', '.join(map(str, diff)))
    print('PASS: no packing has largest radius >= 11.35')


if __name__ == '__main__':
    verify()
