#!/usr/bin/env python3
"""Rational checks for UPPER_946.md (Python 3.8+, standard library only).

Assumes the geometric arguments in that file and the two-share theorem.
Run verify_two_shares.py as well. This script checks area comparisons as
quadratics on the entire half-line R >= 473/50, not at a sample of radii.
"""
from fractions import Fraction as F
from math import ceil

BASE = F(473, 50)
PI_LO = F(157, 50)
MIN_FRACTION = F(3, 20)  # 54 degrees as a fraction of a turn


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def coefficients(fn):
    # Recover the constant, linear and quadratic coefficients at BASE.
    a, b, c = (fn(BASE+x) for x in range(3))
    q = (c-2*b+a)/2
    z = (a, b-a-q, q)
    require(a > 0 and min(z) >= 0, ('nonpositive comparison', z))
    return z


def area(r, counts):
    return sum(n*(r-i)**2 for i, n in enumerate(counts))


def subtree(roots, depth):
    # For three roots, use the additional contracted ancestor vertex.
    counts = [roots]
    for i in range(1, depth+1):
        p = sum(counts)
        n = ceil(F(p+(4 if roots == 1 else 5), 2))
        if i == 2:
            n = max(7, n)
        counts.append(n)
    return counts


def reserve(s, m):
    # The apex can take at most one full turn. All other vertices have
    # radius >= s+1. The sum of vertex angles is m-1 full turns.
    indices = list(range(m+1))+list(range(1, m))
    result = MIN_FRACTION*sum((s+j)**2 for j in indices)
    extra = m-1-2*m*MIN_FRACTION
    apex = min(extra, 1-MIN_FRACTION)
    return result+apex*s**2+(extra-apex)*(s+1)**2


def cycle_margin(j, m, i, counts):
    def difference(R):
        s = R-j
        perimeter = 2*m*(2*s+m)
        return area(R-i, counts)+reserve(s, m)-(perimeter/(2*PI_LO))**2

    return coefficients(difference)


def cycle_checks():
    one = subtree(1, 5)
    three = subtree(3, 5)
    short = subtree(1, 2)
    require(one == [1, 3, 7, 8, 12, 18], one)
    require(three == [3, 4, 7, 10, 15, 22], three)
    require(short == [1, 3, 7], short)
    # (A) One level-i disk inside an older or same-level cycle.
    cases = [(j, m, i, one) for i in range(2, 5)
             for j in range(2, i+1) for m in range(2, j+1)]
    # (B) One level-4 disk, (C) three such disks, (D) one level-5 disk.
    cases.extend((5, m, 4, one) for m in (2, 3, 4))
    cases.append((5, 5, 4, three))
    cases.extend((5, m, 5, short) for m in (2, 3))
    mins = [cycle_margin(*case)[0] for case in cases]
    print('Cycle comparisons:', len(cases))
    print('Smallest constant margin:', min(mins))


def constants():
    # 54-degree bound, and elementary constants used in the proof.
    require(5 < F(9, 4)**2 and (5-F(9, 4))/8 > F(7, 12)**2,
            'cos(54 degrees) > 7/12')
    r = BASE-3  # smallest possible cycle top with two smaller neighbors
    require(1-2*((r-1)/(2*r-1))**2 < F(7, 12), 'top angle')
    r = BASE-4  # smallest intermediate radius
    require(F(1, 2)+F(3, 2)/(4*r*r-1) < F(7, 12), 'intermediate angle')
    # Power-basis terms at z >= 2*(BASE-7)+1 for the quadrilateral test.
    z = 2*(BASE-7)+1
    require(z > 5 and z**3-7*z**2+7*z+3 > 0 and
            3*z**2-14*z+7 > 0 and 3*z-7 > 0, 'quadrilaterals')
    require(27 < (2*PI_LO*F(29, 35))**2 and PI_LO > 3, 'projection')


def lower_counts():
    require(BASE-3 >= F(323, 50), 'two-share theorem applicable')
    # Try both 8 and 9 at level two. In the bound for n5 the negative
    # term -n2 is kept with the corresponding lower bounds at levels 3,4.
    possible = []
    for n2 in (8, 9):
        n3 = 2*n2+3
        n4 = 2*n3+n2
        n5 = 2*n4+n3-n2-12
        possible.append([1, 3, n2, n3, n4, n5])
    counts = list(map(min, zip(*possible)))
    for _ in range(2):
        counts.append(ceil(F(3*sum(counts)+10, 5)))
    return counts


def main():
    constants()
    cycle_checks()
    counts = lower_counts()

    def deficit(R):
        h, l = 15*R-56, 2*R-1
        limit = h*h-F(12, 35)*l*(h-l)-l*l/4
        return area(R, counts)-limit

    print('Counts through level seven:', counts)
    print('Final area difference coefficients:', ', '.join(map(str, coefficients(deficit))))
    print('PASS: no packing with R >= 473/50, subject to the geometric lemmas.')


if __name__ == '__main__':
    main()
