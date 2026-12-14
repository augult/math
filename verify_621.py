"""Finite construction for Erich Friedman's Math Magic problem 29.
Run with Python 3.8+ and no packages: python3 verify_621.py
https://erich-friedman.github.io/mathmagic/0518.html
https://erich-friedman.github.io/mathmagic/unsolved.html

Distances in this file are in hundredths of the original unit.
The exact construction is specified by the data and the formulas below.
Intervals only certify inequalities. Tangencies follow algebraically.
"""
from collections import Counter
from itertools import combinations
from math import isqrt

# Each of three sectors uses this same list. Entry a specifies circle a.
# (b,x,y): move from b along vector (x,y) in the sector's local axes.
# (b,c,k,s): intersect the equal-distance loci about b and c, with c
# taken k sectors ahead. Sign s chooses the side of the directed line bc.
PLAN = [
    None,
    (0, 1, 0),  # 1
    (1, 3337, 192),  # 2
    (1, 2843, 4327),  # 3
    (1, 5291, -6442),  # 4
    (2, 6111, 244),  # 5
    (2, 3, 0, -1),  # 6
    (2, 4, 0, 1),  # 7
    (3, 1708, 4119),  # 8
    (4, 3006, -9715),  # 9
    (3, -3764, 6829),  # 10
    (4, -3919, -5788),  # 11
    (5, 8792, 137),  # 12
    (5, 6, 0, -1),  # 13
    (5, 7, 0, 1),  # 14
    (6, 3884, 2869),  # 15
    (7, 8773, -5555),  # 16
    (6, 8, 0, -1),  # 17
    (7, 9, 0, 1),  # 18
    (8, 5746, 8387),  # 19
    (9, 7383, -6655),  # 20
    (8, 10, 0, -1),  # 21
    (9, 11, 0, 1),  # 22
    (10, 11, 1, -1),  # 23
    (10, -414, -619),  # 24
    (11, -8093, 9775),  # 25
    (12, 6069, 26),  # 26
    (12, 3247, 3087),  # 27
    (12, 937, -856),  # 28
    (13, 2782, -1891),  # 29
    (14, 9991, 6851),  # 30
    (13, 6949, 967),  # 31
    (14, 2909, -360),  # 32
    (13, 15, 0, -1),  # 33
    (14, 16, 0, 1),  # 34
    (15, 7704, 2083),  # 35
    (16, 4243, -1473),  # 36
    (15, 17, 0, -1),  # 37
    (16, 18, 0, 1),  # 38
    (17, 421, 775),  # 39
    (18, 1203, -1333),  # 40
    (17, 19, 0, -1),  # 41
    (18, 20, 0, 1),  # 42
    (19, 6693, -2221),  # 43
    (20, 8971, 3546),  # 44
    (19, 5971, 2558),  # 45
    (20, 8202, -3317),  # 46
    (21, 9299, 9968),  # 47
    (22, 7692, -4415),  # 48
    (21, -244, 3653),  # 49
    (22, 1371, -4225),  # 50
    (21, 23, 0, -1),  # 51
    (22, 23, -1, 1),  # 52
    (23, -3603, -7492),  # 53
    (24, -856, 2039),  # 54
    (25, -246, -875),  # 55
    (24, -2722, -4809),  # 56
    (25, -2973, 7084),  # 57
    (24, 1791, -5012),  # 58
    (25, 5071, 7488),  # 59
]
# One terminal direction for each parent numbered 26 through 59.
DIRECTIONS = [
    (50, 1),  # 26
    (11, 36),  # 27
    (25, -47),  # 28
    (23, 2),  # 29
    (19, -1),  # 30
    (36, 7),  # 31
    (36, -7),  # 32
    (17, 3),  # 33
    (11, -4),  # 34
    (28, 29),  # 35
    (31, -26),  # 36
    (15, 7),  # 37
    (8, -5),  # 38
    (15, 7),  # 39
    (11, -4),  # 40
    (20, 23),  # 41
    (10, -7),  # 42
    (19, 3),  # 43
    (49, 6),  # 44
    (29, 43),  # 45
    (17, -21),  # 46
    (15, 7),  # 47
    (29, 1),  # 48
    (1, 29),  # 49
    (3, -17),  # 50
    (3, 13),  # 51
    (25, -49),  # 52
    (3, -43),  # 53
    (-44, -41),  # 54
    (3, -17),  # 55
    (-47, -26),  # 56
    (-49, 6),  # 57
    (-10, -7),  # 58
    (-13, 3),  # 59
]

# Closed intervals with endpoints in integer multiples of 1/Q.
Q = 10**24


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def point(n):
    return (n * Q, n * Q)


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def neg(a):
    return (-a[1], -a[0])


def mul(a, b):
    products = [x * y for x in a for y in b]
    return (min(products) // Q, -((-max(products)) // Q))


def div(a, b):
    require(b[0] > 0, 'nonpositive denominator')
    ratios = [(x * Q, y) for x in a for y in b]
    return (min(x // y for x, y in ratios), max(-((-x) // y) for x, y in ratios))


def root(a):
    require(a[0] > 0, 'nonpositive radicand')
    return (isqrt(a[0] * Q), isqrt(a[1] * Q) + 1)


def add(u, v):
    return (plus(u[0], v[0]), plus(u[1], v[1]))


def scale(t, u):
    return (mul(t, u[0]), mul(t, u[1]))


def turn(u):
    return (neg(u[1]), u[0])


def difference(u, v):
    return add(u, (neg(v[0]), neg(v[1])))


def norm2(u):
    return plus(mul(u[0], u[0]), mul(u[1], u[1]))


def rotate(u, j):
    # Rotation through 120*j degrees, j in {0,1,2}.
    if j == 0:
        return u
    t = root(point(3))
    return scale(div(point(1), point(2)),
                 add(scale(point(-1), u), scale(t if j == 1 else neg(t), turn(u))))


def step(u, x, y, j, d):
    # Rotation preserves lengths, so this displacement has length d.
    w = rotate((point(x), point(y)), j)
    return add(u, scale(div(point(d), root(point(x * x + y * y))), w))


def intersection(u, v, s, d):
    # M + s * perp(v-u) * sqrt(d^2/|v-u|^2 - 1/4).
    # Pythagoras gives squared distance d^2 from both u and v.
    require(s in (-1, 1), 'invalid choice of intersection')
    w = difference(v, u)
    h = root(plus(div(point(d * d), norm2(w)), div(point(-1), point(4))))
    mid = scale(div(point(1), point(2)), add(u, v))
    return add(mid, scale(h if s == 1 else neg(h), turn(w)))


def construct():
    centers = [(point(0), point(0))]
    radii = [621]
    edges = set()
    ids = {(0, j): 0 for j in range(3)}

    def insert(z, parents):
        i = len(centers)
        centers.append(z)
        radii.append(radii[parents[0]] - 100)
        require(radii[i] > 0, 'invalid radius')
        for b in parents:
            require(radii[b] == radii[i] + 100 and (b, i) not in edges, 'invalid edge')
            edges.add((b, i))
        return i

    for a, rule in enumerate(PLAN[1:], 1):
        for j in range(3):
            b = ids[rule[0], j]
            d = 2 * radii[b] - 100
            if len(rule) == 3:
                _, x, y = rule
                z = step(centers[b], x, y, j, d)
                ids[a, j] = insert(z, [b])
            else:
                _, c, k, s = rule
                other = ids[c, (j + k) % 3]
                z = intersection(centers[b], centers[other], s, d)
                ids[a, j] = insert(z, [b, other])

    # Circle numbers 26 to 59 each get three terminal circles.
    # Rotate (x,y) by 0 or by angles with cosine 35/37 and sine +/-12/37.
    for a, (x, y) in enumerate(DIRECTIONS, 26):
        for j in range(3):
            b = ids[a, j]
            for t in (-12, 0, 12):
                z = step(centers[b], 35 * x - t * y, 35 * y + t * x, j, 2 * radii[b] - 100)
                insert(z, [b])
    return centers, radii, edges


def verify():
    centers, radii, edges = construct()
    counts = Counter(radii)
    require(counts == {621: 1, 521: 3, 421: 9, 321: 21, 221: 42, 121: 102, 21: 306}, counts)
    degree = Counter(b for b, i in edges)
    for i, r in enumerate(radii):
        require(degree[i] == (3 if r > 100 else 0), ('wrong child count', i))
    separated = 0
    for i, j in combinations(range(len(centers)), 2):
        lo, hi = norm2(difference(centers[i], centers[j]))
        d = radii[i] + radii[j]
        if (i, j) in edges:
            # Consistency check only. Exact equality follows from the construction.
            require(lo <= d * d * Q <= hi, ('inconsistent contact', i, j))
        else:
            # An excess of 29/100 in scaled units is 0.0029 in original units.
            require(lo * 10000 > (100 * d + 29)**2 * Q, ('separation failed', i, j))
            separated += 1
    print('Circles:', len(centers))
    print('Parents with exactly three required contacts:', len(degree))
    print('Exact tangencies by construction:', len(edges))
    print('Pairs certified to have clearance > 0.0029:', separated)
    print('Total pairs checked:', separated + len(edges))
    print('PASS')


if __name__ == '__main__':
    verify()
