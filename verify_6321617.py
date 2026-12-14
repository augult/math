"""Finite construction for Erich Friedman's Math Magic problem 29.
Run with Python 3.8+ and no packages: python3 verify_6321617.py
https://erich-friedman.github.io/mathmagic/0518.html
https://erich-friedman.github.io/mathmagic/unsolved.html

Distances in this file are in millionths of the original unit.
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
    (1, 99716197303, -7528611782),  # 2
    (1, 63685613207, 77098266326),  # 3
    (1, 53630134897, -84402657724),  # 4
    (2, 49823881496, -4192950355),  # 5
    (2, 3, 0, -1),  # 6
    (2, 4, 0, 1),  # 7
    (3, 3867885884, 7381321239),  # 8
    (4, 16063034272, -47349539913),  # 9
    (3, -40454312347, 91451892340),  # 10
    (4, -13534746765, -21019291853),  # 11
    (5, 99816654719, -6052721754),  # 12
    (5, 6, 0, -1),  # 13
    (5, 7, 0, 1),  # 14
    (6, 42546823163, 26263431587),  # 15
    (7, 12654112024, -10846715017),  # 16
    (6, 8, 0, -1),  # 17
    (7, 9, 0, 1),  # 18
    (8, 58185476599, 81329270948),  # 19
    (9, 51721834909, -85585348008),  # 20
    (8, 10, 0, -1),  # 21
    (9, 11, 0, 1),  # 22
    (10, 11, 1, -1),  # 23
    (10, -4801600729, -6810952568),  # 24
    (11, -51289352709, 85845222923),  # 25
    (12, 49993333511, 816458499),  # 26
    (12, 60885452982, 79328189285),  # 27
    (12, 55722188958, -83036363467),  # 28
    (13, 79402135627, -60788986320),  # 29
    (14, 87306602734, 48760200155),  # 30
    (13, 99603729767, 8893650346),  # 31
    (14, 48647593276, -11550396895),  # 32
    (13, 15, 0, -1),  # 33
    (14, 16, 0, 1),  # 34
    (15, 96498177327, 26231694046),  # 35
    (16, 94178100483, -33622691585),  # 36
    (15, 17, 0, -1),  # 37
    (16, 18, 0, 1),  # 38
    (17, -2658446891, 33227154125),  # 39
    (18, -9238441213, -99572341561),  # 40
    (17, -45414450885, -20917161634),  # 41
    (18, -83265156553, 55379722861),  # 42
    (19, 85503911173, -51856351338),  # 43
    (20, 97052534359, 24099908186),  # 44
    (19, 28684431361, 16979826519),  # 45
    (20, 78679211066, -61721809323),  # 46
    (21, 71305032356, 70111285545),  # 47
    (22, 79695486852, -60403885433),  # 48
    (21, -9752657386, 49039633705),  # 49
    (22, 14219710227, -98983836262),  # 50
    (21, 23, 0, -1),  # 51
    (22, 23, -1, 1),  # 52
    (23, -41475662825, -90993238173),  # 53
    (24, -39523028187, 91858207271),  # 54
    (25, -41068161029, -91177881911),  # 55
    (24, -1631060213, -1813417370),  # 56
    (25, -61623392625, 78756317089),  # 57
    (24, -99003177985, 14084415103),  # 58
    (25, -49908822020, 3018192269),  # 59
    (19, -10550756002, 31619498081),  # 60
    (20, -36382253755, -93146828243),  # 61
    (41, -14192967797, -47943296352),  # 62
    (41, -93564770819, 35293535692),  # 63
    (41, 95775702637, -28757864740),  # 64
    (42, -1955954881, 19904126218),  # 65
    (42, -31906316651, -9648734056),  # 66
    (42, 99038919049, 13830853684),  # 67
    (53, -21610781345, -12568775981),  # 68
    (53, -337862255, -448849431),  # 69
    (53, 41428359293, -91014784768),  # 70
    (54, -83138925961, -55569047050),  # 71
    (54, -21939729957, -44929369564),  # 72
    (54, -14853841300, 13392662119),  # 73
    (51, 79449461, 5554987427),  # 74
    (51, -7227913765, -99738444256),  # 75
    (51, -38514128160, 92285762347),  # 76
    (39, 94762086985, -31939738106),  # 77
    (39, -40723344781, 29010501372),  # 78
    (39, 99140168914, 13085369991),  # 79
    (55, -16212070693, 19030732089),  # 80
    (55, -49364525129, 7946298432),  # 81
    (55, 21343020511, -45215876365),  # 82
    (52, 15667525293, -98765017345),  # 83
    (52, -29731429629, -95477966527),  # 84
    (52, 56802644845, -82301029997),  # 85
    (40, 99104159986, 13355353737),  # 86
    (40, -23763342047, -7765537635),  # 87
    (40, 46838185880, -17498123999),  # 88
    (48, 1995826007, -99980081409),  # 89
    (48, 16065733818, 47348624023),  # 90
    (48, 49069317946, -9602189143),  # 91
    (34, 96648547001, -25672132024),  # 92
    (34, 72551993561, -68820115013),  # 93
    (34, 97364497758, 22806897559),  # 94
    (30, 89611651676, -44381886889),  # 95
    (30, -4300558478, 2550528725),  # 96
    (30, -47872065317, 87796727515),  # 97
    (33, 48297125660, 12937838033),  # 98
    (33, 67019110891, 74218857276),  # 99
    (33, 9556180183, -2946085591),  # 100
    (58, -37747889565, -92601818737),  # 101
    (58, 6387590851, -12778118632),  # 102
    (58, -25864386479, 21027235272),  # 103
    (29, 92717332324, 37463265831),  # 104
    (29, -10824502599, -12673118056),  # 105
    (29, -48190525329, -13329413660),  # 106
    (47, -3573241428, 13831615175),  # 107
    (47, 10593465869, -31605214633),  # 108
    (47, -39732577315, 30353291418),  # 109
    (32, 99086381139, -13486625698),  # 110
    (32, 22366644362, -24715265143),  # 111
    (32, 86316604101, 50492017750),  # 112
    (31, 99788284746, 6503708749),  # 113
    (31, 72595546640, 68774171083),  # 114
    (31, 16184259553, -11750308197),  # 115
    (59, -81575230559, 57840139689),  # 116
    (59, -99371681093, -11192363320),  # 117
    (59, -24222581215, 97021990081),  # 118
    (50, 28491050397, -95855412196),  # 119
    (50, -21928232977, -44934981902),  # 120
    (50, 85003657521, -52672366645),  # 121
    (56, -86271765481, -50568591841),  # 122
    (56, 87265236175, -48834194529),  # 123
    (56, -26456979477, -96436654012),  # 124
    (44, 98439213077, -17598901351),  # 125
    (44, 75058013305, 66077943663),  # 126
    (44, 53362609580, -84572051523),  # 127
    (49, -5440764383, 99851880718),  # 128
    (49, 37467587231, 33108607749),  # 129
    (49, -26683541774, 19977480059),  # 130
    (57, -59132068367, 80643651273),  # 131
    (57, 93570674275, 35277881396),  # 132
    (57, 28571648658, 95831419133),  # 133
    (43, 98046030743, 19671701897),  # 134
    (43, 70502144945, -70918598112),  # 135
    (43, 15221226236, 29655107199),  # 136
    (27, 40384139435, 29480862981),  # 137
    (27, 96647985321, -25674246502),  # 138
    (27, 367112215, 6239208974),  # 139
    (38, 53903764195, -84228167531),  # 140
    (38, 99995989359, -895607114),  # 141
    (38, -11545586410, -31269962353),  # 142
    (28, 80437866443, -59411696172),  # 143
    (28, -1731217929, -33288346243),  # 144
    (28, 18821787205, 6763159499),  # 145
    (26, 99612821194, -8791237331),  # 146
    (26, 16380788375, 18885702852),  # 147
    (26, 52221110301, -85281625447),  # 148
    (60, 31642046824, 94861904223),  # 149
    (60, -35782811229, 34922634788),  # 150
    (60, 99858346916, 5320766041),  # 151
    (61, 2431789699, -99970427622),  # 152
    (61, 94042877914, -33999075189),  # 153
    (61, -82689267015, -56235977101),  # 154
    (36, 50520777383, -86299774349),  # 155
    (36, 99996120149, -880883168),  # 156
    (36, -51327420731, -85822467228),  # 157
    (37, 52972597228, 84816884775),  # 158
    (37, 99443569905, -10534533907),  # 159
    (37, -23987259333, 43870393088),  # 160
    (46, 18412753147, -27786356952),  # 161
    (46, -52635616403, -85026418753),  # 162
    (46, 99913709129, 4153399593),  # 163
    (45, 79648780327, 60465459499),  # 164
    (45, -50499162221, 86312424453),  # 165
    (45, 88121085737, -47272341264),  # 166
    (35, 63285435094, 77427086377),  # 167
    (35, -43807838831, 89893677514),  # 168
    (35, 97008064564, -24278290911),  # 169
]

# Closed intervals with endpoints in integer multiples of 1/Q.
UNIT = 1_000_000
Q = 10**30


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
    radii = [6_321_617]
    edges = set()
    ids = {(0, j): 0 for j in range(3)}

    def insert(z, parents):
        i = len(centers)
        centers.append(z)
        radii.append(radii[parents[0]] - UNIT)
        require(radii[i] > 0, 'invalid radius')
        for b in parents:
            require(radii[b] == radii[i] + UNIT and (b, i) not in edges, 'invalid edge')
            edges.add((b, i))
        return i

    for a, rule in enumerate(PLAN[1:], 1):
        for j in range(3):
            b = ids[rule[0], j]
            d = 2 * radii[b] - UNIT
            if len(rule) == 3:
                _, x, y = rule
                z = step(centers[b], x, y, j, d)
                ids[a, j] = insert(z, [b])
            else:
                _, c, k, s = rule
                other = ids[c, (j + k) % 3]
                z = intersection(centers[b], centers[other], s, d)
                ids[a, j] = insert(z, [b, other])

    return centers, radii, edges


def verify():
    centers, radii, edges = construct()
    counts = Counter(radii)
    expected = [1, 3, 9, 21, 42, 108, 324]
    require(counts == {6_321_617 - k * UNIT: n for k, n in enumerate(expected)}, counts)
    degree = Counter(b for b, i in edges)
    for i, r in enumerate(radii):
        require(degree[i] == (3 if r > UNIT else 0), ('wrong child count', i))
    separated = 0
    for i, j in combinations(range(len(centers)), 2):
        lo, hi = norm2(difference(centers[i], centers[j]))
        d = radii[i] + radii[j]
        if (i, j) in edges:
            # Consistency check only. Exact equality follows from the construction.
            require(lo <= d * d * Q <= hi, ('inconsistent contact', i, j))
        else:
            # A gap above 0.4 scaled units exceeds 0.0000004 original units.
            require(lo * 25 > (5 * d + 2)**2 * Q, ('separation failed', i, j))
            separated += 1
    print('Circles:', len(centers))
    print('Parents with exactly three required contacts:', len(degree))
    print('Exact tangencies by construction:', len(edges))
    print('Pairs certified to have clearance > 0.0000004:', separated)
    print('Total pairs checked:', separated + len(edges))
    print('PASS')


if __name__ == '__main__':
    verify()
