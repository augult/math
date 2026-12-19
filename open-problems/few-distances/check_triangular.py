"""Exact constructive certificates; Python 3 standard library only."""
from itertools import combinations, product
from collections import Counter
from math import comb

def Q(a,b):
    return a*a + a*b + b*b

def profile(points):
    assert len(set(points)) == len(points)
    counts = Counter(Q(a-c,b-d) for (a,b),(c,d) in combinations(points,2))
    assert 0 not in counts and sum(counts.values()) == comb(len(points),2)
    return len(points),len(counts)

def rows(start, ranges):
    return [(a,b) for b,(lo,hi) in enumerate(ranges,start) for a in range(lo,hi+1)]

P41=rows(-6,[(3,4),(1,5),(-1,6),(-3,7),(-3,6),(-4,6),(-4,5),(-5,5),(-5,4),(-6,4),(-6,3),(-5,1),(-4,-1),(-3,-3)])

# axially parametrized lattice: physical point (a+b/2, b*sqrt(3)/2)
P25=rows(-4,[(2,3),(0,4),(-2,5),(-3,4),(-3,4),(-4,3),(-4,3),(-5,2),(-4,1),(-3,-1)])
P31=rows(-5,[(2,3),(0,4),(-2,5),(-3,5),(-3,5),(-4,4),(-4,4),(-5,3),(-5,3),(-5,1),(-4,-1),(-3,-3)])
B=list(product(range(-24,25),repeat=2))
# Any integer in either disk lies in B: Q(u,v)>=3*max(u*u,v*v)/4.
H11=[(a,b) for a,b in B if max(abs(a),abs(b),abs(a+b))<=11]
H1112=[(a,b) for a,b in B if -12<=a<=11 and 0<=b<=23 and 0<=a+b<=23]
D129=[(a,b) for a,b in B if Q(6*a-1,6*b-2)<=3997]
D138=[(a,b) for a,b in B if Q(a,b)<=117]
for name,P,want in [('P25',P25,(64,25)),('P41',P41,(111,41)),('P31',P31,(81,31)),('H11',H11,(397,129)),
                    ('D129',D129,(402,129)),('H1112',H1112,(432,138)),('D138',D138,(433,138))]:
    got=profile(P)
    assert got==want,(name,got,want)
    print(f'{name}: {got[0]} points, {got[1]} distinct positive distances')
