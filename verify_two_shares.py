#!/usr/bin/env python3
"""Integer interval checks for two_shares.md. Python 3.8+, no dependencies.

Q is one unit of length, P is pi radians, U is pi/2. All bounds round
outward. The geometric deductions are in the accompanying proof, not
formalized by this program.
"""
from bisect import bisect_left, bisect_right
from functools import lru_cache
from math import isqrt

Q = 10**22
P = 2**17
U = P//2


def up(a, b):
    return -((-a)//b)


T = up(25*Q, 198)          # 1/f
T_CORNER = up(25*Q, 148)   # 1/h


def sine_table():
    # Bound cos(pi/P) and sin(pi/P) by half angles from pi/2.
    lo = hi = 0
    n = 2
    while n < P:
        p = isqrt(Q*(Q+lo)//2)
        q = 1+isqrt(Q*(Q+hi)//2)
        m = isqrt(Q*(Q-hi)//2)
        M = 1+isqrt(Q*(Q-lo)//2)
        lo, hi, n = p, q, 2*n
    # Propagate the sine and cosine of k*pi/P in the first quadrant.
    s = S = 0
    c = C = Q
    low, high = [0], [0]
    for _ in range(1, U):
        s, S, c, C = ((s*p+c*m)//Q, up(S*q+C*M, Q),
                      (c*p-S*M)//Q, up(C*q-s*m, Q))
        if not (low[-1] <= s <= S <= Q and high[-1] <= S and 0 <= c <= C):
            raise ArithmeticError("sine table")
        low.append(s)
        high.append(S)
    low.append(Q)
    high.append(Q)
    return low, high


LO, HI = sine_table()


def asin_low(a, b):
    if not 0 <= a <= b or b == 0:
        raise ArithmeticError(('asin_low', a, b))
    return bisect_right(HI, Q*a//b)-1


def asin_high(a, b):
    if not 0 <= a <= b or b == 0:
        raise ArithmeticError(('asin_high', a, b))
    return bisect_left(LO, up(Q*a, b))


def acos_low(a, b):
    if not -b <= a <= b or b == 0:
        raise ArithmeticError(('acos_low', a, b))
    return U-asin_high(a, b) if a >= 0 else U+asin_low(-a, b)


def acos_high(a, b):
    if not -b <= a <= b or b == 0:
        raise ArithmeticError(('acos_high', a, b))
    return U-asin_low(a, b) if a >= 0 else U+asin_high(-a, b)


def clipped_acos_low(a, b):
    if b <= 0:
        raise ArithmeticError('acos denominator')
    if a >= b:
        return 0
    if a <= -b:
        return P
    return acos_low(a, b)


def parameters(t):
    # With one step normalized to 1, preceding and next steps are D,H.
    # Lower bounds on both pairs of angular spacings at maximum t.
    D, H = Q+2*t, Q-2*t
    s = 2*asin_low(Q-t, 2*Q)
    mu = acos_low(D*Q+3*t*t, 2*D*Q)
    s0 = 2*asin_low(H-t, 2*H)
    mu0 = acos_low(H*Q+3*t*t, 2*H*Q)
    return D, H, s, mu, s0, mu0


def endpoint(v, d, h, mu):
    # Lower bound B_{d,h}(v), with v and d/h bounded above.
    if v >= P:
        return mu
    if v <= 0:
        raise ArithmeticError(('gap', v))
    w = up(v, 2)
    return max(mu, U-w+clipped_acos_low(d*HI[w], Q*h))


def cover(fn, u, v, b, B, depth=0):
    # Covers closed rectangles, including all subdivision boundaries.
    if fn(u, v, b, B):
        return 1
    if depth > 40:
        raise ArithmeticError(('unverified rectangle', u, v, b, B))
    if (v-u)*P*3 > (B-b)*Q:
        z = (u+v)//2
        return cover(fn, u, z, b, B, depth+1)+cover(fn, z, v, b, B, depth+1)
    if B-b < 2:
        raise ArithmeticError(('angle resolution', u, v, b, B))
    z = (b+B)//2
    return cover(fn, u, v, b, z, depth+1)+cover(fn, u, v, z, B, depth+1)


def budgets(u, v, b, B):
    # 1/f in [u,v]; half-angle at S in [b,B].
    D, _, s, mu, _, _ = parameters(v)
    if B < asin_low(Q+3*u, 2*Q+4*u) or b > P-s-mu:
        return True
    a = asin_high((Q+2*u)*HI[B], (Q+4*u)*Q)
    if not (20*(2*P-2*s-mu)+25*a-15*b < 421*P//18 and
            24*(P-s-mu)+25*a-23*b < 159*P//18 and
            180*(a+B) < 121*P):
        return False

    # Try y <= a+b-24 degrees. Show q < 2 cos(theta).
    Y = a+B-(2*P)//15
    if Y < 2*asin_low(Q+v, 2*D):
        return True
    A = 2*P-2*b-2*s-mu
    if A < mu:
        return True
    W = A-U+up(Y, 2)
    if W <= 0:
        return True
    if W >= U or Y >= P:
        return False
    return D*HI[up(Y, 2)] < Q*LO[U-W]


def corner(u, v, b, B, steep=False):
    # Now 1/h in [u,v]; corner angle w in [b,B].
    D, H, s, mu, s0, mu0 = parameters(v)
    if B < 2*asin_low(Q+v, 2*D):
        return True
    K = (P+up(19*P, 72)-6*b//5) if steep else P+up(8*P, 45)-b
    A = K-s
    if A < mu:
        return True
    W = A-U+up(B, 2)
    if W <= 0:
        return True
    if W >= U:
        return False
    q = up(2*D*HI[up(B, 2)], Q)
    M2 = Q*Q+q*q-2*q*LO[U-W]
    if M2 < Q*Q:
        return True
    M = 1+isqrt(M2)
    j = Q-v
    ell = max(j, min(Q, (Q+2*u)*LO[b//2]//Q))
    if M >= j+H:
        return False

    def angle(x, y, z):
        return acos_high(x*x+y*y-z*z, 2*x*y)

    first = angle(Q, j, D)+angle(Q, ell, D)
    if first+max(angle(H, j, Q)+angle(H, ell, M),
                 angle(H, ell, Q)+angle(H, j, M)) >= 2*P:
        return False

    def cone(c, C, depth):
        # c <= alpha <= C gives beta <= K-c and theta <= W.
        W = C-U+up(B, 2)
        if W <= 0:
            return True
        M2 = Q*Q+q*q-2*q*LO[U-W]
        if M2 < Q*Q:
            return True
        M = 1+isqrt(M2)
        lower = min(P-2*W+mu0,
                    P-W-asin_high(HI[W], M)+acos_low(M*M-2*v*Q+3*v*v, 2*M*H))
        gap = K-c
        if gap < P and lower+endpoint(gap, Q, H, mu0)+2*s0 > 2*P:
            return True
        if depth == 0:
            return False
        mid = (c+C)//2
        return cone(c, mid, depth-1) and cone(mid, C, depth-1)

    return cone(mu, A, 8)


# Nonshared case, using units of f. Angles in lower bounds are rounded
# DOWN and angles in upper bounds UP.
C32 = (8*P)//45
BUDGET = up(421*P, 360)
SMALL = up(301*P, 360)


@lru_cache(maxsize=16384)
def fan_constants(t):
    d, h, s, mu, s0, mu0 = parameters(t)
    k = Q-4*t
    s1 = 2*asin_low(k-t, 2*k)
    mu1 = acos_low(h*k+3*t*t, 2*h*k)
    return d, h, k, s, mu, s0, mu0, s1, mu1, 2*asin_low(Q+t, 2*d)


@lru_cache(maxsize=16384)
def sin_floor(x):
    x %= 2*P
    if x > P:
        return -HI[min(x-P, 2*P-x)]
    return LO[min(x, P-x)]


def sine(x, y):
    # Endpoints plus extrema at -pi/2 or pi/2 modulo 2*pi.
    a = min(sin_floor(x), sin_floor(y)) if (x+U-1)//(2*P) == (y+U)//(2*P) else -Q
    b = -min(sin_floor(-x), sin_floor(-y)) if (x-U-1)//(2*P) == (y-U)//(2*P) else Q
    return a, b


def vector(a, b):
    return (*sine(a+U, b+U), *sine(a, b))


def relative(p, f):
    return p[0]-f[1], p[1]-f[0], p[2]-f[3], p[3]-f[2]


def too_close(p, r):
    return max(abs(p[0]), abs(p[1]))**2+max(abs(p[2]), abs(p[3]))**2 < r*r


def blocked(diff, m, step, origin):
    # Return an open arc forbidden for EVERY obstacle position in diff
    # and every step and reference angle in the given intervals.
    x, X, y, Y = diff
    u, v = (x+X)//2, (y+Y)//2
    error = 1+isqrt((X-u)**2+(Y-v)**2)
    m -= error
    if m <= 0:
        return None
    d2 = u*u+v*v
    r = isqrt(d2)
    a, b = step
    if r == 0 or r >= b+m:
        return None

    def cap(s):
        w = d2+s*s-m*m
        return clipped_acos_low(w, 2*s*(r if w >= 0 else r+1))

    half = min(cap(a), cap(b))
    if not half:
        return None
    if abs(u) >= abs(v):
        p, q = asin_low(abs(v), r+1), asin_high(abs(v), r)
    else:
        p, q = U-asin_high(abs(u), r), U-asin_low(abs(u), r+1)
    if u < 0:
        p, q = P-q, P-p
    if v < 0:
        p, q = -q, -p
    # Clockwise from the inward parent ray, with bearing uncertainty.
    x0 = origin[1]+P-p-half
    x1 = origin[0]+P-q+half
    if x0 >= x1:
        return None
    shift = x0//(2*P)
    return x0-shift*(2*P), x1-shift*(2*P)


def fan(t, y, u, v, w, depth=0):
    # Boxes in (1/f, y, theta, psi, w), theta <= psi.
    lo, hi = t
    D, H, K, s, mu, s0, mu0, s1, mu1, base = fan_constants(hi)
    yl, yh = max(y[0], base), y[1]
    if yl > yh:
        return 1
    l, r = yl//2, up(yh, 2)
    q0, q1 = (Q+2*lo)*LO[l]//Q, up(D*HI[r], Q)  # q/2
    limit = BUDGET-yl//4
    a = max(u[0], mu-U+l, clipped_acos_low(q1, Q))
    A = min(u[1], SMALL-3*yl//4, up(limit-s, 2), v[1])
    b = max(v[0], a)
    B = min(v[1], limit-s-a)
    A = min(A, limit-s-b)
    if a > A or b > B:
        return 1
    gap = limit-a-b
    mid = max(C32-gap, endpoint(gap, Q, H, mu0)+s0-P)
    c, e = max(w[0], mid+s0), min(w[1], P-mu0)
    if c > e:
        return 1

    # Enclose P, H, S, U, V, F in that order. The base is the x-axis.
    px, py = (Q+2*lo)*LO[U-r]//Q, up(D*HI[U-l], Q)
    parent = (q0, q1, -py, -px)
    right = (2*q0, 2*q1, 0, 0)
    left = (0, 0, 0, 0)
    first = vector(a, A)
    last = relative(right, vector(-B, -b))
    if too_close(relative(last, first), Q-hi):
        return 1
    direction = (a-e, A-c)
    dx, dX, dy, dY = vector(*direction)
    far = Q-2*lo
    child = (first[0]+min(dx*H, dx*far)//Q, first[1]+up(max(dX*H, dX*far), Q),
             first[2]+min(dy*H, dy*far)//Q, first[3]+up(max(dY*H, dY*far), Q))
    others = relative(last, child)
    h = relative(right, child)
    p = relative(parent, child)
    t0 = relative(left, child)
    if (too_close(others, H) or too_close(h, Q-hi) or
            too_close(p, Q) or too_close(t0, Q-hi)):
        return 1

    # Greedy placement on a relaxed arc, retaining all tangency endpoints.
    start = endpoint(e-mid, H, K, mu1)
    finish = 2*P-mu1
    arcs = []
    for diff, distance in ((others, Q-3*hi), (h, H), (p, Q-hi), (t0, H)):
        segment = blocked(diff, distance, (K, Q-4*lo), direction)
        if segment:
            i, j = segment
            if j > 2*P:
                arcs.append((i-2*P, j-2*P))
            arcs.append(segment)
    arcs.sort()
    for _ in range(3):
        for i, j in arcs:
            if i >= start:
                break
            start = max(j, start)
        if start > finish:
            return 1
        start += s1

    if depth > 125:
        raise ArithmeticError(('unverified box', t, y, u, v, w))
    box = [t, (yl, yh), (a, A), (b, B), (c, e)]
    weights = (8*P, 2*Q, 2*Q, 2*Q, 2*Q)
    j = max(range(5), key=lambda j: weights[j]*(box[j][1]-box[j][0]))
    r0, r1 = box[j]
    if r1-r0 < 2:
        raise ArithmeticError(('check resolution', box))
    half = (r0+r1)//2
    box[j] = (r0, half)
    n = fan(*box, depth+1)
    box[j] = (half, r1)
    return n+fan(*box, depth+1)


def main():
    if not (132*HI[U-(2*P)//5] < 41*Q and
            99*LO[(2*P)//5] > 124*HI[up(4*P, 15)]):
        raise ArithmeticError('72 and 48 degree constants')
    print("Side budgets:", cover(budgets, 0, T, P//6, U))
    print("Corner, slope 1:", cover(corner, 0, T_CORNER, P//4, up(2*P, 3)))
    print("Corner, slope 6/5:", cover(lambda *p: corner(*p, True),
                                       0, T_CORNER, P//4, up(2*P, 3)))
    print("Nonshared fan:", fan((0, T), (P//4, up(145*P, 180)),
                                (0, P), (0, P), (-U, U+U//2)))
    print("PASS: two-share obstruction for R >= 323/50.")


if __name__ == '__main__':
    main()
