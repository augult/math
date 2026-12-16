#!/usr/bin/env python3
"""Interval check for the shared-branch obstruction in fork_complete.md.

No floating-point arithmetic, third-party packages, or trigonometry.
An interval [a,b] encodes all reals between a/Q and b/Q. Each
primitive rounds outwards; invalid enclosures raise exceptions.
"""
from math import isqrt

Q = 10**18
ONE = (Q,Q)

def frac(a,b=1):
    return a*Q//b,-((-a*Q)//b)

def add(*xs):
    return sum(x[0] for x in xs),sum(x[1] for x in xs)

def neg(x):
    return -x[1],-x[0]

def sub(x,y):
    return add(x,neg(y))

def mul(x,y):
    a,b=x
    c,d=y
    p=a*c,a*d,b*c,b*d
    return min(p)//Q,-((-max(p))//Q)

def inv(x):
    if x[0]<=0:
        raise ArithmeticError('reciprocal')
    return Q*Q//x[1],-((-Q*Q)//x[0])

def other(x):
    # Positive sine from a first-quadrant cosine, or vice versa.
    lo,hi=sub(ONE,mul(x,x))
    if lo<0:
        raise ArithmeticError('radicand')
    return isqrt(lo*Q),1+isqrt(hi*Q)

def rot(a,b):
    # Cosine and sine of the sum of two angles.
    c,s=a
    d,t=b
    return sub(mul(c,d),mul(s,t)),add(mul(c,t),mul(s,d))

def check(t,c):
    # t = 1/(2R-5); c = cos x.  Exclude c < (1-3t)/2.
    if 2*c[1]<Q-3*t[1]:
        return True
    s=other(c)
    q=inv(sub(ONE,mul(frac(2),t)))
    u=inv(add(ONE,mul(frac(2),t)))
    sin_z=mul(u,s)
    sin_tau=mul(frac(1,2),add(ONE,mul(t,u)))
    cos_mu=mul(frac(1,2),add(ONE,mul(frac(3),mul(t,mul(t,q)))))
    sin_half_a=mul(frac(1,2),sub(ONE,mul(t,q)))
    X=(c,s)
    Z=(other(sin_z),sin_z)
    M=(cos_mu,other(cos_mu))
    V=(other(sin_half_a),sin_half_a)
    V=rot(V,V)
    # y = x + z - tau; U = 2x + mu + 2a.
    C,S=rot(rot(X,Z),(other(sin_tau),neg(sin_tau)))
    B,D=rot(rot(X,X),rot(M,rot(V,V)))
    # q sin(y/2) < 1 and -sin(U)*(1+cos y) > (q-cos U)*sin y.
    feasible_angle = mul(mul(q,q),sub(ONE,C))[1]<2*Q
    inequality = mul(neg(D),add(ONE,C))[0]>mul(sub(q,B),S)[1]
    return S[0]>0 and feasible_angle and inequality

def prove(t,c,depth):
    if check(t,c):
        return 1
    if depth>=30:
        raise ArithmeticError(('unverified box',t,c))
    if c[1]-c[0]>3*(t[1]-t[0]):
        mid=(c[0]+c[1])//2
        return prove(t,(c[0],mid),depth+1)+prove(t,(mid,c[1]),depth+1)
    mid=(t[0]+t[1])//2
    return prove((t[0],mid),c,depth+1)+prove((mid,t[1]),c,depth+1)

if __name__=='__main__':
    # 0 <= t <= 5/36; 7/24 <= c <= sqrt(3)/2 < 7/8.
    n=prove((0,frac(5,36)[1]),(frac(7,24)[0],frac(7,8)[1]),0)
    print(f'PASS: angular obstruction for R >= 61/10 ({n} interval boxes).')
