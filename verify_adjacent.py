#!/usr/bin/env python3
"""Interval check for the adjacent fork obstruction in adjacent_fork.md.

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

def half(x):
    return mul(x,frac(1,2))

def check_angle(U,Y,q,b):
    # If the test angle is below the sibling spacing, stop.
    C,S=Y
    if S[1]<0 or C[0]>b[1]:
        return True
    # Otherwise prove the remaining children cannot fit at that angle.
    B,D=U
    return (D[1]<0 and
            mul(mul(q,q),sub(ONE,C))[1]<2*Q and
            mul(neg(D),add(ONE,C))[0]>mul(sub(q,B),S)[1])

def check(t,c):
    # h = 2R - 7, t = 1/h, c = cos x.
    if 2*c[1]<Q-3*t[1]:
        return True
    s=other(c)
    if 2*s[1]<Q+t[0]:
        return True
    X=(c,s)
    q=inv(sub(ONE,mul(frac(2),t)))
    sin_z=mul(s,inv(add(ONE,mul(frac(2),t))))
    Z=(other(sin_z),sin_z)
    cos_mu=half(add(ONE,mul(frac(3),mul(t,mul(t,q)))))
    sin_half_a=half(sub(ONE,mul(t,q)))
    M=(cos_mu,other(cos_mu))
    V=(other(sin_half_a),sin_half_a)
    V=rot(V,V)
    U=rot(rot(X,X),rot(M,rot(V,V)))
    spacing=sub(ONE,half(mul(sub(ONE,t),sub(ONE,t))))
    C=frac(11,15)
    T=(C,other(C))
    base=rot(X,Z)
    y1=rot(base,(T[0],neg(T[1])))
    if not check_angle(U,y1,q,spacing):
        return False

    # B = arg(kappa + exp(2 i z)); calculate exp(-2 i B).
    kappa=mul(add(ONE,mul(frac(2),t)),inv(add(ONE,mul(frac(4),t))))
    c2,s2=rot(Z,Z)
    w=add(kappa,c2)
    if w[0]<=0:
        return False
    p=mul(w,w)
    v=mul(s2,s2)
    den=inv(add(p,v))
    R=(mul(sub(p,v),den),neg(mul(frac(2),mul(mul(w,s2),den))))
    y2=rot(rot(base,T),R)
    return check_angle(U,y2,q,spacing)

def prove(t,c,depth):
    if check(t,c):
        return 1
    if depth>=45:
        raise ArithmeticError(('unverified box',t,c))
    if c[1]-c[0]>3*(t[1]-t[0]):
        mid=(c[0]+c[1])//2
        return prove(t,(c[0],mid),depth+1)+prove(t,(mid,c[1]),depth+1)
    mid=(t[0]+t[1])//2
    return prove((t[0],mid),c,depth+1)+prove((mid,t[1]),c,depth+1)

if __name__=='__main__':
    # 0 <= t <= 25/148; 73/296 <= c <= sqrt(3)/2 < 7/8.
    n=prove((0,frac(25,148)[1]),(frac(73,296)[0],frac(7,8)[1]),0)
    print(f'PASS: adjacent fork obstruction for R >= 323/50 ({n} interval boxes).')
