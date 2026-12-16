#!/usr/bin/env python3
"""Optional angle-order regression on the published 460-disk layout.

Invoke beside check68.cc and verify_6403242.py. Uses approximate angles
after loading the certified centers. Not needed for the 6.8 proof.
"""
from pathlib import Path
from cmath import phase, exp
from math import degrees,radians,asin
from collections import defaultdict
import re
import verify_6403242 as witness

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
c,depth,r,links=witness.construct()
def number(x):
    return sum(x)/(2*witness.Q)
p,d,f=[2*number(r)-a for a in (1,3,5)]
positions={i:complex(number(x),number(y)) for i,(x,y) in c.items()}
children=defaultdict(list)
for i,j in links:
    if depth[i[0]]>depth[j[0]]:i,j=j,i
    if depth[i[0]]+1==depth[j[0]]:children[i].append(j)
knots=Path(__file__).with_name('check68.cc').read_text(encoding="utf-8")
knots=knots.split("lean_table[]={")[1].split('};')[0]
knots=[(int(a)/100,int(b)/100) for a,b in re.findall(r'\{(-?\d+),(\d+)\}',knots)]
assert len(knots)==22
def charge(v):
    for (x,y),(X,Y) in zip(knots,knots[1:]):
        if v<=X:
            return y+(Y-y)*max(0,(v-x)/(X-x))
    return knots[-1][1]
def ray(a):
    return exp(1j*radians(a))
def angle(origin,ref,end,sign):
    return (sign*degrees(phase((pos[end]-pos[origin])/(pos[ref]-pos[origin]))))%360
def fan(parent,ref,sign):
    rays=sorted((angle(parent,ref,i,sign),i) for i in children[parent])
    (a,J),(z,K),(_,W)=rays
    return a,z-a,180-z,J,K
def local(g,X,Y,U,V,sign,a=0,b=0):
    u,e,L,J,C=fan(U,X,sign)
    v,j,M,Q,D=fan(V,Y,-sign)
    def loc(i):
        z=f*(pos[i]-pos[J])/(pos[U]-pos[J])
        return z if sign==1 else z.conjugate()
    x=f-d*ray(-u)
    assert abs(loc(X)-x)<1e-8
    if X==Y:
        t=-u-g
        if J==Q:
            h=degrees(asin(d/f*abs(ray(g/2).imag)))
            left=fan(J,U,-sign)[2]
            right=fan(J,V,sign)[2]
            assert abs(left+right-2*h)<1e-8
            assert abs(180-u-h-g/2)<1e-8
    else:
        o=x+p*ray(-u-a)
        y=o-p*ray(-u-a-g)
        assert abs(loc(O)-o)<1e-8 and abs(loc(Y)-y)<1e-8
        t=-u-a-g-b
        x=y
    assert abs(loc(V)-x-d*ray(t))<1e-8
    assert abs(loc(Q)-loc(V)+f*ray(t-v))<1e-8
    assert abs(loc(C)-f+f*ray(e))<1e-8
    assert abs(loc(D)-loc(V)+f*ray(t-v-j))<1e-8
    return L,M,int(Q==J)
O=(0,0)
for conj in [False,True]:
    pos={i:z.conjugate() if conj else z for i,z in positions.items()}
    roots=sorted(children[O],key=lambda i:-phase(pos[i]))
    root_slacks=[];inner_slacks=[];root_charges=[];inner_charges=[]
    shares=0
    for X,Y in zip(roots,roots[1:]+roots[:1]):
        g=angle(O,X,Y,-1)
        a,_,_,U,_=fan(X,O,1)
        b,_,_,V,_=fan(Y,O,-1)
        L,M,s=local(g,X,Y,U,V,1,a,b)
        assert U!=V
        shares+=s
        root_slacks.append(a+b+charge(-L)+charge(-M)+1.21*(g-120)-360)
        root_charges.extend([-L,-M])
        middle=[]
        for sign in (-1,1):
            _,w,_,T,Z=fan(X,O,-sign)
            L,M,s=local(w,X,X,T,Z,sign)
            inner_slacks.append(w-charge(L)-.58*M)
            inner_charges.append(L)
            middle.append(M)
            shares+=s
        assert abs(sum(middle))<1e-8
    assert all(abs(a-b)<1e-8 for a,b in zip(sorted(root_charges),sorted(inner_charges)))
    assert abs(sum(root_slacks)+sum(inner_slacks))<1e-8
    assert min(root_slacks+inner_slacks)<-1e-5
    print("mirrored" if conj else "original", "shared cases",shares,
          "min internal/root slack (deg)",round(min(inner_slacks),5),round(min(root_slacks),5))
print("Orientation, kite and charge-accounting regression: PASS")

# A separate local kite with a common second-level child, absent from
# the published layout. It is not a full packing. Lengths scaled by 5.
p,d,f=63,53,43
O,X,Y,U="O","X","Y","S"
x=p*ray(35)
s=x.real+(d*d-x.imag**2)**.5
extras=[x+(s-x)*ray(theta) for theta in (98,153)]
source={O:0j,X:x,Y:x.conjugate(),U:s,"K":extras[0],"N":extras[1],
        "W":extras[0].conjugate(),"Z":extras[1].conjugate(),
        "R":s+f*ray(-60),"M":s+f*ray(5),"L":s+f*ray(70)}
radii=dict(zip(source,[34,29,29,24,24,24,24,24,19,19,19]))
assert min(abs(source[i]-source[j])-radii[i]-radii[j]
           for i in source for j in source if i!=j)>-1e-8
children={X:[U,'K','N'],Y:[U,'W','Z'],U:['R','M','L']}
for sign in [1,-1]:
    pos={i:z if sign==1 else z.conjugate() for i,z in source.items()}
    a,_,_,U0,_=fan(X,O,sign)
    b,_,_,U1,_=fan(Y,O,-sign)
    assert U0==U1==U
    g=angle(O,X,Y,-sign)
    L,M,_=local(g,X,Y,U,U,sign,a,b)
    phi=degrees(asin(p/d*abs(ray(g/2).imag)))
    assert max(abs(180-v-g/2-phi) for v in (a,b))<1e-8
    assert abs(L+M+2*phi)<1e-8
    assert a+b+charge(-L)+charge(-M)+1.21*(g-120)>360
print("Shared second-level local kite and mirror: PASS")
