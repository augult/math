#!/usr/bin/env python3
"""Check an insertion saturation cover using only integer and rational arithmetic."""
from math import gcd
from itertools import combinations
from functools import lru_cache
import sys,json

def orient(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def line(a,b):
    x,y,z=a[1]-b[1],b[0]-a[0],a[0]*b[1]-b[0]*a[1]
    g=gcd(x,gcd(y,z));return x//g,y//g,z//g

def at(L,p):
    return L[0]*p[0]+L[1]*p[1]+L[2]

def neg(L):
    return tuple(-v for v in L)

def nd(P):
    if len(P)>1 and P[-1]==P[0]:P.pop()
    if len(P)<3:return ()
    (x,y,z),(u,v,w)=P[:2]
    # Homogeneous equation for the joining line.
    l=(y*w-z*v,z*u-x*w,x*v-y*u)
    return tuple(P) if any(l[0]*a+l[1]*b+l[2]*c for a,b,c in P[2:]) else ()

def split(P,L):
    A,B,C=L
    signs=[A*x+B*y+C*z for x,y,z in P]
    if min(signs)>=0:return P,()
    if max(signs)<=0:return (),P
    pos=[];neg=[]
    q=P[-1]; h=signs[-1]
    for p,s in zip(P,signs):
        if h*s<0:
            x,y,z=(s*u-h*v for u,v in zip(q,p))
            g=gcd(x,gcd(y,z))
            if z<0:g=-g
            t=(x//g,y//g,z//g)
            pos.append(t);neg.append(t)
        if s>=0:pos.append(p)
        if s<=0:neg.append(p)
        q=p;h=s
    return nd(pos),nd(neg)


def check(payload, progress=False):
    Q=[tuple(p) for p in payload["Q"]]
    if len(set(Q))!=len(Q):raise ValueError("Repeated original point")
    if any(not orient(a,b,c) for a,b,c in combinations(Q,3)):raise ValueError("Original collinear points")
    W=[]
    m=payload.get("k",9)-1
    for ids in payload["polygons"]:
        if len(set(ids))!=m or any(type(i) is not int or not (0<=i<len(Q)) for i in ids):
            raise ValueError("Bad polygon indices")
        H=[Q[i] for i in ids]
        # Verify CCW convexity by the strict all-other-vertices edge test.
        lines=[line(H[i],H[(i+1)%m]) for i in range(m)]
        if any(at(L,p)<=0 for i,L in enumerate(lines) for j,p in enumerate(H) if j not in (i,(i+1)%m)):
            raise ValueError("Certificate polygon not convex and counterclockwise")
        for i in range(m):
            # Candidate outside this edge and strictly inside its neighbors.
            W.append((neg(lines[i]),lines[i-1],lines[(i+1)%m]))
    W=list(dict.fromkeys(W))
    Ls={L for w in W for L in w}
    if not any(a[0]*b[1]!=a[1]*b[0] for a,b in combinations(Ls,2)):raise ValueError("Need nonparallel lines")
    K=max(abs(z) for w in W for L in w for z in L)
    # Every full-dimensional open cell of the arrangement has a vertex in its
    # closure: the normal directions span the plane, so its closure is pointed.
    # Cramer's rule puts all such vertices strictly inside this box.
    B=2*K*K+2
    Q0=[((-B,-B,1),(B,-B,1),(B,B,1),(-B,B,1))]
    for j,w in enumerate(W):
        R=[]
        for P in Q0:
            # Remove the wedge; remaining faces are assigned to the first
            # failing halfspace. Closures suffice since general position
            # excludes all boundaries.
            C=P;pieces=[]
            for L in w:
                if not C:break
                C,R0=split(C,L)
                if R0:pieces.append(R0)
            # If no positive-area intersection exists, avoid gratuitously
            # partitioning the polygon with a wholly irrelevant wedge.
            if C:R.extend(pieces)
            else:R.append(P)
        Q0=R
        if not Q0:
            return j+1
        if progress and j%80==79:print("Processed",j+1,"wedges;",len(Q0),"remaining pieces",file=sys.stderr,flush=True)
    raise ValueError(f"{len(Q0)} uncovered positive-area polygons")

if __name__=="__main__":
    with open(sys.argv[1]) as f:payload=json.load(f)
    print("Saturation verified by exact rational clipping;",check(payload,True),"wedges used.")
