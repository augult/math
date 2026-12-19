#!/usr/bin/env python3
"""Check an insertion saturation cover using only integer and rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
import sys,json

def orient(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def line(a,b):
    return a[1]-b[1],b[0]-a[0],a[0]*b[1]-b[0]*a[1]

def at(L,p):
    return L[0]*p[0]+L[1]*p[1]+L[2]

def neg(L):
    return tuple(-v for v in L)

def clip(P,L):
    if not P:return ()
    T=[]
    pp=P[-1]; prev=at(L,pp)
    for p in P:
        d=at(L,p)
        if (d>=0)!=(prev>=0):
            w=prev/(prev-d)
            cut=tuple(a+w*(b-a) for a,b in zip(pp,p))
            if not T or cut!=T[-1]:T.append(cut)
        if d>=0 and (not T or p!=T[-1]):T.append(p)
        pp=p;prev=d
    if len(T)>1 and T[0]==T[-1]:T.pop()
    if len(T)<3:return ()
    if all(orient(T[0],T[1],p)==0 for p in T[2:]):return ()
    return tuple(T)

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
    B=F(2*K*K+2)
    Q0=[((-B,-B),(B,-B),(B,B),(-B,B))]
    for j,w in enumerate(W):
        R=[]
        for P in Q0:
            # Remove the wedge; remaining faces are assigned to the first
            # failing halfspace. Closures suffice since general position
            # excludes all boundaries.
            C=P;pieces=[]
            for L in w:
                if not C:break
                R0=clip(C,neg(L))
                if R0:pieces.append(R0)
                C=clip(C,L)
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
