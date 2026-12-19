"""Exact terminal completion test for the sum-six edge / northeast twin reduction.
Standard library only. Works over all real possible terminal coordinates, not a grid.
"""
from functools import lru_cache,cmp_to_key
from fractions import Fraction
from itertools import combinations
from math import gcd,comb
import argparse

@lru_cache(None)
def P(a,u):
    if min(a,u)==2:return ((0,0),)
    A=P(a,u-1);B=P(a-1,u);s=len(A)
    t=A[-1][1]+(s+len(B)-1)*(max(A[-1][1],B[-1][1])+1)
    return A+tuple((x+s,y+t) for x,y in B)

def prep(Q,u,v):
    n=len(Q); X=Q[-1][0]
    line={}
    for i,j in combinations(range(n),2):
        x,y=Q[i];xx,yy=Q[j]; d=xx-x; a=yy-y; b=y*d-x*a;g=gcd(d,gcd(a,b))
        line[i,j]=(a//g,b//g,d//g)
    def iscup(i,j,k):
        a,b,d=line[i,j]
        w=Q[k][1]*d-a*Q[k][0]-b
        assert w
        return w>0
    turn={(i,j,k):iscup(i,j,k) for i,j,k in combinations(range(n),3)}
    L=set();U=set(); qs=[]
    for q in range(n):
        low=set();upp=set();up={};dn={}
        for i in range(q,n):
            for j in range(i+1,n):
                if i==q:c=d=2
                else:
                    c=max([1+up[k,i] for k in range(q,i) if (k,i) in up and turn[k,i,j]],default=0)
                    d=max([1+dn[k,i] for k in range(q,i) if (k,i) in dn and not turn[k,i,j]],default=0)
                if c:up[i,j]=c
                if d:dn[i,j]=d
                assert c<=u and d<=v
                if c==u:U.add(line[i,j])
                if d==v:L.add(line[i,j])
                if c>=u-1:upp.add(line[i,j])
                if d>=v-1:low.add(line[i,j])
        qs.append((low,upp))
    return X,L,U,qs

def reduce(A,X,sign):
    def cmp(a,b):
        aa,bb,dd=a;cc,ee,ff=b
        return sign*((aa*ff-cc*dd) or (bb*ff-ee*dd))
    # For lower sign=-1: largest slope first. Upper sign=1: smallest first.
    out=[];best=None
    for a,b,d in sorted(A,key=cmp_to_key(cmp)):
        val=Fraction(a*X+b,d)
        if best is None or sign*(val-best)<0:
            best=val;out.append((a,b,d))
    return tuple(out)

def feasible(L,U,X):
    lo=Fraction(X);hi=None
    for a,b,d in L:
        for aa,bb,dd in U:
            A=a*dd-aa*d;B=bb*d-b*dd
            if A==0:
                if B<=0:return None
            elif A>0:
                ub=Fraction(B,A)
                if ub<=lo:return None
                if hi is None or ub<hi:hi=ub
            else:
                lb=Fraction(B,A)
                if hi is not None and lb>=hi:return None
                if lb>lo:lo=lb
    x=lo+1 if hi is None else (lo+hi)/2
    bl=max(((a*x+b)/d for a,b,d in L),default=None)
    bu=min(((a*x+b)/d for a,b,d in U),default=None)
    y=(bl+bu)/2 if bl is not None and bu is not None else (bl+1 if bl is not None else (bu-1 if bu is not None else Fraction(0)))
    return x,y

def prove(Q,u,v):
    X,L,U,qs=prep(Q,u,v)
    L=reduce(L,X,-1);U=reduce(U,X,1)
    # First try to exhibit one unavoidable common start for every possible terminal p.
    assert feasible(L,U,X) is not None
    good=[]
    for i,(l,up) in enumerate(qs):
        if not l or not up:continue
        l=reduce(l,X,-1);up=reduce(up,X,1)
        if feasible(L+l,U,X) is None and feasible(L,U+up,X) is None:good.append(i)
    if good:return dict(kind='forced common starts for all terminals',indices=good,base=len(Q),upper=u,lower=v)
    # Other possible way: no global compulsory source, but at least one for each p.
    def go(L,U,pending,meter):
        meter[0]+=1
        w=feasible(L,U,X)
        if w is None:return
        best=None
        for i,(l,up) in pending:
            x,y=w
            if not (any(y<(a*x+b)/d for a,b,d in l) and any(y>(a*x+b)/d for a,b,d in up)):continue
            if best is None or len(l)+len(up)>best[0]:best=(len(l)+len(up),i,l,up)
        if best is None:return w  # May be a boundary point; perturb before interpreting as a witness.
        _,i,l,up=best;rest=[(j,z) for j,z in pending if j!=i]
        return go(reduce(set(L)|set(l),X,-1),U,rest,meter) or go(L,reduce(set(U)|set(up),X,1),rest,meter)
    meter=[0]
    res=go(L,U,[(i,(reduce(l,X,-1),reduce(up,X,1))) for i,(l,up) in enumerate(qs) if l and up],meter)
    return dict(kind='survivor or boundary' if res else 'all rightmost terminal positions ruled out',nodes=meter[0],witness=str(res) if res else None)

if __name__=='__main__':
    for u,v in [(6,4),(5,5),(4,6)]:
        Q=P(v+1,u+1)[:-1]
        assert len(Q)==comb(u+v-2,u-1)-1
        print(prove(Q,u,v),flush=True)

