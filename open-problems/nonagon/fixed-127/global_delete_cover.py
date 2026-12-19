"""Globally cover all replacement regions after deleting one of the 128 points.
First use inherited octagons not touching the deleted point, then split only
remaining polygons by anchor lines they actually meet. Cramer's bound uses all
anchor lines, including any not present in the supplied partial wedge cover.
"""
from verify_insertion_int import line,at,neg,orient,split
from itertools import combinations
from fractions import Fraction as F
import json,sys,time
from esfast import convex
from samecell_split import esmax
from adjacent_cell_pair import asint

def cover(doc,i,progress=False):
    ps=[tuple(p) for p in doc['Q']]
    p=ps[i];remaining=ps[:i]+ps[i+1:];walls=[line(a,b) for a,b in combinations(remaining,2)]
    M=max(abs(t) for w in walls for t in w); R=2*M*M+2
    P=[((-R,-R,1),(R,-R,1),(R,R,1),(-R,R,1))];W={}
    for ids in doc['polygons']:
        if i in ids:continue
        L=[line(ps[j],ps[k]) for j,k in zip(ids,ids[1:]+ids[:1])]
        assert all(at(l,ps[k])>0 for h,l in enumerate(L) for k in ids if k not in [ids[h],ids[(h+1)%len(ids)]])
        for h in range(len(L)):W[neg(L[h]),L[h-1],L[(h+1)%len(L)]]=1
    for n,w in enumerate(W):
        res=[]
        for pl in P:
            C=pl;out=[]
            for l in w:
                if not C:break
                C,F0=split(C,l)
                if F0:out.append(F0)
            if C:res+=out
            else:res.append(pl)
        P=res
    if progress:print('after wedges:',n+1,len(P),flush=True)
    return ps,remaining,walls,P

def canon(w):
    return w if w[0]>0 or (w[0]==0 and w[1]>0) else tuple(-z for z in w)
def cuts(w,P):
    vals=[w[0]*x+w[1]*y+w[2]*z for x,y,z in P]
    return min(vals)<0<max(vals)
def inner(P):
    return tuple(sum(F(p[j],p[2]) for p in P)/len(P) for j in [0,1])

def enumerate_cells(doc,i,ceiling=30000):
    ps,remaining,L,P=cover(doc,i,True)
    base={canon(l) for l in L};L=sorted(base); print('intersecting wall counts by piece:',[sum(cuts(l,p) for l in L) for p in P],flush=True)
    seen=set();goods=[];nseen=0
    for n,p in enumerate(P):
        pieces=[p]
        for w in L:
            if not cuts(w,p):continue
            nxt=[]
            for f in pieces:
                a,b=split(f,w)
                if a:nxt.append(a)
                if b:nxt.append(b)
            pieces=nxt
            if len(pieces)>ceiling:raise RuntimeError(('outside budget',i,n,len(pieces)))
        for f in pieces:
            q=inner(f)
            H=asint([q])[0] if False else (q[0].numerator*q[1].denominator,q[1].numerator*q[0].denominator,q[0].denominator*q[1].denominator)
            vals=[a*H[0]+b*H[1]+c*H[2] for a,b,c in L];assert all(vals)
            key=sum(1<<j for j,t in enumerate(vals) if t>0)
            if key in seen:continue
            seen.add(key);Q=asint(remaining+[q]);k,cycle=convex(Q,stop=9)
            if k<9:goods.append(q)
            nseen+=1
        if n%25==0:print('piece',n,'/',len(P),'total cells',nseen,'admissible',len(goods),flush=True)
    print('EXHAUSTIVE',len(P),nseen,len(goods),flush=True)
    return goods

if __name__=='__main__':
    d=json.load(open(sys.argv[1]));i=int(sys.argv[2]);goods=enumerate_cells(d,i)
    print(json.dumps({'i':i,'admissible_representatives':[[str(a),str(b)] for a,b in goods]}))
