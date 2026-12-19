from es9 import *
from fractions import Fraction
def convex(Q,stop=None):
    if len(set(Q))!=len(Q):raise ValueError("Duplicate point")
    s=0
    while len({x+s*y for x,y in Q})!=len(Q):s+=1
    lookup={(x+s*y,y):(x,y) for x,y in Q}
    pp=sorted(lookup);n=len(pp)
    spokes=[]
    for i,(x,y) in enumerate(pp):
        S=[(Fraction(v-y,u-x),j) for j,(u,v) in enumerate(pp) if j!=i]
        S.sort()
        if any(a[0]==b[0] for a,b in zip(S,S[1:])):raise ValueError("Collinear points")
        spokes.append([j for m,j in S])
    best=tuple(range(min(n,1)));best_size=len(best)
    for a in range(n-1):
        up=[[0]*n for _ in range(n)];dn=[[0]*n for _ in range(n)]
        U=[[None]*n for _ in range(n)];V=[[None]*n for _ in range(n)]
        for b in range(a+1,n):
            up[a][b]=dn[a][b]=1;U[a][b]=V[a][b]=(a,b)
        for c in range(a+1,n):
            p=max(range(a,c),key=lambda b:up[b][c])
            q=max(range(a,c),key=lambda b:dn[b][c])
            k=up[p][c]+dn[q][c]
            if k>best_size:
                best=U[p][c]+V[q][c][-2:0:-1];best_size=k
                assert len(set(best))==k
                if stop and k>=stop:return k,tuple(lookup[pp[j]] for j in best)
            bu=0;pu=None
            for b in spokes[c]:
                if b<c:
                    if up[b][c]>bu:bu=up[b][c];pu=U[b][c]
                elif bu:
                    up[c][b]=bu+1;U[c][b]=pu+(b,)
            bd=0;pd=None
            for b in reversed(spokes[c]):
                if b<c:
                    if dn[b][c]>bd:bd=dn[b][c];pd=V[b][c]
                elif bd:
                    dn[c][b]=bd+1;V[c][b]=pd+(b,)
    return best_size,tuple(lookup[pp[j]] for j in best)

if __name__=="__main__":
    from time import monotonic
    rng=random.Random(44012)
    tested=0
    for m in range(3,10):
        for j in range(20):
            Q=list({(rng.randrange(20),rng.randrange(20)) for i in range(m)})
            if any(not ori(*I) for I in combinations(Q,3)):continue
            u,V=convex(Q);a,W=esmax(Q)
            # Direct strict all-points-in-inner-halfplane test for witness and
            # independent exhaustive subset check on these small instances.
            assert len(V)==u and all(ori(V[i],V[(i+1)%u],V[j])>0 for i in range(u) for j in range(u) if j not in {i,(i+1)%u})
            from verify_insertion import clip
            from insert import hull
            expected=max(s for s in range(1,len(Q)+1) if any(len(hull(T))==s for T in combinations(Q,s)))
            assert u==a==expected
            tested+=1
    t=monotonic();Q=list(standard(9));print("Cross checks",tested,"128-point maximum",convex(Q)[0],"seconds",monotonic()-t)
