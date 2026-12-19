from functools import lru_cache
from itertools import combinations
from math import comb
from fractions import Fraction
import random

def ori(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

# Empty for parameter below 2. Otherwise, recursively creates integer coordinates,
# strictly increasing x/y, with every cross slope steeper than any internal slope.
@lru_cache(None)
def P(a,u):
    if min(a,u)<2:return ()
    if min(a,u)==2:return ((0,0),)
    A=P(a,u-1)
    B=P(a-1,u)
    M=max(t[-1][1] for t in (A,B))
    s=A[-1][0]+1
    t=A[-1][1]+(s+B[-1][0])*(M+1)
    return A+tuple((x+s,y+t) for x,y in B)

def ptshift(base,clusters):
    # For rational input origins and integer cluster coordinates, amplify the vertical
    # axis inside clusters; then each horizontal projection stays strictly separated.
    # Rotate P so caps become left chains and cups become right chains.
    vmax=max((max(y for _,y in C) for C in clusters),default=1)
    vmax=max(vmax,1)
    corex=[x for x,y in base]
    corey=[y for x,y in base]
    rg=max(corey)-min(corey)+1
    todo=2*rg*vmax+1
    amp=todo*max(max((x for x,y in C),default=0) for C in clusters)+vmax+1
    delta=min((abs(ori(*I)) for I in combinations(base,3)),default=1)
    diam=max(max(corex)-min(corex),rg)
    D=1+16*amp*(diam+1) if delta else 0
    assert D
    return tuple((D*X-y,D*Y+todo*x) for (X,Y),C in zip(base,clusters) for x,y in C)

def original(a,u,k):
    lo,hi=k-a+1,u-1
    Cs=[P(k+1-j,j+1) for j in range(lo,hi+1)]
    if not Cs:return ()
    W=max(C[-1][0] for C in Cs)
    H=max(C[-1][1] for C in Cs)
    D=1+32*(W+H+1)*(len(Cs)+1)
    # First flatten the internal clouds in x. A large anchor stride D protects
    # orientation at triples of distinct centers; a large y/x ratio makes every
    # between-cloud secant steeper than all within-cloud secants.
    O=2*(H+1)
    return tuple((D*i+x,O*D*i+y+D*i*i)
                 for i,C in enumerate(Cs) for x,y in C)

def generate(k,base,xs,ys, restricted):
    m=len(base)
    Cs=[]
    for i,(x,y) in enumerate(zip(xs,ys)):
        if restricted and i==0:
            Cs.append(original(x+2,k,k))
        elif restricted and i==m-1:
            Cs.append(original(k,y+2,k))
        else:
            Cs.append(P(x+2,y+2))
    if any(not C for C in Cs):raise NotImplementedError("extended endpoints")
    return ptshift(base,Cs)

def standard(k,base=None):
    if base is None:base=[(x,x*x) for x in range(k-1)]
    return generate(k,base,range(k-1),range(k-2,-1,-1),True)

def get_signs(Q):
    n=len(Q)
    M=[[0]*n for _ in Q]
    for i,j,k in combinations(range(n),3):
        value=ori(Q[i],Q[j],Q[k])
        if not value:raise ValueError((i,j,k))
        if value>0:M[i][j]|=1<<k
    return M

def esmax(Q,*,stop=None,caps=False):
    Q=sorted(Q)
    assert len(set(Q))==len(Q)
    n=len(Q)
    # Shear to break x-ties; a finite exact rational shear preserves all orientations.
    s=0
    while len({x+s*y for x,y in Q})!=n:s+=1
    ix={(x+s*y,y):(x,y) for x,y in Q}
    Qp=sorted(ix)
    M=get_signs(Qp)
    maxm=min(n,1);best=tuple(Qp[:1])
    allij=[]
    for a in range(n-1):
        up=[[0]*n for _ in range(n)];dn=[[0]*n for _ in range(n)]
        U=[[None]*n for _ in range(n)]; V=[[None]*n for _ in range(n)]
        for b in range(a+1,n):
            up[a][b]=dn[a][b]=1
            U[a][b]=V[a][b]=(a,b)
        pairs=[]
        for c in range(a+1,n):
            p=max(range(a,c),key=lambda b:up[b][c])
            q=max(range(a,c),key=lambda b:dn[b][c])
            size=up[p][c]+dn[q][c];pairs.append(size)
            if size>maxm:
                maxm=size
                best=tuple(ix[Qp[t]] for t in U[p][c]+V[q][c][-2:0:-1])
                assert len(best)==size and len(set(best))==size
                if stop and size>=stop:return maxm,best
            for b in range(a,c):
                if up[b][c]:
                    ws=M[b][c]
                    for d in range(c+1,n):
                        if (ws>>d)&1 and up[b][c]+1>up[c][d]:
                            up[c][d]=up[b][c]+1;U[c][d]=U[b][c]+(d,)
                if dn[b][c]:
                    ws=M[b][c]
                    for d in range(c+1,n):
                        if not ((ws>>d)&1) and dn[b][c]+1>dn[c][d]:
                            dn[c][d]=dn[b][c]+1;V[c][d]=V[b][c]+(d,)
        allij.append([0]*(a+1)+pairs)
    allij.append([0]*n)
    return (maxm,best,allij) if caps else (maxm,best)

if __name__=="__main__":
    for k in range(3,10):
        Q=standard(k)
        assert len(Q)==2**(k-2)
        print(k,max(abs(z).bit_length() for p in Q for z in p),esmax(Q)[0],flush=True)
