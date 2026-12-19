"""One exact CCW witness may exclude an entire product of coarse polygons.
For bounded rational convex regions, every orientation is affine separately
in each point and homogeneous determinant signs need only be tested on corner
pairs. General-position replacements cannot attain zero in a tested triple.
"""
from global_delete_adaptive import *
from functools import lru_cache

def det(u,v,w):
    x,y,z=u;a,b,c=v;d,e,f=w
    return x*(b*f-c*e)-y*(a*f-c*d)+z*(a*e-b*d)
def contains_regular(P,B):
    return not any(abs(x)==B*z or abs(y)==B*z for x,y,z in P)
def generators(P,B):
    from adjacent_cell_pair import supports
    if contains_regular(P,B):return P
    rows=set();box={(1,0,B),(-1,0,B),(0,1,B),(0,-1,B)}
    for (x,y,z),(a,b,c) in zip(P,P[1:]+P[:1]):
        u,v,w=y*c-z*b,z*a-x*c,x*b-y*a;g=gcd(u,gcd(v,w))
        if not g:continue
        row=(u//g,v//g,w//g)
        assert all(row[0]*h+row[1]*k+row[2]*l>=0 for h,k,l in P)
        if row not in box:rows.add(row)
    return supports(rows)

def sweep(doc,rec,op,fill=True):
    i=rec['deleted'];Q,A,L,P=cover(doc,i);B=2*max(abs(t) for r in L for t in r)**2+2
    pts=[(*h,1) for h in Q];oldids=[j for j in range(len(Q)) if j!=i]
    bounded=list(range(len(P)));H=[generators(p,B) for p in P]
    centers={j:inner_int(P[j],L) for j in bounded}
    pool={tuple(w['cycle']) for c in rec['pair_certificates'] for w in c['witnesses']}
    pool|={tuple(-1 if k==-2 else -2 if k==-1 else k for k in w) for w in pool}
    def safe(J,K,w):
        def supp(t):
            if t==-1:return P[J]
            if t==-2:return P[K]
            return (pts[t],)
        for z,a in enumerate(w):
            b=w[(z+1)%9]
            for t in w:
                if t not in (a,b) and not bounded_triples(J if -1 in (a,b,t) else -1,K if -2 in (a,b,t) else -1,a,b,t):return False
        return True
    @lru_cache(maxsize=160000)
    def bounded_triples(j,k,a,b,t):
        def V(z):return H[j] if z==-1 else H[k] if z==-2 else (pts[z],)
        return all(det(x,y,z)>=0 for x in V(a) for y in V(b) for z in V(t))
    def witness(J,K):
        u=centers[J];v=centers[K]
        if J==K:return None
        ux=u[0].numerator*u[1].denominator;uy=u[1].numerator*u[0].denominator;uz=u[0].denominator*u[1].denominator
        newrows=[(uy-uz*y,uz*x-ux,ux*y-uy*x) for x,y in A]
        if any(at(w,v)==0 for w in newrows):v=inner_int(P[K],L+newrows)
        X=asint(A+[u,v]);U=convex(X,stop=9)[1][:9]
        if len(U)<9:return None
        ids=oldids+[-1,-2];return tuple(ids[X.index(z)] for z in U)
    if not fill:
        R=json.load(open(op));assert R['piece_indices']==bounded and R['deleted']==i
        known=set()
        for j,k,w in R['certified']:
            assert j in bounded and k in bounded and j<=k and (j,k) not in known
            assert len(set(w))==len(w)==9 and all(0<=t<len(Q) and t!=i or t in (-1,-2) for t in w) and safe(j,k,w)
            known.add((j,k))
        print('REPLAY VERIFIED',len(known),'of',len(bounded)*(len(bounded)+1)//2,flush=True)
        return
    pairs=[(j,k) for idx,j in enumerate(bounded) for k in bounded[idx:]];result=[];uncovered=[]
    for j,k in pairs:
        W=next((w for w in pool if safe(j,k,w)),None)
        if W is None:uncovered.append((j,k))
        else:result.append((j,k,W))
    print('Using previous certificates only',len(result),'remaining',len(uncovered),'pool',len(pool),flush=True)
    still=[];t0=time.monotonic()
    for j,k in uncovered:
        W=next((w for w in pool if safe(j,k,w)),None)
        if W is None:
            W=witness(j,k)
            if W is not None:
                pool.add(W)
                if not safe(j,k,W):W=None
        if W is None:still.append((j,k))
        else:result.append((j,k,W))
    docout={'deleted':i,'piece_indices':bounded,'certified':result,'unresolved':still}
    Path(op).write_text(json.dumps(docout,separators=(',',':')))
    print('All certificates',len(result),'remaining',len(still),'time',time.monotonic()-t0,flush=True)
if __name__=='__main__':
    d=json.load(open(sys.argv[1]));rec=json.load(open(sys.argv[2]));sweep(d,rec,sys.argv[3],len(sys.argv)==4)
