from samecell_split import *
from math import lcm
from itertools import combinations
from collections import Counter

def window(rows,a,b,c,origin=None):
    if origin is None:origin=(F(-c,a),F(0)) if a else (F(0),F(-c,b))
    x,y=origin;v=(-b,a);lo=hi=None
    for A,B,C in rows:
        lhs=A*v[0]+B*v[1];rhs=A*x+B*y+C
        if lhs>0:
            t=F(-rhs,lhs);lo=t if lo is None or t>lo else lo
        elif lhs<0:
            t=F(-rhs,lhs);hi=t if hi is None or t<hi else hi
        elif rhs<=0:return None
    if lo is not None and hi is not None and lo>=hi:return None
    return origin,v,lo,hi

def internal_t(I):
    p,v,lo,hi=I
    if lo is not None and hi is not None:return (lo+hi)/2
    if lo is not None:return lo+1
    if hi is not None:return hi-1
    return F(0)
def evalI(I,t):
    return tuple(x+t*v for x,v in zip(I[0],I[1]))

def get_adjacent(P,i):
    pts,src=cell_rows(P,i)
    allrows=[q[0] for q in src.values()]
    facets=compressed(src)
    OK=[((0,0),None)]
    nrej=0
    for wall in facets:
        I=window([row for row in facets if row!=wall],*wall)
        if I is None:continue
        qq=evalI(I,internal_t(I))
        u,v=(-wall[0],-wall[1])
        limits=[]
        for r in allrows:
            if r==wall:continue
            val=at(r,qq);assert val>0
            d=r[0]*u+r[1]*v
            if d<0:limits.append(-val/d)
        eps=min(limits,default=F(2))/2
        q=(qq[0]+eps*u,qq[1]+eps*v)
        assert [x for x in allrows if at(x,q)<0]==[wall]
        assert all(at(x,q)!=0 for x in allrows)
        coord=list(pts);coord[i]=q
        X=asint(coord)
        n,W=convex(X,stop=9)
        if n<9:OK.append((q,wall))
        else:nrej+=1
    return pts,allrows,facets,OK,nrej

def asint(P):
    k=lcm(*(F(j).denominator for p in P for j in p))
    return [tuple(int(j*k) for j in p) for p in P]

def cellS(allrows,q):
    # Positive normalized offset from q gives the polar compression of this
    # cell; converting supports back is a homogeneous translation.
    q=tuple(map(F,q)); ds={}
    for x,y,z in allrows:
        c=x*q[0]+y*q[1]+z;assert c
        d=1 if c>0 else -1
        ds[(F(-x)/c,F(-y)/c)]=((d*x,d*y,abs(c)),0,0)
    local=compressed(ds)
    # supports() expects integer rows but q rational; scale each row exactly.
    local=asint_triples(local)
    H=[]
    for x,y,g in supports(local):
        H.append((x+g*q[0],y+g*q[1],g))
    H=asint_triples(H)
    rows=asint_triples([(a,b,c-a*q[0]-b*q[1]) for a,b,c in local])
    return rows,H

def asint_triples(T):
    R=[]
    for p in T:
        d=lcm(*(F(a).denominator for a in p))
        x,y,z=[int(a*d) for a in p]
        g=gcd(x,gcd(y,z));R.append((x//g,y//g,z//g))
    return R

class DirectedOracle(Oracle):
    pass

def multi_oracle():
    # Normalized line A*x + y + C =0. A condition is (x,y,w,sign)
    # with strict sign for A*x+y+C*w; clauses are positive ORs of conditions.
    raw=CDLL(find_library("z3"));P=c_void_p;N=c_uint;S=c_char_p
    def fn(n,out,*ins):
        f=getattr(raw,"Z3_"+n);f.argtypes=ins;f.restype=out;return f
    cfg=fn("mk_config",P)();c=fn("mk_context",P,P)(cfg);fn("del_config",None,P)(cfg)
    close=lambda:fn("del_context",None,P)(c)
    Real=fn("mk_real_sort",P,P)(c)
    cn=fn("mk_const",P,P,P,P);sy=fn("mk_string_symbol",P,P,S)
    xy=[cn(c,sy(c,k),Real) for k in [b"a",b"c"]]
    mk=fn("mk_numeral",P,P,S,P);num=lambda t:mk(c,str(t).encode(),Real)
    zero=num(0)
    mul=fn("mk_mul",P,P,N,POINTER(P));add=fn("mk_add",P,P,N,POINTER(P))
    OR=fn("mk_or",P,P,N,POINTER(P))
    gt=fn("mk_gt",P,P,P,P);lt=fn("mk_lt",P,P,P,P)
    not_=fn("mk_not",P,P,P);eq=fn("mk_eq",P,P,P,P)
    p0=fn("mk_solver",P,P)(c);fn("solver_inc_ref",None,P,P)(c,p0)
    put=fn("solver_assert",None,P,P,P); check=fn("solver_check",c_int,P,P)
    model=fn("solver_get_model",P,P,P);ev=fn("model_eval",c_bool,P,P,P,c_bool,POINTER(P))
    to_rat=fn("get_numeral_string",S,P,P);args=lambda l:(P*len(l))(*l)
    @lru_cache(None)
    def val(s):
        x,y,w=s
        return add(c,3,args([mul(c,2,args([num(x),xy[0]])),num(y),mul(c,2,args([num(w),xy[1]]))]))
    def req(V):
        a=[(gt if s else lt)(c,val(v),zero) for v,s in V]
        put(c,p0,OR(c,len(a),args(a)))
    def ne(v):put(c,p0,not_(c,eq(c,val(v),zero)))
    def query():
        res=check(c,p0)
        if res==-1:return None
        if res!=1:raise RuntimeError('solver unknown')
        M=model(c,p0);res=[]
        for x in xy:
            u=P();assert ev(c,M,x,True,byref(u));res.append(F(to_rat(c,u.value).decode()))
        return res
    return req,ne,query,close

from functools import lru_cache

def sep_wall(rows,p,q):
    return next(r for r in rows if at(r,p)*at(r,q)<0)

def advance_pair(pts,i,allrows,C,D,S,T,p,q,orientation,limit=150):
    req,neq,ask,close=multi_oracle()
    for E in [S,T]:
        for side in [True,False]:req([(h,side) for h in E])
    h=sep_wall(allrows,p,q);x,y,z=h
    # Increasing x on L has signed derivative x-y*A across wall h.
    # If p lies before q, derivative must have sign(h(q)-h(p)).
    required=(at(h,q)>at(h,p))==orientation
    req([((-y,x,0),required)])
    witnesses=[];ne_seen=set()
    try:
        for it in range(limit):
            R=ask()
            if R is None:
                return dict(kind="solver_unsat",iterations=it,witnesses=witnesses)
            A,B=R
            vals=[A*x+y+B for x,y in pts]
            bb=[j for j,z in enumerate(vals) if j!=i and not z]
            if bb:
                for j in bb:
                    assert j not in ne_seen
                    ne_seen.add(j);neq((*pts[j],1))
                continue
            U=window(C,A,1,B);V=window(D,A,1,B)
            assert U and V,(A,B,S,T)
            pp=evalI(U,internal_t(U));qq=evalI(V,internal_t(V))
            assert (pp[0]<qq[0])==orientation
            Z=asint(pts[:i]+pts[i+1:]+[pp,qq]);sz,W=convex(Z,stop=9)
            if sz<9:
                assert esmax(Z)[0]==sz
                return dict(kind='COUNTEREXAMPLE',points=Z,iterations=it,witnesses=witnesses)
            z1,z2=Z[-2:];j,k=W.index(z1),W.index(z2)
            ID={p:l for p,l in zip(Z[:-2],(v for v in range(len(pts)) if v!=i))}
            if (j-k)%9 in (1,8):
                anchors=sorted(ID[x] for x in W if x in ID)
            else:
                anchors=sorted({ID[W[(j-1)%9]],ID[W[(j+1)%9]],ID[W[(k-1)%9]],ID[W[(k+1)%9]]})
            req([((*pts[t],1),vals[t]<0) for t in anchors])
            witnesses.append(dict(block=anchors,signs=[int(vals[t]>0) for t in anchors],
                                  cycle=[ID[p] if p in ID else -1-(p==z2) for p in W]))
        return dict(kind='timeout',iterations=limit,witnesses=witnesses)
    finally:
        close()

def run(seed,npos,swapidx):
    P=readpoints(seed,swapidx)
    assert len(P)==128 and convex(P)[0]==8
    order=list(range(128));random.Random(63818).shuffle(order)
    start=time.monotonic();counts=Counter()
    for i in order[:npos]:
        pts,allrows,_,A,nrej=get_adjacent(P,i)
        supportsA=[cellS(allrows,q) for q,h in A]
        tally=Counter()
        for j,k in combinations(range(len(A)),2):
            q,h=A[j];r,g=A[k]
            C,S=supportsA[j];D,T=supportsA[k]
            for ori0 in (True,False):
                z=advance_pair(pts,i,allrows,C,D,S,T,q,r,ori0)
                tally[z['kind']]+=1
                print(json.dumps({"removed":i,"cells":[h,g],"direction":ori0,**z}),flush=True)
                if z['kind']=='COUNTEREXAMPLE':return
        counts.update(tally)
        print("#",json.dumps(dict(i=i,alternatives=len(A),adjacent_rejected=nrej,pairs=dict(tally),total=dict(counts),seconds=time.monotonic()-start)),flush=True)

if __name__=="__main__":
    run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 0)
