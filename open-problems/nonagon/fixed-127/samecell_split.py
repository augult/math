from es9 import ori,esmax
from esfast import convex
from insert import hull
from fractions import Fraction as F
from collections import defaultdict,deque
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
from ctypes import *
from ctypes.util import find_library
import sys,json,time,random

def cell_rows(points,i):
    x,y=points[i];pts=[(u-x,v-y) for u,v in points]
    ds={}
    for j,k in combinations([a for a in range(len(pts)) if a!=i],2):
        u,v=pts[j];a,b=pts[k]
        B=u-a;A=b-v;C=-A*u-B*v
        assert C
        g=gcd(A,gcd(B,C)); g=g if C>0 else -g
        row=(A//g,B//g,C//g)
        ds[(F(-A,C),F(-B,C))]=(row,j,k)
    return pts,ds

def compressed(ds):
    H=hull(list(ds)+[(F(0),F(0))])
    return [ds[v][0] for v in H if v in ds]

def at(r,p):return r[0]*p[0]+r[1]*p[1]+r[2]

def supports(rows):
    v=set();r=set()
    for a,b,c in rows:
        for x,y in [(b,-a),(-b,a)]:
            if all(A*x+B*y>=0 for A,B,C in rows):
                g=gcd(x,y);r.add((x//g,y//g,0))
    for (a,b,c),(A,B,C) in combinations(rows,2):
        g=a*B-b*A
        if not g:continue
        X=b*C-c*B;Y=c*A-a*C
        if g<0:g=-g;X=-X;Y=-Y
        if all(aa*X+bb*Y+cc*g>=0 for aa,bb,cc in rows):
            d=gcd(X,gcd(Y,g));v.add((X//d,Y//d,g//d))
    assert v
    return sorted(v|r)

def line_interval(rows,A,C):
    lo=hi=None
    for a,b,c in rows:
        alpha=a-A*b;beta=c-C*b
        if alpha>0:
            s=-beta/alpha;lo=s if lo is None or s>lo else lo
        elif alpha<0:
            s=-beta/alpha;hi=s if hi is None or s<hi else hi
        elif beta<=0:return None
    if lo is not None and hi is not None:
        if lo>=hi:return None
        return (2*lo+hi)/3,(lo+2*hi)/3
    if lo is None and hi is None:return F(-1),F(1)
    if lo is None:return hi-2,hi-1
    return lo+1,lo+2

class Oracle:
    def __init__(self):
        raw=CDLL(find_library("z3"));P=c_void_p;N=c_uint;S=c_char_p
        def fn(n,out,*ins):
            f=getattr(raw,"Z3_"+n);f.argtypes=ins;f.restype=out;return f
        cfg=fn("mk_config",P)();c=fn("mk_context",P,P)(cfg)
        fn("del_config",None,P)(cfg)
        self.close=lambda:fn("del_context",None,P)(c)
        Real=fn("mk_real_sort",P,P)(c)
        cn=fn("mk_const",P,P,P,P);sy=fn("mk_string_symbol",P,P,S)
        xy=[cn(c,sy(c,k),Real) for k in [b"a",b"c"]]
        mk=fn("mk_numeral",P,P,S,P)
        num=lambda t:mk(c,str(t).encode(),Real)
        z=num(0)
        mul=fn("mk_mul",P,P,N,POINTER(P));add=fn("mk_add",P,P,N,POINTER(P))
        OR=fn("mk_or",P,P,N,POINTER(P));AND=fn("mk_and",P,P,N,POINTER(P))
        not_=fn("mk_not",P,P,P);eq=fn("mk_eq",P,P,P,P)
        gt=fn("mk_gt",P,P,P,P);lt=fn("mk_lt",P,P,P,P)
        p0=fn("mk_solver",P,P)(c);fn("solver_inc_ref",None,P,P)(c,p0)
        put=fn("solver_assert",None,P,P,P); check=fn("solver_check",c_int,P,P)
        model=fn("solver_get_model",P,P,P);ev=fn("model_eval",c_bool,P,P,P,c_bool,POINTER(P))
        to_rat=fn("get_numeral_string",S,P,P)
        args=lambda l:(P*len(l))(*l)
        def val(s):
            x,y,w=s;return add(c,3,args([mul(c,2,args([num(x),xy[0]])),num(y),mul(c,2,args([num(w),xy[1]]))]))
        def inc(a,b,state):return gt(c,a,b) if state else lt(c,a,b)
        def req(V,state):
            vals=[inc(val(v),z,state) for v in V]
            put(c,p0,OR(c,len(vals),args(vals)))
        def edge(v,w):
            r,t=val(v),val(w)
            one=AND(c,2,args([gt(c,r,z),lt(c,t,z)]))
            two=AND(c,2,args([lt(c,r,z),gt(c,t,z)]))
            put(c,p0,OR(c,2,args([one,two])))
        def ne(v):put(c,p0,not_(c,eq(c,val(v),z)))
        def query():
            res=check(c,p0)
            if res==-1:return None
            if res!=1:raise RuntimeError('solver unknown')
            M=model(c,p0);res=[]
            for x in xy:
                u=P();assert ev(c,M,x,True,byref(u));res.append(F(to_rat(c,u.value).decode()))
            return res
        self.edge=edge;self.require=req;self.ne=ne;self.ask=query

def separated(t,edges):
    g=defaultdict(list)
    for a,b in edges:g[a].append(b);g[b].append(a)
    label={};pre={}
    for p in list(g):
        if p in label:continue
        label[p]=0;pre[p]=None;qq=deque([p])
        while qq:
            a=qq.popleft()
            for b in g[a]:
                if b not in label:
                    label[b]=1-label[a];pre[b]=a;qq.append(b)
                elif label[a]==label[b]:
                    tra=[a];trb=[b]
                    while pre[tra[-1]] is not None:tra.append(pre[tra[-1]])
                    while pre[trb[-1]] is not None:trb.append(pre[trb[-1]])
                    c=next(x for x in tra if x in trb)
                    cycle=tra[:tra.index(c)+1]+trb[:trb.index(c)][::-1]
                    assert len(cycle)%2 and len(cycle)>=3
                    return cycle
    return None

def exact_config(P,i,pts,rows,A,C):
    take=line_interval(rows,A,C)
    if take is None:return None
    ab=[(t,-A*t-C) for t in take]
    assert all(at(r,p)>0 for r in rows for p in ab)
    d=lcm(*(x.denominator for q in ab for x in q))
    Q=[(d*x,d*y) for x,y in pts]
    a,b=[tuple(int(z*d) for z in q) for q in ab]
    assert a!=b
    return Q[:i]+Q[i+1:]+[a,b],(a,b),Q

def explore(P,i,limit=150):
    pts,allrows=cell_rows(P,i)
    rows=compressed(allrows)
    S=supports(rows)
    O=Oracle();edges={};avoids=set()
    O.require(S,True);O.require(S,False)
    try:
        # The horizontal line through the original point is a first useful
        # exact control, if it hits no anchor.
        for t in range(limit):
            res=O.ask()
            if res is None:
                return dict(i=i,kind="solver_unsat",supports=S,octagons=list(edges.values()),t=t)
            A,C=res
            col=[j for j,(x,y) in enumerate(pts) if i!=j and A*x+y+C==0]
            if col:
                for j in col:
                    assert j not in avoids
                    O.ne((*pts[j],1));avoids.add(j)
                continue
            conf=exact_config(P,i,pts,rows,A,C)
            assert conf is not None, (S,A,C)
            Q,(a,b),rescale=conf
            sz,W=convex(Q,stop=9)
            if sz<9:
                assert esmax(Q)[0]==sz
                return dict(i=i,kind="COUNTEREXAMPLE",points=Q,t=t)
            assert a in W and b in W
            j,k=W.index(a),W.index(b)
            if (j+1)%9!=k:j,k=k,j
            assert (j+1)%9==k
            uid={q:l for l,q in enumerate(rescale) if l!=i}
            u=uid[W[j-1]];v=uid[W[(k+1)%9]]
            E=tuple(sorted((u,v)))
            octagon=[i if l==j else uid[p] for l,p in enumerate(W) if l!=k]
            assert len(octagon)==8 and len(set(octagon))==8
            T=[P[x] for x in octagon]
            assert all(ori(p,T[(j+1)%8],q)>0 for j,p in enumerate(T) for k,q in enumerate(T) if k not in (j,(j+1)%8))
            assert E not in edges
            edges[E]=octagon
            cycle=separated(t,edges)
            if cycle:
                return dict(i=i,kind="odd_cycle",cycle=cycle,octagons=list(edges.values()),t=t)
            O.edge((*pts[u],1),(*pts[v],1))
        return dict(i=i,kind="timeout",octagons=list(edges.values()),t=limit)
    finally:
        O.close()

def replay(P,rec):
    from itertools import product
    i=rec['i']
    G=[]
    for O in rec['octagons']:
        assert 0<=i<len(P) and len(O)==8 and i in O and len(set(O))==8 and all(0<=j<len(P) for j in O)
        T=[P[j] for j in O]
        assert all(ori(p,T[(j+1)%8],q)>0 for j,p in enumerate(T) for k,q in enumerate(T) if k not in (j,(j+1)%8))
        j=O.index(i);G.append(tuple(sorted((O[j-1],O[(j+1)%8]))))
    if rec['kind']=='odd_cycle':
        C=rec['cycle']
        assert len(C)%2==1 and len(C)>=3 and len(set(C))==len(C)
        assert all(tuple(sorted((x,C[(j+1)%len(C)]))) in G for j,x in enumerate(C))
        return True
    if rec['kind']!='solver_unsat':return False
    # Independence from the SMT solver: enumerate choices of side for each
    # connected component of the witnessed graph, then choose one positive and
    # one negative support of the polar-derived cell.
    from itertools import product
    pts,allrows=cell_rows(P,i);S=supports(compressed(allrows))
    assert list(map(tuple,rec['supports']))==S
    adj=defaultdict(list)
    for a,b in G:adj[a].append(b);adj[b].append(a)
    seen=set();classes=[]
    for t in adj:
        if t in seen:continue
        side={t:1};Q=[t];seen.add(t)
        for a in Q:
            for b in adj[a]:
                if b not in seen:
                    seen.add(b);side[b]=-side[a];Q.append(b)
                elif side[b]==side[a]:return True
        classes.append(side)
    def feasible(rows):
        # a*A + b*C + c > 0. Remove C by comparing every lower and upper bound.
        U=[x for x in rows if x[1]<0];L=[x for x in rows if x[1]>0]
        lo=hi=None
        def test(a,c):
            nonlocal lo,hi
            if a>0:
                v=F(-c,a);lo=v if lo is None or v>lo else lo
            elif a<0:
                v=F(-c,a);hi=v if hi is None or v<hi else hi
            elif c<=0:return False
            return lo is None or hi is None or lo<hi
        for a,b,c in rows:
            if b==0 and not test(a,c):return False
        for a,b,c in L:
            for d,e,f in U:
                if not test(d*b-a*e,f*b-c*e):return False
        return True
    for signs in product([1,-1],repeat=len(classes)):
        inequalities=[(sgn*sign*pts[j][0],sgn*sign,sgn*sign*pts[j][1]) for X,sgn in zip(classes,signs) for j,sign in X.items()]
        for x,y,w in S:
            for X,Y,W in S:
                if feasible(inequalities+[(x,w,y),(-X,-W,-Y)]):
                    return False
    return True

def readpoints(path,seed=0):
    t=Path(path).read_text();doc=json.loads(t.split("RESULT ")[-1])
    if 'witnesses' in doc:return [tuple(p) for p in doc['witnesses'][seed]['points']]
    return [tuple(p) for p in doc.get('Q',doc.get('points'))]
if __name__=="__main__":
    P=readpoints(sys.argv[1],int(sys.argv[3]) if len(sys.argv)>3 else 0)
    assert len(P)==128 and convex(P)[0]==8
    order=list(range(128));random.Random(63818).shuffle(order)
    for i in order[:int(sys.argv[2])]:
        z=explore(P,i)
        if z['kind']=='COUNTEREXAMPLE':
            print('COUNTEREXAMPLE',json.dumps(z),flush=True);break
        z['independent_replay']=replay(P,z)
        print(json.dumps(z),flush=True)
