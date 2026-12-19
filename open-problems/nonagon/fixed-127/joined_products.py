"""Directed join chart, candidate orientation splits, and exact replay.
Only disjoint pairs remain after the adaptive single-candidate clipping."""
from adaptive_pairs import *
from adjacent_cell_pair import window,evalI,internal_t,multi_oracle
from functools import lru_cache
from math import gcd
from verify_adjacent_cell_pair import complement
Xprev=read('adaptive-10.json')
R=refined(Xprev['polys']);pieces0,grp=pieces(R)
G0={a:j for j,inds in grp.items() for a in inds}
old_pts=[(*q,1) for q in Q]

@lru_cache(None)
def facets(P):
 bxs={(1,0,B),(-1,0,B),(0,1,B),(0,-1,B)}; rows=[]
 for a,b in zip(P,P[1:]+P[:1]):
  x,y,z=a;u,v,w=b
  C=(y*w-z*v,z*u-x*w,x*v-y*u);g=gcd(C[0],gcd(C[1],C[2]))
  if not g:continue
  C=tuple(n//g for n in C)
  if C not in bxs and C not in rows:rows.append(C)
 return rows
@lru_cache(None)
def gen(P):return tuple(generators(P,B))
def sgcar(l,h):return sum(u*v for u,v in zip(l,h))
@lru_cache(None)
def sep(P,T):
 for l in facets(P)+facets(T)+L:
  p=[sgcar(l,h) for h in gen(P)];q=[sgcar(l,h) for h in gen(T)]
  if min(p)>=0>=max(q):return tuple(-t for t in l)
  if max(p)<=0<=min(q):return l
 raise ValueError('no separating anchor line')
def sampleline(P,aa,c):
 U=window(facets(P),aa,1,c)
 assert U
 _,_,lo,hi=U
 if lo is None and hi is None:lo,hi=-1,1
 elif lo is None:lo=hi-2
 elif hi is None:hi=lo+2
 for j in range(2,10000):
  p=evalI(U,(lo+(j-1)*hi)/j)
  if all(u*p[0]+v*p[1]+w for u,v,w in L):return p
 raise RuntimeError('singular section')
def setup(P,T,ori):
 # arrays in (A,C,1) order; sep positive on T, negative on P.
 clauses=[[(s*x,s*z,s*y) for x,y,z in gen(E)] for E in [P,T] for s in [-1,1]]
 a,b,c=sep(P,T);sg=1 if ori else -1
 clauses.append([(-sg*b,0,sg*a)])
 return clauses
@lru_cache(None)
def conditions(W):
 rel=[];lin={-1:set(),-2:set()};both={}
 assert len(set(W))==9 and all(i in (-1,-2) or 0<=i<len(Q) and i!=10 for i in W)
 for h,a in enumerate(W):
  b=W[(h+1)%9]
  for c in W:
   if c in (a,b):continue
   K=(a,b,c);J=[i for i in K if i<0]
   if len(J)==0:assert det(*(old_pts[i] for i in K))>0
   elif len(J)==1:
    z=K.index(J[0]);lin[J[0]].add((K[(z+1)%3],K[(z+2)%3]))
   else:
    h0=next(i for i in K if i>=0)
    z=K.index(h0); s=1 if K[(z+1)%3]==-1 else -1
    assert both.get(h0,s)==s;both[h0]=s
 return lin,both
def cutcond(P,T,W,ori):
 lin,both=conditions(W);bad=[]
 for f,var in [(P,-1),(T,-2)]:
  for a,b in sorted(lin[var]):
   r=line(Q[a],Q[b])
   if min(sgcar(r,h) for h in gen(f))<0:bad.append([var,a,b])
 # To avoid W there must be a strict sign opposite some required oriented sign.
 mult=1 if ori else -1
 clause=[(-s*mult*Q[a][0],-s*mult,-s*mult*Q[a][1]) for a,s in both.items()]
 return bad,clause
def exact_direct(P,T,ori,Ws):
 cls=setup(P,T,ori)
 for W in Ws:
  bad,z=cutcond(P,T,tuple(W),ori)
  if bad:return False
  if not z:return True
  cls.append(z)
 return complement(cls)
def solvechart(P,T,ori,hint,itlim=30):
 req,neq,ask,close=multi_oracle()
 def add(V):
  req([((a,c,b),True) for a,b,c in V])
 seen=set();exclude=[];dirs=setup(P,T,ori)
 for v in dirs:add(v)
 for W in hint:
  W=tuple(W)
  if W in seen:continue
  bad,v=cutcond(P,T,W,ori)
  if bad:continue
  if not v:close();return {'proof':[W]}
  exclude.append(W);seen.add(W);add(v)
 try:
  for it in range(itlim):
   ans=ask()
   if ans is None:
    assert exact_direct(P,T,ori,exclude)
    return {'proof':exclude}
   aa,c=ans
   zeros=[i for i in IDS if aa*Q[i][0]+Q[i][1]+c==0]
   if zeros:
    for i in zeros:neq(old_pts[i])
    continue
   p=sampleline(P,aa,c);q=sampleline(T,aa,c)
   assert (p[0]<q[0])==ori
   W=getcycl(A+[p,q],(1,0,0,1))
   if W is None:
    Z=asint(A+[p,q]);assert esmax(Z)[0]==8;raise RuntimeError(('COUNTEREXAMPLE',Z))
   W=tuple(W)
   assert W not in seen;seen.add(W);bad,v=cutcond(P,T,W,ori)
   if bad:return {'split':bad,'hint':exclude+[W]}
   if not v:return {'proof':[W]}
   exclude.append(W);add(v)
  return {'open':True,'hint':exclude}
 finally:close()
def recurs(P,T,ori,depth,hints):
 sol=solvechart(P,T,ori,hints)
 if 'proof' in sol:return sol
 if 'split' not in sol or depth==0:return {'open':True}
 # Fraction of rule signs covered by either orientation can change only
 # across these anchor-pair lines. Split on the first witnessed obstruction.
 for var,a,b in sol['split']:
  r=line(Q[a],Q[b]);E=P if var==-1 else T
  pos,neg=split(E,r)
  if not pos or not neg:continue
  children=[recurs(f,T,ori,depth-1,sol['hint']) if var==-1 else recurs(P,f,ori,depth-1,sol['hint']) for f in [pos,neg]]
  return dict(wall=[var,a,b],children=children)
 return {'open':True}
def verified(P,T,ori,tree):
 if 'open'in tree:return False
 if 'proof'in tree:
  assert exact_direct(P,T,ori,tree['proof'])
  return True
 var,a,b=tree['wall'];assert var in (-1,-2) and a!=b and a in IDS and b in IDS
 ch=split(P if var==-1 else T,line(Q[a],Q[b]))
 assert all(ch) and len(tree['children'])==2
 st=[verified(f,T,ori,sub) if var==-1 else verified(P,f,ori,sub) for f,sub in zip(ch,tree['children'])]
 return all(st)
def main():
 path=Path('joined-10.json');genmode=sys.argv[1]=='gen'
 out=read(path) if path.exists() else {}
 t=time.monotonic();n=0;nc=0
 for a,b in Xprev['unresolved']:
  key=f'{a},{b}';P,T=pieces0[a],pieces0[b]
  if genmode:
   if key in out:continue
   out[key]=[recurs(P,T,ori,int(sys.argv[2]),[]) for ori in [False,True]]
   path.write_text(json.dumps(out,separators=(',',':')))
  if key not in out:continue
  r=[verified(P,T,ori,tree) for ori,tree in zip([False,True],out[key])]
  n+=1;nc+=all(r);print(key,r,n,nc,'time',round(time.monotonic()-t,1),flush=True)
  if genmode and time.monotonic()-t>int(sys.argv[3]):break
if __name__=='__main__':main()
