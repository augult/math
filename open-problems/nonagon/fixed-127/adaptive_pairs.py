"""Refine only the feasible two-point worklist using target-specific
single-candidate witness wedges. Retain all children of clipping; cover
the resulting products with seven-anchor line separation and convex cycles.
"""
import json,sys,time,itertools,random
from pathlib import Path
from math import lcm
from stable_octagons import *
from adjacent_cell_pair import asint
from global_delete_adaptive import take,wedges
from global_delete_cover import canon
from collections import defaultdict
def read(n):return json.loads(Path(n).read_text())
d=read('insertion-k9-seed30.json'); orig=read('coarse-10.json'); st=read('stable-10.json')
Q,A,L,P=cover(d,10);B=2*max(abs(t) for r in L for t in r)**2+2
IDS=[j for j in range(len(Q)) if j!=10]
I0=read('full-cells-10.json'); active=sorted({j for pair in st['unresolved'] for j in pair})
def hom(p):
 den=lcm(*(x.denominator for x in p));return tuple(int(x*den) for x in p)+(den,)
def sample(P,L,t):
 # Positive barycentric weights. Check all anchor orientations.
 for t1 in range(t,t+100):
  weights=[1+(j+t1)**2*(t1+3)**(j%3) for j in range(len(P))]
  h=[sum(a[k]*w for a,w in zip(P,weights)) for k in range(3)]
  if all(u*h[0]+v*h[1]+w*h[2] for u,v,w in L):return F(h[0],h[2]),F(h[1],h[2])
 return inner_int(P,L)
def getcycl(I,linear):
 T=asint(I);p,q,r,s=linear
 X=[(p*x+q*y,r*x+s*y) for x,y in T];ids=IDS+[-1,-2][:len(I)-len(IDS)]
 k,U=convex(X,stop=9)
 return [ids[X.index(y)] for y in U[:9]] if k>=9 else None
def gen_polys(nround):
 involved=set(j for pair in st['unresolved'] for j in pair)
 polys={tuple(step['nonagon_anchors']) for step in I0['steps'] if 'nonagon_anchors' in step}
 # the seven-to-eight and related pools can be enriched on request, never used
 # by verification unless supported by an explicit nine-cycle/edge witness.
 for t in range(nround):
  t0=time.monotonic(); new=0
  for j in involved:
   S=sample(P[j],L,t*20+1)
   lin=[(1,0,0,1),(0,1,-1,0),(1,3,0,1),(-1,0,0,-1)][t%4]
   U=getcycl(A+[S],lin)
   if U and -1 in U:
    w=tuple(v for v in U if v!=-1)
    if w not in polys:new+=1;polys.add(w)
  print('discovery round',t,new,round(time.monotonic()-t0,1),flush=True)
 return sorted(polys)
def refined(polys):
 W=[]
 for I in polys:
  assert len(I)==8 and all(0<=j<128 and j!=10 for j in I)
  W+=wedges(Q,I)
 W=list(dict.fromkeys(tuple(w) for w in W))
 R={j:[P[j]] for j in active}
 for w in W:
  for j in active:R[j]=take(R[j],w)
 return R
def pieces(R):
 pp=[];group={}
 for j in sorted(R):
  group[j]=list(range(len(pp),len(pp)+len(R[j])));pp+=R[j]
 return pp,group
def sevenlib():
 seeds=set()
 for I in d['polygons']:
  for k in range(8):
   S=I[:k]+I[k+1:]
   if 10 in S:continue
   for j in range(7):seeds.add(tuple(S[j:]+S[:j]))
 for _,_,W in orig['certified']:
  for S in itertools.combinations(W,7):
   if min(S)<0:continue
   for j in range(7):seeds.add(tuple(S[j:]+S[:j]))
 return seeds
def clauses(H,j,k,edges):
 c=[]
 for J in (j,k):
  for s in (-1,1):c.append([(s*x,s*w,s*y) for x,y,w in H[J]])
 for a,b in edges:
  for s in (-1,1):c.append([(s*Q[i][0],s,s*Q[i][1]) for i in (a,b)])
 return c
def newgen(polys,fn,maxseconds=50):
 t0=time.monotonic();R=refined(polys); pp,grp=pieces(R);H=[generators(f,B) for f in pp]
 seeds=sevenlib(); m=seven_mask(Q,H)
 for I in polys:
  for k in range(8):
   S=I[:k]+I[k+1:]
   for j in range(7):seeds.add(tuple(S[j:]+S[:j]))
 D={}
 for S in sorted(seeds):
  mask=m(S)
  if mask:D.setdefault((mask,*sorted(S[:2])),S)
 def witnesses(i,j):
  G={(a,b):S for (mask,a,b),S in D.items() if mask>>i&1 and mask>>j&1}
  odd=separated(0,G)
  if odd:return [G[tuple(sorted([a,odd[(z+1)%len(odd)]]))] for z,a in enumerate(odd)]
  # use exact planar clipping directly (generation and verification can differ).
  # small witness cores found by z3.
  return dual(Q,H,i,j,G,60)
 out={'polys':polys,'active':active,'groups':grp,'pairs':[],'unresolved':[],'counts':[]}
 print('refined groups',[(j,len(r)) for j,r in R.items()],'sevens',len(D),flush=True)
 for j,k in st['unresolved']:
  closed=0;total=0
  for a in grp[j]:
   for b in grp[k]:
    if j==k and a>b:continue
    total+=1
    cert=witnesses(a,b)
    if cert is not None:
     out['pairs'].append([a,b,cert]);closed+=1
    else:out['unresolved'].append([a,b])
  out['counts'].append([j,k,closed,total])
  Path(fn).write_text(json.dumps(out,separators=(',',':')))
  if time.monotonic()-t0>maxseconds:break
 print('processed',len(out['counts']),'complete coarse',sum(x==y for j,k,x,y in out['counts']),'leaf results',len(out['pairs']),len(out['unresolved']),flush=True)
def replay(x):
 R=refined(x['polys']);pp,groups=pieces(R);assert groups=={int(k):v for k,v in x['groups'].items()}
 H=[generators(f,B) for f in pp];record={}
 for j,k,C in x['pairs']:
  assert (j,k) not in record
  assert check(Q,pp,H,j,k,C);record[(j,k)]=1
 for j,k in x['unresolved']:
  assert (j,k) not in record;record[(j,k)]=0
 used=set()
 for j,k,got,total in x['counts']:
  assert [j,k] in st['unresolved'] and (j,k) not in used;used.add((j,k))
  D=[record[a,b] for a in groups[j] for b in groups[k] if j!=k or a<=b]
  assert sum(D)==got and len(D)==total
 print('CHECKED',len(record),'refined region products; newly ruled out',sum(a==b for j,k,a,b in x['counts']),'of the original remaining 71')
if __name__=='__main__':
 path='adaptive-10.json'
 if sys.argv[1]=='gen':
  pol=gen_polys(int(sys.argv[2]));Path('adaptive-10-polys.json').write_text(json.dumps(pol));newgen(pol,path)
 elif sys.argv[1]=='resume':newgen(read('adaptive-10-polys.json'),path,int(sys.argv[2]))
 else:replay(read(path))
