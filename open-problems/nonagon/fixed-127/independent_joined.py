"""Independently replay directed line clauses by Fourier–Motzkin elimination.
Uses y=m*x+b instead of the discovery chart A*x+y+C=0; does not call
the SMT library or the discovery/verifier's planar clipping/complement."""
from joined_products import Q,gen,P,grp,pieces0,G0,R,read,IDS,line,split,sep
from itertools import product,combinations,permutations
from fractions import Fraction
from collections import Counter
import json

def strict_feasible(rows):
 pos=[];neg=[];scalar=[]
 for a,b,c in rows:
  if b>0:pos.append((a,b,c))
  elif b<0:neg.append((a,b,c))
  else:scalar.append((a,c))
 for a,b,c in pos:
  for A,B,C in neg:
   scalar.append((b*A-B*a,b*C-B*c))
 lo=hi=None
 for a,c in scalar:
  if not a:
   if c<=0:return False
  else:
   v=Fraction(-c,a)
   if a>0:lo=v if lo is None or lo<v else lo
   else:hi=v if hi is None or hi>v else hi
 return lo is None or hi is None or lo<hi

def feasible_cnf(clauses):
 # Decide strict linear disjunctions by branching on an active literal.
 def rec(prefix,S):
  if not S:return True
  return any(strict_feasible(prefix+[l]) and rec(prefix+[l],S[1:]) for l in S[0])
 return rec([],sorted(clauses,key=len))

def checked_leaf(p,q,forward,sequences):
 HP=gen(p);HQ=gen(q)
 h=sep(p,q);assert all(sum(a*b for a,b in zip(h,z))<=0 for z in HP) and all(sum(a*b for a,b in zip(h,z))>=0 for z in HQ)
 # y=m*x+b; for opposite generator signs in either candidate polygon
 # use sx*(y-m*x-b*w)>0. Intersecting both polygons implies h increases
 # along the directed segment from p to q.
 cls=[[(s*-x,s*-w,s*y) for x,y,w in H] for H in (HP,HQ) for s in (1,-1)]
 s=1 if forward else -1
 cls.append([(s*h[1],0,s*h[0])])
 for W in sequences:
  assert len(W)==len(set(W))==9 and all(i in IDS or i in (-1,-2) for i in W)
  block=set()
  for i,a in enumerate(W):
   b=W[(i+1)%9]
   for t in W:
    if t in (a,b):continue
    triple=[a,b,t]
    cand=[x for x in triple if x<0]
    if not cand:
     (x,y),(X,Y),(u,v)=[Q[j] for j in triple]
     assert (X-x)*(v-y)>(Y-y)*(u-x)
    elif len(cand)==1:
     idx=triple.index(cand[0]);y,z=triple[(idx+1)%3],triple[(idx+2)%3]
     n=line(Q[y],Q[z]);assert all(sum(u*v for u,v in zip(n,r))>=0 for r in (HP if cand[0]==-1 else HQ))
    else:
     idx=next(i for i,j in enumerate(triple) if j>=0); k=triple[idx]
     positive=(triple[(idx+1)%3]==-1)==forward
     # Determinant at anchor positive requires y_k−m*x_k−b>0 in
     # orientation (p,q,k) when p is left of q. Block this condition.
     x,y=Q[k];r=(x,1,-y) if positive else (-x,-1,y)
     assert tuple(-c for c in r) not in block
     block.add(r)
  cls.append(list(block))
 assert not feasible_cnf(cls)
def verify_tree(p,q,forward,t,stat):
 if 'wall' not in t:
  assert set(t)=={'proof'}
  checked_leaf(p,q,forward,t['proof']);stat['leaves']+=1
 else:
  assert set(t)=={'wall','children'}
  v,a,b=t['wall'];assert a in IDS and b in IDS and a!=b and v in (-1,-2)
  f=p if v==-1 else q;ch=split(f,line(Q[a],Q[b]))
  assert all(ch) and len(t['children'])==2
  for e,r in zip(ch,t['children']):verify_tree(e,q,forward,r,stat) if v==-1 else verify_tree(p,e,forward,r,stat)
  stat['splits']+=1
def check_partition():
 co=read('coarse-10.json');st=read('stable-10.json');ad=read('adaptive-10.json');gg=read('joined-10.json')
 allco={(j,k) for j in range(len(P)) for k in range(j,len(P))}
 def check_disjoint(parent,sub1,sub2):
  assert len(set(sub1))==len(sub1) and len(set(sub2))==len(sub2) and set(sub1).isdisjoint(sub2) and set(sub1)|set(sub2)==set(parent)
 check_disjoint(allco,[(j,k) for j,k,S in co['certified']],[tuple(X) for X in co['unresolved']])
 check_disjoint(co0:={tuple(x) for x in co['unresolved']},[(j,k) for j,k,S in st['certified']],[tuple(x) for x in st['unresolved']])
 assert set(tuple(r[:2]) for r in ad['counts'])==set(tuple(x) for x in st['unresolved']) and len(ad['counts'])==len(st['unresolved'])
 children={(a,b) for j,k in st['unresolved'] for a in grp[j] for b in grp[k] if j!=k or a<=b}
 check_disjoint(children,[(a,b) for a,b,C in ad['pairs']],[tuple(x) for x in ad['unresolved']])
 assert set(gg)=={f'{a},{b}' for a,b in ad['unresolved']}
 stat=Counter()
 for a,b in ad['unresolved']:
  assert a!=b;trees=gg[f'{a},{b}'];assert len(trees)==2
  for ori,t in zip((False,True),trees):verify_tree(pieces0[a],pieces0[b],ori,t,stat)
 print('Complete coverage',len(allco),'original coarse products;',len(gg),'final refined products and two directions each;',stat)
if __name__=='__main__':check_partition()
