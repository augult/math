"""Coarse pairs: reusable convex seven-anchor polygons for which either
replacement (anywhere in either designated piece) extends the same edge.
An avoiding join-line must separate this edge's endpoints.
"""
from coarse_products import *
from adjacent_cell_pair import multi_oracle
from verify_adjacent_cell_pair import complement
from samecell_split import separated
from itertools import product

def prepare(doc,rec):
    i=rec['deleted'];Q,A,L,P=cover(doc,i);B=2*max(abs(t) for r in L for t in r)**2+2
    H=[generators(p,B) for p in P];return Q,P,H
def seven_mask(Q,H):
    @lru_cache(None)
    def row(a,b):
        l=line(Q[a],Q[b])
        return sum(1<<j for j,h in enumerate(H) if all(sum(u*v for u,v in zip(z,l))>=0 for z in h))
    def evalw(S):
        # S=(a,b,c,d,...) in CCW order; left of preceding and next
        # edge and right of (a,b), thus strictly in the edge extension wedge.
        return row(S[-1],S[0])&row(S[1],S[0])&row(S[1],S[2])
    return evalw

def sevens(doc,rec):
    Q,P,H=prepare(doc,rec);i=rec['deleted']
    seen=set()
    for I in doc['polygons']:
        for k in range(8):
            S=I[:k]+I[k+1:]
            if i in S:continue
            for j in range(7):seen.add(tuple(S[j:]+S[:j]))
    for _,_,I in rec['certified']:
        for z in combinations(I,7):
            if min(z)<0:continue
            S=list(z)
            for j in range(7):seen.add(tuple(S[j:]+S[:j]))
    evalw=seven_mask(Q,H)
    dedup={}
    for S in sorted(seen):
        m=evalw(S)
        if m:dedup.setdefault((m,min(S[0:2]),max(S[0:2])),S)
    return Q,P,H,list(dedup.items())

def dual(Q,H,j,k,G,cap=100):
    req,neq,ask,close=multi_oracle()
    for J in [j,k]:
        for sg in (True,False):req([(v,sg) for v in H[J]])
    chosen={};todo=list(G)
    try:
        for t in range(cap):
            ans=ask()
            if ans is None:return list(chosen.values())
            a,c=ans;bad=[e for e in todo if (a*Q[e[0]][0]+Q[e[0]][1]+c)*(a*Q[e[1]][0]+Q[e[1]][1]+c)>=0]
            if not bad:return None
            # Add several separated edges per iteration.
            for e in bad[:8]:
                chosen[e]=G[e];u=(*Q[e[0]],1);v=(*Q[e[1]],1)
                for sg in (True,False):req([(u,sg),(v,sg)])
                todo.remove(e)
    finally:close()
    return None

def check(Q,P,H,j,k,Ss):
    clauses=[]
    for J in [j,k]:
        for s in (-1,1):
            clauses.append([(s*x,s*w,s*y) for x,y,w in H[J]])
    evalw=seven_mask(Q,H)
    for S in Ss:
        assert len(set(S))==7
        assert all(orient(Q[a],Q[S[(idx+1)%7]],Q[b])>0 for idx,a in enumerate(S) for b in S if b not in (a,S[(idx+1)%7]))
        m=evalw(S);assert m&(1<<j) and m&(1<<k)
        for t in (-1,1):clauses.append([(t*Q[a][0],t,t*Q[a][1]) for a in S[:2]])
    return complement(clauses)

def main(doc,rec,path,run):
    Q,P,H,entries=sevens(doc,rec)
    if not run:
        E=json.load(open(path));checked=set()
        for j,k,Ss in E['certified']:
            assert (j,k) not in checked and [j,k] in rec['unresolved'] and all(rec['deleted'] not in S for S in Ss)
            assert check(Q,P,H,j,k,Ss);checked.add((j,k))
        print('REPLAY VERIFIED',len(checked),'stable coarse products');return
    rows=[];still=[]
    for j,k in rec['unresolved']:
        G={(a,b):S for (m,a,b),S in entries if m>>j&1 and m>>k&1}
        C=separated(0,G)
        if C:
            Ss=[G[tuple(sorted([v,C[(h+1)%len(C)]]))] for h,v in enumerate(C)]
        else:Ss=dual(Q,H,j,k,G)
        if Ss is not None:
            assert check(Q,P,H,j,k,Ss);rows.append([j,k,Ss])
        else:still.append((j,k))
    Path(path).write_text(json.dumps({'certified':rows,'unresolved':still},separators=(',',':')))
    print('stable',len(rows),'remaining',len(still),'distinct/diagonal',sum(j!=k for j,k in still),sum(j==k for j,k in still),flush=True)
if __name__=='__main__':
    d=json.load(open(sys.argv[1]));r=json.load(open(sys.argv[2]));main(d,r,sys.argv[3],len(sys.argv)==4)
