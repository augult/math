"""Finite exact outer-cover with branching on arbitrary open pieces.
Every individually admissible insertion cell anywhere in R^2 is located or the
run reports unfinished. No connectivity assumption about valid cells.
"""
from global_delete_cover import *
from adjacent_cell_pair import cellS
from pathlib import Path
from math import gcd

def inner_int(P,L):
    for t in range(1,100000):
        h=[sum(a[j]*t**k for k,a in enumerate(P)) for j in range(3)]
        if all(a*h[0]+b*h[1]+c*h[2] for a,b,c in L):
            return tuple(F(h[j],h[2]) for j in [0,1])
    raise RuntimeError('interior perturbation limit')
def take(P,w):
    out=[]
    for f in P:
        C=f;pieces=[]
        for l in w:
            if not C:break
            C,X=split(C,l)
            if X:pieces.append(X)
        if C:out+=pieces
        else:out.append(f)
    return out
def wedges(Q,ids):
    assert len(set(ids))==len(ids)==8
    L=[line(Q[j],Q[k]) for j,k in zip(ids,ids[1:]+ids[:1])]
    assert all(at(l,Q[k])>0 for h,l in enumerate(L) for k in ids if k not in [ids[h],ids[(h+1)%len(ids)]])
    return [[neg(L[h]),L[h-1],L[(h+1)%len(L)]] for h in range(len(L))]

def gen(doc,i,limit=1100):
    Q,A,L,P=cover(doc,i,True)
    cert=[];G=[];start=time.monotonic(); ids=[k for k in range(len(Q)) if k!=i]
    for r in range(limit):
        if not P:break
        q=inner_int(P[-1],L)
        X=asint(A+[q]);k,C=convex(X,stop=9)
        if k>=9:
            good=[ids[X.index(x)] for x in C if x!=X[-1]]
            W=wedges(Q,good);cert.append({'nonagon_anchors':good})
            assert sum(all(at(h,q)>0 for h in w) for w in W)==1
            for w in W:P=take(P,w)
        else:
            assert k==8
            rows,_=cellS(L,q);assert all(at(h,q)>0 for h in rows)
            G.append(q)
            cert.append({'admissible':[str(z) for z in q],'nfacets':len(rows)})
            P=take(P,rows)
        if r%40==0:print('step',r,len(P),'pieces',len(G),'admissible; seconds',round(time.monotonic()-start,1),flush=True)
    return {'deleted':i,'closed':not P,'remaining_pieces':len(P),'steps':cert}

def verify(doc,rec):
    i=rec['deleted'];Q,A,L,P=cover(doc,i);cells=[]
    for s in rec['steps']:
        if 'nonagon_anchors' in s:
            ids=s['nonagon_anchors'];assert i not in ids
            for w in wedges(Q,ids):P=take(P,w)
        else:
            q=tuple(F(z) for z in s['admissible']);assert all(at(l,q) for l in L)
            X=asint(A+[q]);assert esmax(X)[0]==8
            rows,_=cellS(L,q);assert len(rows)==s['nfacets']
            # ensure rows are true anchor lines, the positivity region exactly
            # one arrangement cell: use integer sign check on each finite vertex
            # and recession ray of dual-described cell against every anchor.
            from adjacent_cell_pair import supports
            H=supports(rows)
            for x,y,z in L:
                sg=1 if at((x,y,z),q)>0 else -1
                assert all(sg*(x*a+y*b+z*c)>=0 for a,b,c in H)
            assert all(not all(at(l,q)>0 for l in other) for other in cells)
            cells.append(rows);P=take(P,rows)
    assert rec['remaining_pieces']==len(P) and rec['closed']==(not P)
    return len(cells)

if __name__=='__main__':
    d=json.load(open(sys.argv[1]));i=int(sys.argv[2]);path=Path(sys.argv[3])
    if len(sys.argv)>4 and sys.argv[4]=='--verify':
        R=json.loads(path.read_text());print('VERIFIED',verify(d,R),R['remaining_pieces']);sys.exit()
    R=gen(d,i);path.write_text(json.dumps(R,separators=(',',':')));print('CLOSED',R['closed'],'admissible',sum('admissible' in s for s in R['steps']),'iterations',len(R['steps']),flush=True)
