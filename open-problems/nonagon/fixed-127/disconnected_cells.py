"""Look beyond a component isolated in the graph of admissible one-point moves."""
from global_delete_adaptive import *
from adjacent_cell_pair import get_adjacent,advance_pair
from verify_adjacent_cell_pair import verify

def discover(doc,i,n=9):
    Q,A,L,P=cover(doc,i);noted=[];newwedges=[]
    pts,allrows,facets,ok,nrej=get_adjacent(Q,i)
    assert len(ok)==1 and nrej==len(facets)
    P0=tuple(Q[i]); hit={}
    # Compare one sample in each surviving coarse component rather than
    # visiting thousands of cells next to the first admissible sample.
    for depth in range(3):
        Lst=[]
        for piece in P:
            q=inner_int(piece,L); Qq=asint(A+[q]);k,C=convex(Qq,stop=9)
            if k<9:
                cq=(q[0]-P0[0],q[1]-P0[1])
                key=tuple(j for j,r in enumerate(allrows) if at(r,cq)<0)
                if key and key not in hit:hit[key]=cq
                continue
            ids=[j for j in range(len(Q)) if j!=i]
            old=[ids[Qq.index(p)] for p in C if p!=Qq[-1]]
            W=wedges(Q,old)
            rows=[w for w in W if all(at(r,q)>0 for r in w)]
            assert len(rows)==1
            Lst+=take([piece],rows[0])
        P=Lst
    scale=lambda a,b:len(a.symmetric_difference(b))
    pool=[(set(K),q) for K,q in hit.items()]
    selected=[(set(),(F(0),F(0)))]
    while pool and len(selected)<n:
        idx=max(range(len(pool)),key=lambda j:min(scale(pool[j][0],z[0]) for z in selected));selected.append(pool.pop(idx))
    return {'deleted':i,'unique_facets':len(facets),'adjacent_forbidden':nrej,
            'samples':[[str(x),str(y)] for _,(x,y) in selected],
            'sample_sign_distance':[[scale(a,b) for a,q in selected] for b,r in selected]}

def run(doc,rec):
    Q=[tuple(p) for p in doc['Q']];i=rec['deleted'];pts,allrows,facets,OK,nrej=get_adjacent(Q,i)
    assert nrej==len(facets)==rec['adjacent_forbidden'] and len(OK)==1
    V={};dists=[]
    for j,U in enumerate(rec['samples']):
        q=tuple(F(t) for t in U);X=asint(pts[:i]+pts[i+1:]+[q]);assert convex(X)[0]==8;V[(j,)]=(q,*cellS(allrows,q))
    for j,k in combinations(range(len(V)),2):
        q,C,S=V[(j,)];r,D,T=V[(k,)]
        assert sum(at(w,q)*at(w,r)<0 for w in allrows)==rec['sample_sign_distance'][j][k]>0
        for direction in (False,True):
            R=advance_pair(pts,i,allrows,C,D,S,T,q,r,direction)
            print('PAIR',j,k,direction,R['kind'],R['iterations'],flush=True)
            R.update({'removed':i,'cells':[[j],[k]],'direction':direction})
            if R['kind']=='solver_unsat':assert verify(Q,R,(pts,allrows,V))
            yield R
def replay(doc,rec):
    Q=[tuple(p) for p in doc['Q']];i=rec['deleted'];pts,allrows,facets,OK,nrej=get_adjacent(Q,i)
    assert nrej==len(facets)==rec['adjacent_forbidden'] and len(OK)==1
    V={}
    for j,U in enumerate(rec['samples']):
        q=tuple(F(t) for t in U);X=asint(pts[:i]+pts[i+1:]+[q]);assert esmax(X)[0]==8;V[(j,)]=(q,*cellS(allrows,q))
    for j,k in combinations(range(len(V)),2):
        assert sum(at(w,V[(j,)][0])*at(w,V[(k,)][0])<0 for w in allrows)==rec['sample_sign_distance'][j][k]>0
    for R in rec['pair_certificates']:
        assert R['kind']=='solver_unsat' and verify(Q,R,(pts,allrows,V))
    assert len(set((tuple(row['cells'][0]),tuple(row['cells'][1]),row['direction']) for row in rec['pair_certificates']))==len(V)*(len(V)-1)
    return len(V)
if __name__=='__main__':
    d=json.load(open(sys.argv[1]));i=int(sys.argv[2]);op=Path(sys.argv[3])
    if len(sys.argv)>4 and sys.argv[4]=='--verify':
        R=json.load(open(op));print('independent verified',replay(d,R),len(R['pair_certificates']));sys.exit()
    R=discover(d,i);R['pair_certificates']=[];op.write_text(json.dumps(R))
    print('DISCOVERY',R['sample_sign_distance'],flush=True)
    for z in run(d,R):
        R['pair_certificates'].append(z);op.write_text(json.dumps(R,separators=(',',':')))
        if z['kind']=='COUNTEREXAMPLE':break
