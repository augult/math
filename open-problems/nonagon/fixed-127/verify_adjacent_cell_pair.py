from adjacent_cell_pair import *
from verify_insertion_int import split

def sign(k):return (k>0)-(k<0)

def translated_cells(points,i):
    pts,allrows,facets,OK,nrej=get_adjacent(points,i)
    return pts,allrows,{h:(q,*cellS(allrows,q)) for q,h in OK}

def cycle_check(pts,q,r,orientation,w):
    U=w['cycle'];ids=w['block'];sg=w['signs']
    assert len(set(U))==len(U)==9 and -1 in U and -2 in U
    assert len(ids)==len(sg) and len(ids)==len(set(ids)) and all(i>=0 for i in ids)
    assert all(x in [0,1] for x in sg)
    m={i:x*2-1 for i,x in zip(ids,sg)}
    def trip(a,b,c):
        Z=[a,b,c]
        if -1 in Z and -2 in Z:
            h=next(z for z in Z if z>=0)
            assert h in m
            return m[h]*(1 if orientation else -1)*(1 if Z in [[-1,-2,h],[-2,h,-1],[h,-1,-2]] else -1)
        def arg(j):return q if j==-1 else r if j==-2 else pts[j]
        return sign(ori(*map(arg,Z)))
    for i,a in enumerate(U):
        b=U[(i+1)%9]
        assert all(trip(a,b,j)>0 for j in U if j!=a and j!=b)
    return m

def complement(clauses):
    # All lines have integer coefficients. Bound all finite vertices of their
    # arrangement by Cramer's rule; a full-dimensional cell is pointed because
    # arrangement normals span the parameter plane, so has a finite vertex.
    lines={r for clause in clauses for r in clause if r[0] or r[1]}
    if not any(a[0]*b[1]!=a[1]*b[0] for a,b in combinations(lines,2)):
        # Add harmless lines to locate bounded representatives. These refine
        # the same arrangement without changing formula satisfiability.
        lines|={(1,0,0),(0,1,0)}
    M=max(abs(t) for r in lines for t in r)
    B=2*M*M+2
    pieces=[((-B,-B,1),(B,-B,1),(B,B,1),(-B,B,1))]
    for clause in clauses:
        if any(not (a or b) and c>0 for a,b,c in clause):continue
        L=[r for r in clause if r[0] or r[1]]
        keep=[]
        for P in pieces:
            cur=P;OUT=[]
            for row in L:
                if not cur:break
                pos,cur=split(cur,row)
                if pos:OUT.append(pos)
            if cur:keep.extend(OUT)
            else:keep.append(P)
        pieces=keep
        if not pieces:return True
    return False

def verify(P,record,ready):
    i=record['removed']
    orientation=record['direction']
    V=[None if h is None else tuple(h) for h in record['cells']]
    assert V[0]!=V[1]
    pts,allrows,A=ready
    q,C,S=A[V[0]];r,D,T=A[V[1]]
    assert pts[i]==(0,0)
    # Anchor sets fixed; old center reserved and not allowed in witness cycles.
    clauses=[]
    for E in [S,T]:
        for s in (-1,1):
            clauses.append([(s*x,s*w,s*y) for x,y,w in E])
    h=sep_wall(allrows,q,r)
    x,y,z=h
    s=1 if (at(h,r)>at(h,q))==orientation else -1
    clauses.append([(-s*y,0,s*x)])
    for record0 in record['witnesses']:
        assert i not in record0['cycle'] and all(-2<=t<len(P) for t in record0['cycle'])
        M=cycle_check(pts,q,r,orientation,record0)
        clauses.append([(-d*pts[t][0],-d,-d*pts[t][1]) for t,d in M.items()])
    return complement(clauses)

if __name__=="__main__":
    P=readpoints(sys.argv[1],int(sys.argv[3]) if len(sys.argv)>3 else 0)
    ready={}
    n=0
    t=time.monotonic()
    with open(sys.argv[2]) as f:
        for l in f:
            if l.startswith("#"):continue
            R=json.loads(l)
            if R['kind']!='solver_unsat':continue
            i=R['removed']
            if i not in ready:ready[i]=translated_cells(P,i)
            assert verify(P,R,ready[i]),R
            n+=1
    print("Independently verified cross-cell pair exclusions:",n,"seconds",time.monotonic()-t,flush=True)
