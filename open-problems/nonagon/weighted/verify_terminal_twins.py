"""Short separate exact verifier for exclusion of two northeast additions, ES(9).
No polygon search, linear programming, or third-party packages."""
from fractions import Fraction as F
def pts(a,u):
    if min(a,u)==2:return [(0,0)]
    left=pts(a,u-1);right=pts(a-1,u);s=len(left)
    shift=left[-1][1]+(s+len(right)-1)*(max(left[-1][1],right[-1][1])+1)
    return left+[(x+s,y+shift) for x,y in right]
def slope(A,B):return F(B[1]-A[1],B[0]-A[0])
def chain(Q,I,sign):
    assert list(I)==sorted(set(I))
    slopes=[slope(Q[i],Q[j]) for i,j in zip(I,I[1:])]
    assert all((b-a)*sign>0 for a,b in zip(slopes,slopes[1:]))
    m=slopes[-1];x,y=Q[I[-1]]
    return m,y-m*x
def dominates(l,h,X):
    return l[0]>=h[0] and l[0]*X+l[1]>=h[0]*X+h[1]
def replay(u,v,q,C,D,E,G):
    Q=pts(v+1,u+1)[:-1]; X=Q[-1][0]
    assert all(Q[i][j]<Q[i+1][j] for i in range(len(Q)-1) for j in (0,1))
    assert len(C)==v and len(D)==u-1 and D[0]==q
    assert len(E)==v-1 and E[0]==q and len(G)==u
    # Lower bound from existing maximal cap forces extension of q's cup.
    assert dominates(chain(Q,C,-1),chain(Q,D,+1),X)
    # Upper bound from existing maximal cup forces extension of q's cap.
    assert dominates(chain(Q,E,-1),chain(Q,G,+1),X)
    print(f'{len(Q)} points, x-cup <= {u}, x-cap <= {v}: common start {q} verified')
if __name__=='__main__':
    replay(6,4,30,(0,35,53,54),(30,31,32,33,34),(30,49,50),(35,36,38,41,45,54))
    replay(5,5,31,(0,35,55,67,68),(31,32,33,34),(31,35,64,65),(55,56,58,61,68))
    replay(4,6,18,(0,21,36,46,53,54),(18,19,20),(18,21,36,51,52),(46,47,49,54))

