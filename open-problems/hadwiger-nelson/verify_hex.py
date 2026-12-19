from fractions import Fraction as F
from math import ceil
N=20000; scale=10**14
r=F(491,1000); L=F(17320508,10000000); U=F(17320509,10000000)
assert L*L < 3 < U*U
sh=[(0,0),(4,2),(2,4),(-2,2),(-4,-2),(-2,-4),(2,-2)]
def bounds(i):
 t=F(i,N); q=1+t*t
 return (1-t*t)/q,2*t/q
def area(A,B,C):
 if min(A,B,C)<=0: return 0
 s=lambda z:max(z,0)**2
 return 4*A*B-s(A+B-C)+s(A-B-C)+s(B-A-C)
H=0
for i in range(N):
 xu,yl=bounds(i); xl,yu=bounds(i+1)
 iv=[(xl/r,xu/r),((xl+L*yl)/(2*r),(xu+U*yu)/(2*r)),((-xu+L*yl)/(2*r),(-xl+U*yu)/(2*r))]
 aa=0
 for h,k in sh:
  a=[1-max(0,lo-j,j-hi)/F(2) for (lo,hi),j in zip(iv,(h,k,k-h))]
  aa+=area(*a)
 weight=2/(1+F(i,N)**2)
 H+=ceil(aa*weight*scale)
ub=F(2*106,333)*H/(3*N*scale)
assert H == 95800673672821153
assert ub < F(3,295)
print('ceiled-sum=',H,'p <=',ub,float(ub),'3/p >=',float(3/ub),'edge lower bound',ceil(3/ub))

