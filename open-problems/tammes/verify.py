"""Verify the normalized sphere packings and the old comparison witnesses, using integers only."""
from pathlib import Path
import json, hashlib
from decimal import Decimal
R=Path(__file__).resolve().parent
def check(ok,why):
    if not ok: raise ValueError(why)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
for result in json.loads((R/'cases.json').read_text()):
    n,t=result['n'],result['new']; q=10**12
    data=(R/f'{n}.csv').read_bytes()
    check(hashlib.sha256(data).hexdigest()==result['sha256'],'File digest')
    X=[tuple(map(int,l.split(','))) for l in data.decode().splitlines()]
    check(len(X)==n and all(len(x)==3 and x!=(0,0,0) for x in X),'Dimensions')
    check(0<t<q,'Threshold')
    M=[dot(x,x) for x in X];pairs=0
    for i in range(n):
        for j in range(i):
            a=dot(X[i],X[j]); pairs+=1
            if a>0: check(a*a*q*q<=t*t*M[i]*M[j],f'Pair {i+1},{j+1}')
    y,z=result['prior_witness'];a=dot(y,z);b=dot(y,y)*dot(z,z)
    check(a>0 and a*a*q*q>t*t*b,'Strict improvement on prior pair')
    c=int(Decimal(result['old'])*q)
    check((c-1)**2*b < a*a*q*q <= c*c*b,'Published rounding cross-check')
    print(f'PASS: {n} nonzero directions, {pairs} pairs, cosine <= {t}/{q}; prior witness strictly worse.')
