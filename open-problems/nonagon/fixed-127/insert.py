from es9 import *
from ctypes import *
from ctypes.util import find_library
import sys,time,json
from math import gcd,lcm

Q=list(sorted(standard(9)));n=len(Q)
def line(a,b):
    if a==b:raise ValueError
    ux,uy=b[0]-a[0],b[1]-a[1]
    aa,bb,cc=-uy,ux,a[0]*uy-a[1]*ux
    g=gcd(aa,gcd(bb,cc))
    return aa//g,bb//g,cc//g

def at(L,p):
    return L[0]*p[0]+L[1]*p[1]+L[2]

def hull(P):
    S=sorted(set(P))
    if len(S)<=1:return S
    def chain(S):
        H=[]
        for p in S:
            while len(H)>1 and ori(H[-2],H[-1],p)<=0:H.pop()
            H.append(p)
        return H
    return chain(S)[:-1]+chain(reversed(S))[:-1]
    
def zm():
    z=CDLL(find_library("z3"))
    Ptr=c_void_p;Int=c_uint;Y=c_char_p
    def make(name,out,*ins):
        f=getattr(z,"Z3_"+name)
        f.argtypes=ins; f.restype=out; return f
    cfg=make("mk_config",Ptr)()
    c=make("mk_context",Ptr,Ptr)(cfg); make("del_config",None,Ptr)(cfg)
    real=make("mk_real_sort",Ptr,Ptr)(c)
    const=make("mk_const",Ptr,Ptr,Ptr,Ptr); sym=make("mk_string_symbol",Ptr,Ptr,Y)
    xy=[const(c,sym(c,i),real) for i in [b"x",b"y"]]
    mknum=make("mk_numeral",Ptr,Ptr,Y,Ptr)
    nv=lambda q:mknum(c,str(q).encode(),real)
    mul=make("mk_mul",Ptr,Ptr,Int,POINTER(Ptr)); add=make("mk_add",Ptr,Ptr,Int,POINTER(Ptr))
    arg=lambda V:(Ptr*len(V))(*V)
    gt=make("mk_gt",Ptr,Ptr,Ptr,Ptr); lt=make("mk_lt",Ptr,Ptr,Ptr,Ptr); eq=make("mk_eq",Ptr,Ptr,Ptr,Ptr)
    neg=make("mk_not",Ptr,Ptr,Ptr)
    disj=make("mk_or",Ptr,Ptr,Int,POINTER(Ptr))
    s=make("mk_solver",Ptr,Ptr)(c);make("solver_inc_ref",None,Ptr,Ptr)(c,s)
    put=make("solver_assert",None,Ptr,Ptr,Ptr)
    check=make("solver_check",c_int,Ptr,Ptr)
    model=make("solver_get_model",Ptr,Ptr,Ptr);ev=make("model_eval",c_bool,Ptr,Ptr,Ptr,c_bool,POINTER(Ptr))
    rs=make("get_numeral_string",Y,Ptr,Ptr)
    @lru_cache(None)
    def ast(L):
        xx=mul(c,2,arg([nv(L[0]),xy[0]])); yy=mul(c,2,arg([nv(L[1]),xy[1]]))
        return add(c,3,arg([xx,yy,nv(L[2])]))
    zero=nv(0)
    def block(W):
        ps=(lt(c,ast(W[0]),zero),gt(c,ast(W[1]),zero),lt(c,ast(W[2]),zero))
        put(c,s,disj(c,3,arg(ps)))
    def unline(L):
        put(c,s,neg(c,eq(c,ast(L),zero)))
    def query():
        v=check(c,s)
        if v==-1:return None
        if v!=1:raise RuntimeError('solver unknown')
        md=model(c,s); oo=[]
        for V in xy:
            o=Ptr()
            if not ev(c,md,V,True,byref(o)):raise ValueError
            oo.append(Fraction(rs(c,o.value).decode()))
        return tuple(oo)
    return block,unline,query

if __name__=="__main__":
    if len(sys.argv)>1:
        seed=int(sys.argv[1])
        rr=random.Random(seed)
        while True:
            base=[(x,rr.randrange(-20,21)) for x in range(8)]
            if all(ori(*z) for z in combinations(base,3)):break
        Q=list(sorted(standard(9,base)))
    lookup={p:i for i,p in enumerate(Q)}    
    f,ne,ask=zm();lines={}
    for i,j in combinations(range(n),2):
        L=line(Q[i],Q[j])
        lines[L if L[0]>0 or (L[0]==0 and L[1]>0) else tuple(-z for z in L)]=(i,j)
    assert len(lines)==n*(n-1)//2
    certificate=[];walls=set();total=[]
    t=time.monotonic()
    for r in range(10000):
        p=ask()
        if p is None:
            print("UNSAT",r,"time",time.monotonic()-t,"polygons",len(certificate),"walls",len(walls),flush=True)
            print("CERTIFICATE",json.dumps({"Q":Q,"polygons":certificate,"walls":[lines[L] for L in sorted(walls)]}),flush=True)
            break
        # A nonempty new open region always has general-position rational witnesses;
        # prohibit only lines actually encountered in a candidate and retry.
        bad=[L for L in lines if at(L,p)==0]
        if bad:
            for L in bad:
                assert L not in walls
                ne(L);walls.add(L)
            continue
        a=lcm(*(q.denominator for q in p)); pp=tuple(int(a*v) for v in p)
        QQ=[(a*x,a*y) for x,y in Q];lk={q:i for i,q in enumerate(QQ)}
        k,C=esmax(QQ+[pp],stop=9)
        if k<9:
            print("POTENTIAL 129 POINT COUNTEREXAMPLE",p,k,flush=True)
            break
        C=hull(C); assert len(C)==k and pp in C
        t0=C.index(pp);old=C[:t0]+C[t0+1:]
        cert=[lk[q] for q in old]
        H=[line(old[i],old[(i+1)%len(old)]) for i in range(len(old))]
        H=[line(Q[cert[i]],Q[cert[(i+1)%len(cert)]]) for i in range(len(cert))]
        w=[at(L,p) for L in H]
        assert len(H)==8 and sum(v<0 for v in w)==1
        for i in range(8):f((H[i-1],H[i],H[(i+1)%8]))
        certificate.append(cert)
        if len(certificate)%50==0:print("Iteration",r,"polys",len(certificate),"walls",len(walls),"elapsed",time.monotonic()-t,flush=True)
