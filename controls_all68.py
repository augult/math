#!/usr/bin/env python3
"""Independent constants and deliberate failures. No negative run proves existence."""
from fractions import Fraction as F
from pathlib import Path
import tempfile, subprocess, os

def arctan(q,n):
    return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))

def constants():
    # 16 atan(1/5) - 4 atan(1/239) = pi; alternate series brackets.
    lo=16*arctan(5,16)-4*arctan(239,7)
    hi=16*arctan(5,17)-4*arctan(239,6)
    if not 314159265358979323 < lo*10**17 < hi*10**17 < 314159265358979324:
        raise ArithmeticError("pi enclosure failed")
    print("Rational Machin bracket: PASS")

# These exact synthetic scenes exercise the parameter-dependent code.
# They are not complete packings and are not used in the proof.
endpoint_cases=r"""
int main(){
    tau={0,1000000};constants();
    // Two path labels can meet in the interior, although their
    // endpoints overlap at nonzero distance.
    Ball v={{{{-10*M,0},0},{{10*M,0},0}},3};
    assert(v.ok(3,true)&&!v.ok(3,false));
    v.e[1].loc.x=-M;
    assert(!v.ok(3,true)); // strict sign now proves distinctness

    auto keeps=[](const Arcs &a,int angle){
        return a.earliest(angle)==angle;
    };
    Arcs w(f);
    v.depth=2;
    v.e[0].loc.x=-43*M;
    v.e[1].loc.x=43*M;
    w.exclude(v,3,F);
    swap(v.e[0],v.e[1]);
    w.exclude(v,3,F);
    // Different obstacles block pi at opposite endpoints. At the
    // midpoint, both are exactly tangent, so pi must be retained.
    assert(keeps(w,halfturn));
    v.e[0].loc.x=-86*M;
    w.exclude(v,3,F);
    assert(keeps(w,halfturn)); // equality at one endpoint
    v.e[0].loc.x=-43*M;
    w.exclude(v,3,F);
    assert(!keeps(w,halfturn)); // strict overlap of the same pair
}
"""

def checks():
    source=Path(__file__).with_name('check_all68.cc').read_text(encoding="utf-8")
    aux='cover(aux_cuts,[&](){Aux a; a.run(totals);});'
    tests=[
        ("stricter ceiling", [('D/8','-D/2')]),
        ("stronger internal charge", [('4855','5055')]),
        ("stricter root margin at 6.8", [('>margin;', '>3000*D;'),
            (aux,'tau={1000000,1000000};constants();Tree t;t.run(true);return 0;')]),
        ("same ceiling at R=6805/1002", [
            (aux,'tau={1002000,1002000};constants();Aux a;a.run(totals);return 0;')]),
        ("single auxiliary interval", [(source.split('constexpr int aux_cuts[]=')[1].split(';')[0],'{0,1000000}')])
    ]
    with tempfile.TemporaryDirectory() as work:
        code=Path(work)/'test.cc'
        exe=Path(work)/'test'
        def run(test):
            code.write_text(test,encoding="utf-8")
            subprocess.run([os.environ.get('CXX','g++'),'-O2','-std=c++17',str(code),'-o',str(exe)],check=True)
            return subprocess.run([str(exe)],text=True,capture_output=True,timeout=300)
        result=run(source.split("int main(){")[0]+endpoint_cases)
        if result.returncode:
            raise RuntimeError(("endpoint cases",result.returncode,result.stderr))
        print("Coincidence, distinct obstacles, equality and strict overlap: PASS")
        for name, changes in tests:
            test=source
            for old,new in changes:
                if old not in test:
                    raise RuntimeError("Missing mutation: "+old)
                test=test.replace(old,new)
            result=run(test)
            if result.returncode!=2 or "FAIL: unresolved" not in result.stderr:
                raise RuntimeError((name,result.returncode,result.stdout,result.stderr))
            print(name+": rejected ("+result.stderr.splitlines()[-1]+")")

if __name__=="__main__":
    constants()
    checks()
