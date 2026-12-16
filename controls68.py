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

def negative():
    source=Path(__file__).with_name('check68.cc').read_text(encoding="utf-8")
    tests=[
        ("stricter ceiling", [('D/8','-D/2')]),
        ("stronger internal charge", [('4855','5055')]),
        ("stricter root margin", [('>margin;', '>3000*D;')]),
        ("radius 6.4, same charges", [('P=63,B=53,F=43,H=33,K=23','P=59,B=49,F=39,H=29,K=19'),
                                     ('68-5*','64-5*'),('(43-5*v.depth)','(39-5*v.depth)')])
    ]
    with tempfile.TemporaryDirectory() as work:
        code=Path(work)/'test.cc'
        exe=Path(work)/'test'
        for name, changes in tests:
            test=source
            for old,new in changes:
                if old not in test:
                    raise RuntimeError("Missing mutation: "+old)
                test=test.replace(old,new)
            code.write_text(test,encoding="utf-8")
            subprocess.run([os.environ.get('CXX','g++'),'-O2','-std=c++17',str(code),'-o',str(exe)],check=True)
            result=subprocess.run([str(exe)],text=True,capture_output=True,timeout=120)
            if result.returncode!=2 or "FAIL: unresolved" not in result.stderr:
                raise RuntimeError((name,result.returncode,result.stdout,result.stderr))
            print(name+": rejected ("+result.stderr.splitlines()[-1]+")")

if __name__=="__main__":
    constants()
    negative()
