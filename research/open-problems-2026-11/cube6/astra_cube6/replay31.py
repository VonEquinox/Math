#!/usr/bin/env python3
"""Rebuild all sharp-31 cases from definitions and check 77 upper + positive controls.
Requires Python 3 standard library and a C++17 compiler. No network, scientific Python,
cached lists, ILP solver, or generated input data. Set CXX to change compiler.
"""
from pathlib import Path
from itertools import combinations
from subprocess import run
from collections import Counter
import json, tempfile, os, sys, re, hashlib
P=Path(__file__).resolve().parent
CXX=os.environ.get('CXX','c++')
def call(*cmd):
    p=run(list(map(str,cmd)),capture_output=True,text=True,check=True);return p.stdout
def transform_control(cert,fn):
    co=json.loads(cert.read_text());p2=[sum(1<<j for j in e) for e in combinations(range(7),2)]
    r3=[sum(1<<j for j in e) for e in combinations(range(7),3)]
    # Compute only the low columns' coverage on original six coordinates; the upper
    # columns are precisely 5,41,32,221 and are subtracted from the desired total.
    values=[0]*64
    for st,m in co.items():
       b=list(map(int,st)); t=sorted((v for v in b if v),reverse=True)
       if t not in ([3,1,1],[2,1,1,1],[1,1,1,1,1]): continue
       for x in range(64):
         if sum((1-b[i]) for i in range(6) if x>>i&1)==1:values[x]+=m
    vals=[-sum(n*(-1)**((x&t).bit_count()) for x,n in enumerate(values)) for t in [s^127 for s in r3]+p2]
    assert all(n%8==0 for n in vals);fn.write_text('0 0 '+' '.join(str(n//8) for n in vals)+'\n')
def main():
    from verify import check
    for name in ['cover-11-28-cyclic.json','cover-20-49-cyclic.json','cover-31-77-cyclic.json','cert-51-0.json']:
        cy=check(P/name);print(name,dict(sorted(Counter(cy.values()).items())))
    print(call(sys.executable,P/'verify_walsh.py').strip())
    with tempfile.TemporaryDirectory(prefix='cube6-replay-') as td:
        d=Path(td)
        for n in ['upper_independent','lower_exact','lower_relax_independent']:
           call(CXX,'-std=c++17','-O3',P/(n+'.cpp'),'-o',d/n)
        pre=d/'replay';result=call(d/'upper_independent',pre)
        nums=list(map(int,re.findall(r'high-orbits=(\d+)',result)))
        assert nums==[1,0,0,0,0,0,4,0,0,0,0,7,8,1,11210,2,1]
        print(result,end='')
        ins=d/'replay-lower.txt';reps=d/'replay-high.txt';assert sum(1 for _ in ins.open())==sum(nums)==11234
        print('Fresh high-orbit certificate SHA256:',hashlib.sha256(reps.read_bytes()).hexdigest())
        print('Fresh lower-instance stream SHA256:',hashlib.sha256(ins.read_bytes()).hexdigest())
        ans=call(d/'lower_exact',ins,0,11234)
        assert 'SAT ' not in ans and ans.splitlines()[-1]=='TOTAL 11234 474280 10 0 0 0'
        print('Exact bounded search:',ans.splitlines()[-1])
        indep=call(d/'lower_relax_independent',ins)
        assert indep.splitlines()[-1]=='INDEPENDENT 11234 nodes 261647 quartic-completions 10 parity-survivors 0'
        print(indep,end='')
        for name in ['cover-11-28-cyclic.json','cover-20-49-cyclic.json','cover-31-77-cyclic.json','cert-51-0.json']:
            ctl=d/'control.txt';transform_control(P/name,ctl);z=call(d/'lower_exact',ctl)
            assert 'SAT 0 0' in z
            print('Positive lower-search control:',name,'PASS')
        print('PASS: no 76-plane 31-cover; explicit 77-plane cover verified. f(6,31)=77.')
if __name__=='__main__':main()
