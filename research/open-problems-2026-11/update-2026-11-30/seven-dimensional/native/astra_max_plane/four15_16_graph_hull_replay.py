"""Rebuild both complete 4D 7-fold real cut multigraph atlases cold."""
from pathlib import Path
import hashlib
import subprocess
import sys
from collections import Counter
from four_truecuts import D
from seven19_triple_hull_guard import P,P15,roots

def go(work):
    w=Path(work);w.mkdir(exist_ok=True,parents=True)
    faces=sorted({q>>1 for q in D if q.bit_count()<8},key=lambda q:(-q.bit_count(),q))
    sup=[]
    for h in faces:
        if not any(h&v==h for v in sup):
            sup.append(h)
    assert len(faces)==411
    f=w/'maximal-noncut'
    f.write_text(''.join(str(v)+'\n' for v in sup))
    b=w/'catalog'
    subprocess.run(['c++','-O2','-std=c++17',Path(__file__).with_name('four15_16_fullcut_hull.cpp'),'-o',b],check=True)
    for m,a,z,source in [(15,8,12,P15),(16,5,14,P)]:
        out=w/f'fresh{m}.tsv'
        subprocess.run([b,f,out,'0',str(m),str(a),str(z)],check=True)
        fresh={};cold={}
        for path,Q in [(source,fresh),(out,cold)]:
            for ln in path.read_text().splitlines():
                c,g,s,yes,*t=map(int,ln.split());assert (c,g) not in Q
                assert len(t)==m-c if yes else not t
                assert all(h in faces for h in t)
                Q[c,g]=s,yes
        assert cold==fresh if m==15 else {key:v for key,v in cold.items() if key[0]>=7}==fresh
        assert not any(yes for (c,g),(s,yes) in cold.items() if c<7)
        ct=Counter()
        for (c,g),(s,yes) in cold.items():
            if yes:ct[c]+=s
        assert sum(ct.values())==len(roots(m))
        print('PASS complete unoptimised 4D graph atlas',m,'support',sorted(ct.items()),
              'sha256',hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    go(sys.argv[1])
