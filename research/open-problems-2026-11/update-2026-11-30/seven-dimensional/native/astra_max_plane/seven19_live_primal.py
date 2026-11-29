"""Constructive 19-cover probe on the surviving true-cut graph families.

No failure of this heuristic is used as a negative result. On a hit,
reconstruct all nineteen actual equations and multiply back all 127 points.
"""
from pathlib import Path
import json,sys,subprocess
from collections import Counter
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_transfer_hull_filter import guard as six
from seven19_triple_hull_guard import test as four
from seven19_five_hull_guard import check as five
from seven19_saturated_folds import guard as sat
from seven19_full_axis_micro import high
from seven19_harmonic_budget import active,active_mass
from seven19_true_primal_seed import recover

def go(table,record,dst,secs=5):
    P=Path(dst);P.mkdir(exist_ok=True,parents=True)
    K=set(json.loads(Path(record).read_text())['closed'])
    s=[(g,p)for g,p,_ in (map(int,l.split())for l in Path(table).read_text().splitlines())if p>=6 and g not in K]
    src=Path(__file__).with_name('seven19_true_primal_seed.cpp')
    exe=P/'hunt';subprocess.run(['c++','-std=c++17','-O3','-march=native',src,'-o',exe],check=True)
    H=sorted(high(24)-set(CUT.values()));U=(1<<64)-1
    for g,p in sorted(s,key=lambda z:-z[1]):
        G=[e for i,e in enumerate(E)if g>>i&1];B=[CUT[e]for e in G];L=19-p
        F=oracle(B,G)|{cube^h for h in CUT.values()}
        why,Fa,q4,q5=sat(g,())
        if why:
            print(g,'already geometric',why,flush=True);continue
        r6,F6=six(G,(),False);r4,F4=four(G,(),False,[d for d,z in q4]);r5,F5=five(G,(),False,q5)
        if r6 or r4 or r5:
            print(g,'already quotient',r6,r4,r5,flush=True);continue
        F|=Fa|F6|F4|F5;lim,C=active(B,L)
        R=[h for h in H if all(h&f for f in F) and active_mass(h,C)>=lim]
        D=[max(0,7-sum(h>>i&1 for h in B))for i in range(1,128)]
        inp=P/f'input{g}';b=P/f'best{g}'
        with inp.open('w')as f:
            print(L,len(R),file=f);print(*D,file=f)
            for h in R:print(h&U,h>>64,file=f)
        rs=subprocess.run([exe,inp,b,str(secs),str(g+197)],capture_output=True,text=True,check=True)
        text=b.read_text().splitlines();v=int(text[0]);I=list(map(int,text[1].split()));assert len(I)==L
        w=B+[R[i]for i in I];height=[sum(h>>i&1 for h in w)for i in range(1,128)]
        assert sum(max(0,7-q)for q in height)==v
        print(g,rs.stdout.strip(),flush=True)
        if v==0:
            q=[[1,*[int(i in e)for i in range(8)]]for e in G]+[recover(R[i])for i in I]
            a=[sum(sum(b[k]for k in range(7)if s>>k&1)==d for d,*b in q)for s in range(1,128)]
            assert a==height and len(q)==19 and min(a)>=7
            (P/'literal-19.json').write_text(json.dumps(dict(g=g,normals=q,coverage=a),separators=(',',':'))+'\n')
            print('PROVED 19 by actual vertex multiplication:',g,dict(Counter(a)),flush=True)
            return

if __name__=='__main__':
    go(*sys.argv[1:])
