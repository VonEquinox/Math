"""Search for natural certificates that actually use 3D positive credit."""
from collections import Counter
from pathlib import Path
import json,os,sys
from seven19_fourfold_lift_grid import budget
from seven19_grid_twofold_checker import blocks,check
from seven19_triple_hull_guard import test as guard4
from seven19_transfer_hull_filter import guard as guard6
from seven19_five_hull_guard import check as guard5
from seven19_joint_cut_exchange import guard as exchange
from seven19_saturated_folds import guard as saturate
from seven19_harmonic_budget import minimum,active
from seven19_ad_disjoint import state as disjoint
from seven19_seed_price_replay import CUT,cube,E
import seven19_twofold_sparse_dual as d
def case(o,work,types,high):
    g=o['g'];S=tuple(map(int,o['H']));G=[e for i,e in enumerate(E)if g>>i&1];B=[CUT[e]for e in G]+list(S)
    h=max(active(B,19-len(B))[0],minimum(S));aD=disjoint(S)
    rs,Fs,Q4,Q5=saturate(g,S,True)
    Q4=[dd for dd,z in Q4]
    a,F1=guard6(G,list(S),False,True);b,F2=guard4(G,list(S),True,Q4)
    c,F5=guard5(G,list(S),True,Q5);ex,Fex=exchange(g,S,2,True)
    if rs or a or b or c or ex or aD is None:return None
    F={cube^h for h in CUT.values()}|Fs|F1|F2|F5|Fex
    if not d.once(g,list(S),work,high,types,F,h,False,True,3,False,False,aD,Q4,True,2,1):return False
    f=work/'cert';ob=json.loads(f.read_text())
    if not any(len(blocks(int(z)))==4 for z,q,p in ob['quotas']):return False
    check(f,work/'cold',F,h,aD)
    print('PASS robust exact certificate with genuine four-fold bonus',g,work,flush=True)
    return True
if __name__=='__main__':
    p=Path(sys.argv[1]);p.mkdir(parents=True,exist_ok=True)
    N=int(sys.argv[2])
    C=Counter();V=[]
    for z in map(Path,sys.argv[3:]):
        for f in sorted(z.glob('*.json')):
            o=json.loads(f.read_text());S=tuple(map(int,o['H']))
            rows=budget(o['g'],S)
            if rows:V.append((-max(rows.values()),-len(S),f,o))
    H=d.high(24)-set(CUT.values());T=sorted({a for hs in d.signatures().values()for a in hs})
    for k,l,f,o in sorted(V)[:N]:
        C[str(case(o,p/f.stem,T,H))]+=1
        print(f,k,l,dict(C),flush=True)
