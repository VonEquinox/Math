"""Exact replays and explicit overprice witness after stripping only the 3D price."""
from pathlib import Path
import json,sys
from seven19_grid_twofold_checker import blocks,check,maskclass,maximal_sources
from seven19_threefold_lift_grid import arrangement
from seven19_three_hull_guard import guard as guard3
from seven19_triple_hull_guard import test as guard4
from seven19_transfer_hull_filter import guard as guard6
from seven19_five_hull_guard import check as guard5
from seven19_joint_cut_exchange import guard as exchange
from seven19_saturated_folds import guard as saturate
from seven19_harmonic_budget import minimum,active,mass,active_mass
from seven19_ad_disjoint import state as disjoint
from seven19_seed_price_replay import CUT,cube,E,oracle
from seven19_responder_matching import exact

def case(f,W):
    o=json.loads(f.read_text())
    g=o['g'];S=tuple(map(int,o['H']));G=[e for i,e in enumerate(E)if g>>i&1];B=[CUT[e]for e in G]+list(S)
    ac=active(B,19-len(B));h=max(ac[0],minimum(S));aD=disjoint(S)
    rs,Fs,Q4,Q5=saturate(g,S,True);Q4=[d for d,z in Q4]
    a,F1=guard6(G,list(S),False,True);b,F2=guard4(G,list(S),True,Q4)
    c,F5=guard5(G,list(S),True,Q5);ex,Fex=exchange(g,S,2,True)
    assert not(rs or a or b or c or ex) and aD is not None
    F={cube^h for h in CUT.values()}|Fs|F1|F2|F5|Fex
    check(f,W/'cold',F,h,aD)
    # Find an explicit actual overprice row certifying that keeping the other
    # integer prices and deleting only the positive 3D term cannot separate.
    F|=oracle(B,G)
    R=[(int(d),k,w)for d,k,w in o['quotas']if len(blocks(int(d)))==4]
    Q=[(int(d),k,w)for d,k,w in o['quotas']if len(blocks(int(d)))>4]
    assert len(R)==1
    M,MP=o.get('responder',[0,0]);Y=o['y'];L=o['L']
    assert o['active_mass']
    from seven19_fourfold_lift_grid import sources
    pool=set().union(*(sources(d) for d,k,w in R),
                     *((arrangement(d)if len(blocks(d))==5 else maximal_sources(d))for d,k,w in Q))
    response=set()
    if MP:
        m,response=exact(G,S,F,h,True)
        assert m==M;pool|=response
    pool-=set(CUT.values())
    C={d:maskclass(d)for d,k,w in Q}
    Z=[(int(d),w)for d,k,w in o.get('loss_caps',[])];out=[]
    Rt=o['goal']-sum(k*w for d,k,w in R)
    for v in sorted(pool):
        if v in aD or mass(v)<h or not all(v&w for w in F) or active_mass(v,ac[1])<ac[0]:continue
        span=sum(y for i,y in enumerate(Y,1)if v>>i&1)
        span+=sum(w for d,k,w in Q if (v&d) in C[d])
        span+=MP*(v in response)
        span-=sum(w for d,w in Z if not v&d)
        if L*span>=Rt:
            out.append((L*span-Rt,v,span))
            break
    if out:
        gap,v,span=out[0]
        print('PASS 3D credit strictly needed for this price vector',f.name,'L',L,'q',R[0][1],'old removed target',Rt,'actual row',v,'row price',span,'negative margin',gap,flush=True)
        W.mkdir(exist_ok=True,parents=True)
        (W/'overprice.json').write_text(json.dumps({'trace':str(v),'price':span,'L':L,'target_without_3D':Rt},separators=(',',':')))
        return True
    print('PASS true 3D price, no bounded overprice witness found for comparison',f.name,flush=True)
    return False

if __name__=='__main__':
    W=Path(sys.argv[1]);F=Path(__file__).parent/'certificate_examples'/'fourfold_value_checks'
    n=0
    for f in sorted(F.glob('*.json')):n+=case(f,W/f.stem)
    print('number of explicit exact ablations',n,flush=True)
