"""Pure genuine maximal/noncut tree using simultaneous 6D, 5D and 4D quotas.

Use only after all standard wedges have been excluded; replays do not invoke
the discovery optimizer. Path space and graph S8 stabilizer are independent
of the discovery solver and no cover is presumed to be invariant.
"""
from pathlib import Path
from collections import Counter
import json, shutil, sys
from seven19_seed_price_replay import CUT,E,cube
from seven19_adaptive_eight import canon,key
from seven19_harmonic_budget import minimum,active
from seven19_direct_fold_conflict import reject
from seven19_transfer_hull_filter import guard as guard6
from seven19_triple_hull_guard import test as guard4
from seven19_first_grid_check import heads
from seven19_adaptive_first import system
from seven19_grid_twofold_checker import check
from seven19_trigger_sources import gen
from seven19_first_grid_check import get

def go(mode, gg, folder, work, depth=6, n3=3, cycle=0, five=0, ad=0, sat=0, active_filter=0, loss_top=0, quad_cap=0):
    assert mode in ('solve','replay','frontier')
    g=int(gg);depth=int(depth);n3=int(n3);p=g.bit_count();assert p in (6,7,8)
    P=Path(folder);W=Path(work);P.mkdir(exist_ok=True,parents=True)
    (W/'price').mkdir(exist_ok=True,parents=True)
    G=[e for j,e in enumerate(E) if g>>j&1]
    B=[CUT[e] for e in G];C=canon(g)
    F0={cube^h for h in CUT.values()};branch=int(cycle);assert branch in (0,1,2,3)
    cycle=bool(branch);five=bool(int(five));ad=int(ad);assert ad in (0,1,2,3,4);start=8-p;sat=bool(int(sat));act=bool(int(active_filter));loss_top=int(loss_top)
    quad_cap=int(quad_cap);assert 0<=quad_cap<=2
    if quad_cap:
        from seven19_three_hull_guard import guard as guard3
    assert 0<=loss_top<=24
    if branch:assert p==8
    literal=frozenset()
    from seven19_five_hull_guard import check as guard5
    from seven19_ad_disjoint import state as AD
    if ad>=2:
        from seven19_joint_cut_exchange import guard as exchange
    if sat:
        from seven19_saturated_folds import guard as saturate
        from seven19_threefold_lift_grid import budget as four_budget
    if p<8:
        Q=heads(g,F0,True)
        filt=lambda V:{h for h in V if all(h&f for f in F0)}
        assert filt(get(g)[-1])==filt(gen(G)[1])
    elif cycle:
        from seven19_c6_tail import cycles
        from seven19_grid_twofold_checker import maximal_sources
        from seven19_expand_twofold import extreme
        from seven19_twofold_sources import chart
        from itertools import combinations
        from seven19_seed_price_replay import oracle
        options=cycles(tuple(G));assert options
        if branch in (2,3):assert len(options)==1
        f,F6=guard6(G,[],False,mode=='replay');b,F4=guard4(G,[],mode=='replay');assert not f and not b
        D=min(options)
        allow=F0|F6|F4|oracle(B,G)
        whole,chord,diam=options[D]
        if branch==2:chord=diam
        filt=lambda vv:{h for h in vv if all(h&v for v in allow) and extreme(h)}
        hh=filt(maximal_sources(D))
        (a,b)=next((a,b)for a,b in combinations(G,2)if ((cube^CUT[a])&(cube^CUT[b]))==D)
        assert hh==filt(chart(a,b)[0])
        A=[h for h in hh if (h&D) in chord]
        if branch==3:
            Q={C((h,r))for h in A for r in hh if not reject(G,B+[h,r])};start=2
        else:
            Q={C((h,))for h in A};start=1
        if branch==2:
            # Under the exact-seven assumption the diameter is the only
            # extra actual quotient cut. Do not forbid proper subtraces
            # of cut masks; only whole rank-seven physical faces.
            literal=frozenset(maximal_sources(D))
        print('actual marked-C6 chord source',g,len(A),len(Q),'branch',branch,'literal bans',len(literal),flush=True)
    else:
        Q={()}
    if mode=='solve':
        import seven19_twofold_sparse_dual as d
        high=d.high(24)-set(CUT.values())
        types=sorted({a for hs in d.signatures().values() for a in hs})
    finished=Counter();Open=set()
    print('six/five/four starts',g,p,len(Q),mode,flush=True)
    print('exact replay configuration',str(P),depth,n3,branch,int(five),ad,int(sat),int(act),loss_top,quad_cap,flush=True)
    for l in range(start,depth+1):
        U=set();out=Counter()
        for S in sorted(Q):
            assert C(S)==S
            M=list(S);k=key(S);h=minimum(S)
            if act:h=max(h,active(B+M,19-len(B)-len(M))[0])
            aD=AD(S)if ad else frozenset()
            if aD is None:
                out['forbidden A/D overlap']+=1
                continue
            forb=literal|aD
            reason=reject(G,B+M) if h<=420 else 'harmonic'
            if reason:
                out['geometric']+=1
                continue
            rs,Fs,q4,q5=saturate(g,S,mode=='replay') if sat else (None,set(),[],[])
            if rs:
                out['loss saturation']+=1
                continue
            qq4=[d for d,_ in q4]
            a,F1=guard6(G,M,False,mode=='replay')
            b,F2=guard4(G,M,mode=='replay',qq4)
            if a or b:
                out['quotient']+=1
                continue
            e,F5=guard5(G,M,mode=='replay',q5) if five else (None,set())
            if e:
                out['quotient']+=1
                continue
            ex,Fex=exchange(g,S,2 if ad==4 else ad,ad==4) if ad>=2 else (None,set())
            if ex:
                out['cut exchange']+=1
                continue
            a3,F3=guard3(g,S,mode=='replay') if quad_cap else (None,set())
            if a3:
                out['exact 3D quotient']+=1
                continue
            F=F0|F1|F2|F5|Fex|Fs|F3;rp=P/(k+'.json');rpw=W/'price'/k
            if mode=='solve' and not rp.is_file() and not (rpw/'open').is_file():
                if d.once(g,M,rpw,high,types,F,h,False,p<8,n3,True,cycle,forb,qq4,act,loss_top,quad_cap):
                    shutil.copyfile(rpw/'cert',rp)
                else:
                    (rpw/'open').touch()
            if rp.is_file():
                ob=json.loads(rp.read_text())
                assert ob['g']==g and tuple(map(int,ob['H']))==S
                if mode=='replay':check(rp,W/'cold'/k,F,h,forb)
                out['price']+=1
                from seven19_grid_twofold_checker import blocks
                if any(len(blocks(int(D)))==5 for D,k,y in ob['quotas']):
                    out['price has real third-fold bonus']+=1
                if any(len(blocks(int(D)))==4 for D,k,y in ob['quotas']):
                    out['price has real fourth-fold bonus']+=1
                if ob.get('loss_caps'):out['price has real loss penalty']+=1
                continue
            top=[d0 for d0,q0 in sorted(four_budget(G,B+M,qq4).items(),key=lambda w:(-w[1],w[0]))[:3]]if sat else ()
            V=system(g,S,'arrangement' if mode=='solve' else 'grid',F,h,False,True,cycle,top,act)
            if mode=='replay':
                assert V==system(g,S,'arrangement',F,h,False,True,cycle,top,act)
            if V and forb:
                vv=[r for r in V[3]if r not in forb]
                V=(len(vv),V[1],V[2],vv)
            if V and not V[0]:
                out['geometric']+=1
                continue
            if not V or l==depth:
                out['open']+=1
                Open.add(S)
                continue
            out['raw next']+=len(V[3])
            U.update(C(S+(v,)) for v in V[3])
        print('six/five/four level',g,l,len(Q),dict(out),'next',len(U),flush=True)
        finished.update(out);Q=U
        if not Q:break
    print('six/five/four full',g,'real original traces',dict(finished),len(Open),'UNDECIDED',flush=True)
    if mode=='replay':
        assert not Open
    else:
        (W/'status').write_text(json.dumps(dict(g=g,stats=finished,open=[[str(h) for h in S] for S in sorted(Open)])))

if __name__=='__main__':
    go(*sys.argv[1:])
