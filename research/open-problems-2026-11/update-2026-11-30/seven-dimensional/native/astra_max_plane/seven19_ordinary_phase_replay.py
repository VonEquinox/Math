"""Real seven-dimensional replay calls for the earlier actual graph archive.

By default this prints the recipes and scope. Pass --run and optionally one
or more masks. It never uses the archive's printed "NO" as arithmetic evidence.
See the dependency order in SEVEN19_REPLAY_PHASES_ZH.md.
"""
import argparse,json,re,subprocess,sys,os
from pathlib import Path
A=Path(__file__).resolve().parent
R=A.parent
D=A/'certificate_examples'
P=D/'seven19_promotion'
V=A/'verification_logs'
TABLE=V/'frozen_atlas83.tsv'
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def command_table(W):
    out={}
    def one(g,s,*args):
        assert g not in out
        out[g]=(s,*args)
    def C(s):return D/s
    def w(g):return W/f'graph-{g}'
    for g,data,record,style,depth,c,src in json.loads((V/'earlier_promotion_replay_recipes.json').read_text()):
        one(g,'seven19_promotion_tree.py','replay',g,TABLE,R/data,R/record,w(g),depth,style)
    for g,z in ((220266497,4),(218662944,5),(186779664,5),(55644224,6)):
        one(g,'seven19_adaptive_first.py','replay',g,C(f'seven19_adp{g.bit_count()}_{g}'),w(g),'-',z)
    for g,z in [(149491728,2),(206598208,3)]:
        one(g,'seven19_adaptive_eight.py','replay',g,C(f'seven19_adp8_{g}'),w(g),z)
    for g in [873568,111175744,184854592,206966786,210634754,218702337]:
        one(g,'seven19_mass_eight.py','replay',g,C(f'seven19_mass8_{g}'),w(g),7)
    for g in [110244352,44468288]:
        one(g,'seven19_hull_eight.py','replay',g,C(f'seven19_hull8_{g}'),w(g),7)
    for g in [206963744,210636832]:
        one(g,'seven19_eight_branch_replay.py',g,C(f'seven19_p8_{g}'),w(g))
    for g in [118884354,186679297,172363780]:
        one(g,'seven19_triple_tree.py','replay',g,C(f'seven19_triple_tree/{g}'),w(g),7,3)
    for g in [218693633,52560928]:
        one(g,'seven19_triple_tree.py','replay',g,C(f'seven19_five_hull/{g}'),w(g),7,3,0,1)
    for g in [15400960,185205252,206962816,153158672]:
        opts=(7,3,0,1,2,1) if g==15400960 else (7,3,0,1,2,1,1)
        one(g,'seven19_triple_tree.py','replay',g,C(f'seven19_saturated_exchange/{g}'),w(g),*opts)
    g=174195200;one(g,'seven19_triple_tree.py','replay',g,C(f'seven19_signed_loss/{g}'),w(g),7,3,0,1,2,1,1,8)
    one(206598145,'seven19_last_eight_replay.py',w(206598145))
    one(220332033,'seven19_first_six_graph_replay.py',w(220332033))
    one(220334080,'seven19_degree_four_replay.py','broom',w(220334080))
    one(220333088,'seven19_degree_four_replay.py','fork',w(220333088))
    one(220336128,'seven19_six_star_replay.py',w(220336128))
    from seven19_final_ten_replay import BANK
    for g in BANK:one(g,'seven19_final_ten_replay.py',w(g),g)
    closed=set(json.loads((P/'frozen0.json').read_text())['closed'])
    hand={186781712,119670816}
    assert set(out)==closed-hand, (closed-hand-set(out),set(out)-closed)
    return out,hand
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('work');p.add_argument('graphs',type=int,nargs='*');p.add_argument('--run',action='store_true')
    o=p.parse_args();W=Path(o.work).resolve()
    G,hand=command_table(W)
    chronology=json.loads((P/'frozen0.json').read_text())['closed']
    pre=json.loads((P/'frozen37.json').read_text())['closed']
    assert chronology[:len(pre)]==pre and len(pre)==31
    subset=o.graphs or chronology
    assert set(subset)<=set(G)|hand
    for i,g in enumerate(subset):
        if not o.graphs and i==len(pre):
            r=[sys.executable,'-B',str(A/'seven19_all_wedges.py'),'replay',str(TABLE),str(P/'frozen37.json'),str(D/'seven19_wedges37'),str(W/'before-pure-normal-form'), '1']
            print('WEDGE GATE', ' '.join(r),flush=True)
            if o.run:subprocess.run(r,cwd=R,env=env,check=True)
        if g in hand:print(g,'hand proof SEVEN19_SOURCELESS_TREES_ZH.md');continue
        s,*args=G[g];r=[sys.executable,'-B',str(A/s),*map(str,args)];print(g,' '.join(r),flush=True)
        if o.run:subprocess.run(r,cwd=R,env=env,check=True)
