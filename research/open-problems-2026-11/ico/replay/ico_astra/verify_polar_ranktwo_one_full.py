"""Verify that no two polar pentavalent targets can be supported on at most three balanced signed-line slots. Thus a six-dimensional rank-two residual has at most one rank-two local block. No constraint on residual rank of the outside individual heights. --full also derives <=3 real line slots and the joint atom library."""
from verify_polar_rankone_six import h,run
from polar_rankone_four_line import reps,prlist,S,O
from deleted_ten_half import catalog,AR,AC
from refined_cnf import encode,load
from polar_ranktwo_two_choices import gen
from itertools import combinations
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,json,gzip,tempfile,subprocess,hashlib

def main():
 if '--full'in sys.argv:
  run([sys.executable,'verify_polar_ranktwo_three_line_slots.py']);run([sys.executable,'verify_polar_joint_capacity_witness.py'])
 # Verify ALL twelve seed submatrix lower bounds, not just JSON success flags. No dependence on fold as a reduction of the unknown global factorization; every investigated submatrix is literal.
 full=load(False);f=h/'half_delete';meta=[json.loads(p.read_text())for p in f.glob('*.json')];meta=[x for x in meta if x.get('verified')];assert len(meta)==12
 def seed(m):
  r=[i for i in AR if m['type']!='r'or i!=m['deleted']];c=[i for i in AC if m['type']!='c'or i!=m['deleted']];z=[[full[i][j]for j in c]for i in r];key=m['type']+str(m['deleted']);
  with tempfile.TemporaryDirectory(prefix='p_min10_')as td:
   t=Path(td);cn=t/'a';pf=t/'p';encode(z,9,cn,m['anchor']);assert m['sha256']==hashlib.sha256(cn.read_bytes()).hexdigest();pf.write_bytes(gzip.decompress((f/(key+'.drat.gz')).read_bytes()));v=run(['/tmp/ico_drattrim',cn,pf],text=True,capture_output=True).stdout;assert 's VERIFIED'in v;return key
 with ThreadPoolExecutor(max_workers=3)as pp:
  for a in pp.map(seed,meta):print('PASS reconstructed rank>=10 minor DRAT seed',a,flush=True)
 H=catalog();assert len(H)==1080;P={j for j in range(32)if sum(S[i][j]==O for i in range(30))==5};assert len(P)==12 and all(any(not(a&(1<<j|1<<k))for a,b in H)for j,k in combinations(P,2));print('PASS 1080 exact physical submatrices; for ANY two true singleton pentavalent targets one submatrix avoids both columns, so remaining nine arbitrary labels suffice only at rank<=9, impossible.',flush=True)
 # Use alternative joint geometry oracle for the 667 single-edge chambers per physical pair, enriching, not restricting, each actual cell's optional support.
 out=run([sys.executable,'polar_two_block_tenminor.py'],capture_output=True,text=True).stdout;print(out.strip(),flush=True);x=json.loads((h/'polar_ranktwo2_tenminor.json').read_text());
 for D,ls in x:
  t=json.loads((h/('polar_ranktwo2_numeric_'+'_'.join(map(str,D))+'.json')).read_text());s=next(u for u in t['profiles']if u['ip']==3);a=dict(ls)[3];assert set(a)==set(range(len(s['old'])));assert len(s['old'])==(246 if D[1]==6 else 256)
 for d,n in reps(2):
  got=[(i,p)for i,p in enumerate(prlist(d))if len(p)<=3 and max(sum(t>>j&1 for t in p)for j in d)<=2];assert [i for i,p in got]==[3,7],got
 print('PASS true signed-line profiles for all 66 pairs; entire singleton+opposed-pair possibilities eliminated by literal submatrix rank and exact geometry, independent of exterior capacity.',flush=True)
 run([sys.executable,'verify_polar_shared_tree_pairs.py',2,4]);k=6;f=h/'polar_ranktwo2_numeric_0_6.json';before=f.read_bytes();run([sys.executable,'polar_ranktwo_two_numerical.py',k]);assert f.read_bytes()==before;x=json.loads(before);p=next(t for t in x['profiles']if t['ip']==7);E=list(map(tuple,x['E']));assert len(p['old'])==len(p['new'])==21 and all(len(l)==1 for l in p['for_old'])
 def ant(i):
  with tempfile.TemporaryDirectory(prefix='ico_lastpair')as td:
   t=Path(td);cn=t/'c';pf=t/'p';gen(E,[[int(p['for_old'][i][0])]],8,cn);pf.write_bytes(gzip.decompress((h/f'polar_ranktwo2_numeric_drat/0_6_7_{i}_0.gz').read_bytes()));v=run(['/tmp/ico_drattrim',cn,pf],text=True,capture_output=True).stdout;assert 's VERIFIED'in v;return 1
 with ThreadPoolExecutor(max_workers=4)as pp:assert sum(pp.map(ant,range(1,21)))==20
 print('PASS all twenty ordinary joint-atom DRATs on the antipodal pair. Last one needs weighted private-cell pair inequalities.',flush=True);os.environ['ICO_QCHECK']='1';run([sys.executable,'polar_ranktwo_residual_values.py',6,7,0]);print('PASS six-dimensional polar total residual rank TWO: at most ONE pentavalent target can have a full rank-two local block (indeed at most one is generable solely on the common L). At least FOUR local blocks fail overall, hence at least THREE rank-one blocks. Not an unconditional xc>=12.',flush=True)
if __name__=='__main__':main()
