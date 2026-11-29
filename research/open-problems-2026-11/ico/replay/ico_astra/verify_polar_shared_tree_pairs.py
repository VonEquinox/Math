"""Recheck every new joint-capacity eight-label DRAT for the common-endpoint three-slot case at selected physical pentavalent pair orbits. Rebuild all marked capacity tables; --basis also recomputes the independent atom census and numerical-vs-binary witness. This is not the separate singleton plus independent opposite pair marking."""
from verify_polar_rankone_six import run,h
from polar_ranktwo_two_choices import gen
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,gzip,tempfile,sys,os

def main():
 ks=list(map(int,[a for a in sys.argv[1:]if a.isdigit()]));ks=ks or [2,4]
 if '--basis'in sys.argv:run([sys.executable,'verify_polar_joint_capacity_witness.py'])
 for k in ks:
  f=h/f'polar_ranktwo2_numeric_0_{k}.json';before=f.read_bytes();env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',ICO_JOINT_DD='/tmp/ico_balatom_altrank');import subprocess;cmd=[sys.executable,'polar_ranktwo_two_numerical.py',str(k)];subprocess.run(cmd,cwd=h,env=env,check=True);assert f.read_bytes()==before;z=json.loads(before);P=next(t for t in z['profiles']if t['ip']==7);e=list(map(tuple,z['E']));assert len(P['new'])==({2:83,4:5,6:21}[k]);
  def chk(it):
   b,ii,a=it;f=h/f'polar_ranktwo2_numeric_drat/0_{k}_7_{b}_{ii}.gz';assert f.is_file(),f
   with tempfile.TemporaryDirectory(prefix='ico_joint8sat')as t:
    t=Path(t);cn=t/'c';p=t/'p';gen(e,[[int(a)]],8,cn);p.write_bytes(gzip.decompress(f.read_bytes()));txt=run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True).stdout;assert 's VERIFIED'in txt;return 1
  cases=[(b,i,z)for b,group in enumerate(P['for_old'])for i,z in enumerate(group)];assert len(cases)==len(P['new'])
  with ThreadPoolExecutor(max_workers=4)as pool:n=sum(pool.map(chk,cases))
  print('PASS every reconstructed joint multi-marked capacity eight-slot DRAT for the full common-endpoint tree on physical pair orbit (0,%d), all %d maximal envelopes; singleton+independent pair and original unrestricted problem are separate.'%(k,n),flush=True)
if __name__=='__main__':main()
