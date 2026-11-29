"""Independent GP coverage + published membership/geometry counts. --full rebuilds all 126 necessary-condition search inputs and reruns every multivariate CSP."""
import os,subprocess,sys,tempfile,shutil
from pathlib import Path
from collections import Counter
h=Path(__file__).resolve().parent
def run(a,**kw):return subprocess.run(list(map(str,a)),cwd=h,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True,**kw)
def readlog(s):
 out={}
 for l in s.splitlines():
  t=l.split()
  if not t:continue
  assert t[0].startswith('sixr_') and t[1:3]==['n,circuits','30'] and t[-1]=='NONE';j=int(t[0][5:]);assert j not in out;out[j]=(int(t[3]),int(t[t.index('branches')+1]))
 return out
def main():
 R=[l.split()for l in (h/'six_direction_slice_30.dat').read_text().splitlines()];ids={int(r[0]):int(r[1])for r in R};assert len(R)==len(ids)==126
 assert sum(int(r[7])for r in R)==192 and min(int(r[2])for r in R)>=12 and Counter(int(r[3])for r in R)=={9:50,10:53,11:8,12:13,14:1,16:1}
 V=readlog((h/'six_P_geometry.log').read_text());assert ids=={i:k for i,(k,n)in V.items()}and sum(n for k,n in V.values())==688535
 assert 'not yet ruled out by these specific files []'in(h/'gale_verify_five6_30.log').read_text()
 with tempfile.TemporaryDirectory(prefix='ico_sixp_gp_')as t:
  def exe(f):
   q=Path(t)/f;run(['g++','-std=c++17','-O3',f+'.cpp','-o',q]);return q
  run([exe('audit_six_chirotopes'),'six_projective_representatives.dat'])
  if '--full'in sys.argv:
   shutil.copy(h/'six_projective_representatives.dat','/tmp/ico_sixclasses.dat');run([sys.executable,'gale_sixline_tables.py'])
   with open('/tmp/ico_sixline_table.dat')as a:run([exe('gale_sixline_census'),30,'/tmp/ico_6raw30.list'],stdin=a)
   run([exe('gale_sixline_reduce'),'/tmp/ico_6raw30.list','/tmp/ico_6red30.list','/tmp/ico_6prov30.list'])
   run([sys.executable,'six_direction_slicebudget.py']);assert R==[l.split()for l in (h/'six_direction_slice_30.dat').read_text().splitlines()]
   run([sys.executable,'section_grid_data.py']);run([sys.executable,'six_P_seed_data.py']);run([sys.executable,'gale_chords.py',30]);run([sys.executable,'-c','from gale_sign_planes import put,vs;put(vs)']);run([sys.executable,'-c','from gale_quota_data import put;from refined_cnf import load;put(load(False))'])
   with open('/tmp/ico_6kept30.dat')as a:
    s=run([exe('gale_sixP_deform'),100000000,8],stdin=a,text=True,stdout=subprocess.PIPE).stdout
   assert readlog(s)==V
 print('PASS all six-projective-direction 6D outer cases for the ORIGINAL P, 126/126 NONE, total 688535 nodes. Including previous lower-direction exclusions, at least seven distinct nonzero quotient lines and at least three actual three-slot failed circuits are required; no symmetry or projective-metric assumption. Not an unrestricted xc lower bound.',flush=True)
if __name__=='__main__':main()
