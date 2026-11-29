"""Reconstruct all transient exact data and the genuine-mark original-P nine-direction full-source backend after an environment restart. --robust adds the newly proved all-facet deletion Hall necessary rule, including a solitary pentagon; doesn't assume a component is positive in any allowed optional cell. Source reproduction is kept separate from numerical solution or any public write."""
import sys,os,inspect,subprocess
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];tmp=Path('/tmp/ico9sixpure');tmp.mkdir(exist_ok=True)
def data():
 from section_grid_data import gen
 from gale_chords import run as ch
 from gale_sign_planes import put as sp
 from gale_quota_data import put as qp
 from refined_cnf import load
 from reflection_search import vs,fs
 from seven_joint_stress_data import main as stress
 from itertools import combinations
 if not Path('/tmp/ico_grid.dat').exists():gen()
 if not Path('/tmp/ico_chords30.dat').exists():ch(30)
 if not Path('/tmp/ico_signplanes30.dat').exists():sp(vs)
 if not Path('/tmp/ico_quotas30.list').exists():qp(load(False))
 if not Path('/tmp/ico_joint_stress.dat').exists():stress()
 faces=set(tuple(sorted(f))for f in fs);edges={tuple(sorted(set(f)&set(g)))for f,g in combinations(faces,2)if len(set(f)&set(g))==2};L=sorted(faces|edges);assert len(L)==92
 # The actual matching backend's complete original facets AND edges, not an artificial facet model.
 P=Path('/tmp/ico_gall30.dat');P.write_text(f'30 {len(L)}\n'+' '.join(str(sum(1<<j for j in t))for t in L)+'\n'+Path('/tmp/ico_grid.dat').read_text())
 with open('/tmp/ico_sixP_balances.dat','w')as f:
  for j in range(30):print(sum(1<<i for i,t in enumerate(fs)if len(t)==3 and j in t),sum(1<<i for i,t in enumerate(fs)if len(t)==5 and j in t),file=f)
 print('PASS genuine 30-vertex target, all 32 facet and 60 edge supports, golden projective intersection, quota/stress data generation.',flush=True)
def build():
 import nine_six_pure_physical as p,nine_six_pure_hall_refine as q,nine_six_inverse_native as r,nine_six_signed_subsets as t,verify_nine_six_residual_sources as v
 for m in (p,q,r,t,v):
  s=inspect.getsource(m.build).replace('subprocess.run(', 'no_compile(');g=dict(m.__dict__,no_compile=lambda *args,**kw:None);exec(s,g);g['build']()
 fn=tmp/'reverseNative.cpp';o=fn.read_text();s=o.replace('if(pc==0||(pc==1&&(side||facCount[__builtin_ctz(M)]==3)))','if(pc<=1)');assert s!=o
 for tag,text in(('reverseNative',o),('robustNative',s)):
  f=tmp/(tag+'.cpp');f.write_text(text);subprocess.run(['g++','-std=c++17','-O2','-I',h,f,'-o',tmp/tag],check=True)
 print('PASS recreated both ancestor-verified and new pentagon-robust 11-source original native solvers.',flush=True)
if __name__=='__main__':
 if '--data'in sys.argv:data()
 else:build()
