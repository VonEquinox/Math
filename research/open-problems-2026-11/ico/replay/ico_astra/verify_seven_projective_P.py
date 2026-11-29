"""Audit every actual seven-direction case; --full reproduces sign catalogue, signed multiplicities, isomorphism classes and every geometrical exclusion. Selects the terminating implementation with fewest recorded nodes, never a timeout."""
from pathlib import Path
from collections import Counter,defaultdict
import subprocess,sys,os,tempfile
h=Path(__file__).resolve().parent;env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,**k):return subprocess.run(list(map(str,a)),cwd=h,env=k.pop('env',env),check=True,**k)
modes=[('seven_geometry_*', 'gale_sevenP_deform',9),('seven_joint_geo_*','gale_sevenP_joint',9),('seven_ten_geo_*','gale_sevenP_ten',10)]
def reconcile():
 D={int(r[0]):(int(r[4]),int(r[5]))for l in(h/'seven_reduced_30.dat').read_text().splitlines()if(r:=l.split())};assert len(D)==9717
 good={}
 for t,(f,s,n)in enumerate(modes):
  for a in h.glob(f+'.log'):
   for l in a.read_text().splitlines():
    v=l.split()
    if not v or v[-1]!='NONE':continue
    i=int(v[0].split('_')[1]);assert v[1:3]==['n,circuits','30']and int(v[3])==D[i][0];nodes=int(v[v.index('branches')+1]);val=(nodes,t)
    if i not in good or val<good[i]:good[i]=val
 low={i for i,(n,q)in D.items()if q<10};assert len(low)==4303
 miss=set(D)-low-set(good);assert not miss,(len(miss),sorted(miss)[:50]);need={i:good[i]for i in set(D)-low};assert len(need)==5414
 print('PASS seven-direction dictionary IDs 0..9716, short-circuit<10:',len(low),'geometric complete NONE still required:',len(need),'minimum checked terminating node counts total',sum(x for x,t in need.values()),'worst',max(need.values())[0],'selected exact modes',Counter(t for n,t in need.values()),flush=True);return D,need
def main():
 D,need=reconcile()
 assert (h/'seven_direction_chirotopes.log').read_text().splitlines()[-1].startswith('PASS all real seven-projective-direction types covered by superset of 143 classes (5058 total signed / 789 fixed-base classes)')
 assert len((h/'seven_projective_sign_types.dat').read_text().splitlines())==143
 assert len((h/'seven_raw_30.dat').read_text().splitlines())==23475
 if '--full'in sys.argv:
  with tempfile.TemporaryDirectory(prefix='replay_ico7_')as tmp:
   t=Path(tmp)
   def ex(s):
    a=t/s;run(['g++','-std=c++17','-O3',s+'.cpp','-o',a]);return a
   a=t/'sign';b=t/'raw';c=t/'reduced';d=t/'prov';run([ex('seven_direction_extensions'),'six_projective_representatives.dat',a]);assert a.read_bytes()==(h/'seven_projective_sign_types.dat').read_bytes()
   run([ex('seven_direction_multiplicity'),a,b,30,9]);assert b.read_bytes()==(h/'seven_raw_30.dat').read_bytes();run([ex('seven_direction_reduce'),a,b,c,d]);assert c.read_bytes()==(h/'seven_reduced_30.dat').read_bytes()
   run([sys.executable,'section_grid_data.py']);run([sys.executable,'source_target_only.py']);run([sys.executable,'gale_chords.py',30]);run([sys.executable,'-c','from gale_sign_planes import put,vs;put(vs)']);run([sys.executable,'-c','from gale_quota_data import put;from refined_cnf import load;put(load(False))']);run([sys.executable,'seven_joint_stress_data.py']);run([sys.executable,'seven_direction_seed.py']);part=defaultdict(list);seen=set()
   for f in Path('/tmp').glob('ico_7s_*_*.dat'):
    ls=f.read_text().splitlines();p=3+int(ls[2]);hdr=ls[:p];i=p+1
    for x in range(int(ls[p])):
     v=ls[i].split();id=int(v[0].split('_')[1]);n=int(v[1]);j=i+3+int(v[2+n])
     if id in need:
      assert id not in seen;seen.add(id);part[need[id][1]].append(ls[i:j])
     i=j
    assert i==len(ls)
   assert seen==set(need)
   for k,rs in sorted(part.items()):
    exe=ex(modes[k][1]);s='\n'.join(hdr+[str(len(rs))]+[l for r in rs for l in r])+'\n';out=run([exe,1000000000,8],env=dict(env,ICO_MINFAILED=str(modes[k][2])),input=s,text=True,stdout=subprocess.PIPE).stdout;ids=set()
    for l in out.splitlines():
     v=l.split();assert v[-1]=='NONE';i=int(v[0].split('_')[1]);assert (int(v[v.index('branches')+1]),k)==need[i];ids.add(i)
    assert ids=={i for i,(n,k1)in need.items()if k==k1}
 print('PASS all seven-projective-direction six-dimensional eleven-vertex original-P section outers excluded, no invariance/metric assumption; earlier ≤6 exclusions give m≥8. A separate full proof then forces ≥3 collinear triples. Unrestricted xc 11 versus 12 remains open.',flush=True)
if __name__=='__main__':main()
