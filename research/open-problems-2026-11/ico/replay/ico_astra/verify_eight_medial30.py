"""Exact 30-circuit closure for the original six-dimensional P-shore with 8 projective quotient directions and eleven outer vertices. Independently rebuild the actual physical triangular/pentagonal intersection table, check two separate tetra-link/facet algorithms on every source dictionary, and optionally (default) rebuild an independent SAT problem on the 73 arc-consistent final files. No UNKNOWN counted. Every actual face of a simplex section is induced by vanishing of a set of simplex coordinates."""
from pathlib import Path
from itertools import combinations
from hashlib import sha256
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json,subprocess,tempfile,gzip,os,sys
from refined_cnf import load,O
h=Path(__file__).resolve().parent;ca=h.parent/'ico_mining/external/Cadical/build/cadical'
def run(*a,**kw):return subprocess.run(list(map(str,a)),check=True,**kw)
def actual():
 S=load(False);T=[sum(1<<j for j,x in enumerate(row)if x==O)for row in S];assert Counter(t.bit_count()for t in T)=={3:20,5:12}
 for f,g in combinations(T,2):
  q=(f&g).bit_count();assert q in ((0,1)if f.bit_count()==g.bit_count()else(0,2))
 for j in range(30):assert Counter(f.bit_count()for f in T if f>>j&1)=={3:2,5:2}
 print('PASS actual golden matrix has at each vertex two triangular and two pentagonal facets with true same-type and opposite-type intersections',flush=True)
def cnf(C):
 N=len(C);assert N==30;v={(1<<N)-1}
 for j in range(11):
  zero=sum(1<<i for i,s in enumerate(C)if not(s>>j&1));v|={f&zero for f in v}
 F=sorted(f for f in v if f.bit_count()in(3,5));cl=[]
 for j in range(30):
  for b in(3,5):
   ids=[i+1 for i,f in enumerate(F)if f.bit_count()==b and f>>j&1];
   if len(ids)<2:cl.append([]);continue
   for i in range(len(ids)):cl.append(ids[:i]+ids[i+1:]);
   cl.extend([[-x,-y,-z]for x,y,z in combinations(ids,3)])
 for j,f in enumerate(F):
  for i,g in enumerate(F[:j]):
   q=(f&g).bit_count();
   if q not in((0,1)if f.bit_count()==g.bit_count()else(0,2)):cl.append([-i-1,-j-1])
 return (f'p cnf {len(F)} {len(cl)}\n'+''.join(' '.join(map(str,u))+' 0\n'for u in cl)).encode()
def check(z):
 i,c=z;w=cnf(c);folder=h/'eight_medial30_drats';folder.mkdir(exist_ok=True);pf=folder/f'{i}.gz';mf=folder/f'{i}.json';digest=sha256(w).hexdigest()
 with tempfile.TemporaryDirectory(prefix='icoE30')as t:
  f=Path(t)/'c';p=Path(t)/'p';f.write_bytes(w)
  if pf.exists():assert json.loads(mf.read_text())['sha']==digest;p.write_bytes(gzip.decompress(pf.read_bytes()))
  else:
   r=subprocess.run([ca,'-q','-t','180',f,p],capture_output=True);assert r.returncode==20,(i,r.returncode)
  out=run('/tmp/ico_drattrim',f,p,capture_output=True,text=True).stdout;assert 's VERIFIED'in out
  if not pf.exists():pf.write_bytes(gzip.compress(p.read_bytes(),2));mf.write_text(json.dumps({'sha':digest,'bytes':pf.stat().st_size})+'\n')
 print('physical-link exact 30-circuit dictionary DRAT',i,'PASS',flush=True)
def go():
 actual();interval={};
 with (h/'eight_reduced_30.dat').open()as src:
  for l in src:
   v=l.split();i,ci,z=map(int,v[:3]);N=int(v[4]);
   if N==30:interval[i]=tuple(map(int,v[6:]));assert len(interval[i])==30
 with tempfile.TemporaryDirectory(prefix='ico_elink30')as tmp:
  t=Path(tmp);b=t/'link';run('g++','-O3','-std=c++17',h/'eight_medial30.cpp','-o',b);out=t/'out';run(b,h/'eight_reduced_30.dat',out);assert out.read_bytes()==(h/'eight_medial30_status.dat').read_bytes();st={int(w[0]):int(w[1])for l in out.read_text().splitlines()if(w:=l.split())};assert set(st)==set(interval);T=[(i,interval[i])for i in st if st[i]>0];assert len(st)==32711 and len(T)==73
  b=t/'match';run('g++','-O3','-std=c++17',h/'eight_medial_surplus.cpp','-o',b)
  for j in(0,1):
   fo=t/f'full{j}';run(b,h/'eight_reduced_30.dat',fo,30,j,2,500);assert fo.read_bytes()==(h/f'eight_medial_final30_{j}.dat').read_bytes();assert all(l.split()[1]=='0'for l in fo.read_text().splitlines())
 print('PASS independently reconstructed full distinct-30-circuit dictionary population, basic local 32638 + 73, stronger matching 32711/32711 already separately completed.',flush=True)
 if '--no-drat'in sys.argv:return
 with ThreadPoolExecutor(max_workers=3)as pool:list(pool.map(check,T))
 print('PASS 32638 basic local exclusions + all 73 residual independent actual-face SAT DRATs. Thus original six-dimensional P-shore with eight quotient directions and exactly thirty positive circuits cannot be an eleven-vertex outer. Does not close the remaining eight-direction dictionaries, other shore or unrestricted xc.',flush=True)
if __name__=='__main__':go()
