"""Regenerate the full intrinsic-rank-one six-dimensional polar local plane menu, unique boundary shapes, and replay the final exterior branch in two arithmetically different ways."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import sys,subprocess,os,tempfile
h=Path(__file__).resolve().parent
def run(a,**kw):return subprocess.run(list(map(str,a)),cwd=h,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True,**kw)
def independent(src):
 L=Path(src).read_text().splitlines();ne,nr,M=map(int,L[0].split());w=[];B=[]
 for l in L[1:ne+1]:
  v,k,*b=map(int,l.split());assert k==len(b);w.append(v);B.append(b)
 D=sum(w);assert(ne,nr,D,M)==(480,18669,49999992,10000002) and min(a for a in w if a)>5*M-D
 R=[];X=[];by={i:[]for i,t in enumerate(w)if t};full=sum(1<<i for i in by)
 for l in L[ne+1:]:
  k,*a=map(int,l.split());assert len(a)==k;cost=sum(w[i]for i in a);assert cost<=M
  if cost<D-4*M:continue
  r=sum(1<<i for i in a);x=r&full;j=len(R);R.append(r);X.append(x)
  for i in a:
   if w[i]:by[i].append(j)
 assert len(R)==173;stats=Counter()
 def search(rem,sel):
  stats['nodes']+=1
  if not rem:
   if len(sel)!=5:return
   stats['weighted_partitions']+=1;coverage=0;duplicate=0
   for t in sel:duplicate|=coverage&R[t];coverage|=R[t]
   if coverage!=(1<<ne)-1:return
   stats['full_covers']+=1;private=coverage^duplicate
   for t in sel:
    x=R[t]&private
    if any((x>>a)&1 and any((x>>b)&1 for b in B[a])for a in range(ne)):return
   raise AssertionError('would survive exterior private test')
  if len(sel)==5:return
  candidates=min(([t for t in by[i]if not(X[t]&~rem)]for i in by if rem>>i&1),key=len)
  for t in candidates:search(rem^X[t],sel+(t,))
 search(full,());assert stats['full_covers']==1;print('PASS independent exact *weighted set partition* traversal: 173/18669 eligible, 5M−D=18 below smallest charge 55556, requires no duplicated weighted cell;',dict(stats),'single full cover violates rigorous exterior-only private determinant.',flush=True)
def main():
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd'])
 with tempfile.TemporaryDirectory(prefix='ico_rank1six_')as t:
  exe=Path(t)/'p';run(['g++','-O3','-std=c++17','polar_rankone_plane.cpp','-o',exe])
  for k,end in [(6,'passed also private 12 raw target sets remaining 10'),(7,'passed also private 0 raw target sets remaining 0')]:
   run([sys.executable,'polar_rankone_plane.py',k]);inp=(h/f'polar_rankone_{k}.dat').read_text();o=run([exe],input=inp,text=True,capture_output=True).stdout;assert o==(h/f'polar_rankone_{k}.log').read_text()and end in o.splitlines()[-1];print(o.splitlines()[-1],flush=True)
  run([sys.executable,'polar_rankone_six_fixed.py']);a='/tmp/ico_rankone6_fixed_5.dat';independent(a)
  ex=Path(t)/'q';run(['g++','-std=c++17','-O3','polar_fixed_five.cpp','-o',ex]);o=run([ex,0],input=Path(a).read_text(),text=True,capture_output=True).stdout;assert o.strip()=='NONE nodes 23 full covers tested 1 refined 1';print(o.strip())
 print('PASS in any 6D eleven-vertex outer for Z whose intrinsic local polar residual rank is one, its number of genuinely failed pentavalent vertices is FOUR OR FIVE. No impossibility for all rank-one lifts or unrestricted width eleven is implied.',flush=True)
if __name__=='__main__':main()
