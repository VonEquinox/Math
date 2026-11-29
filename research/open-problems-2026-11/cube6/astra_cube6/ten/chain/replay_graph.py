"""Standalone geometry + integer Young-chain native-target exclusion for one seven-label graph.
No old enumeration logs or numerical optimizer. Requires Python, NumPy 2, C++17.
Optional files are fresh mirror data, not inputs. Supports the 914 and 920 cases by name,
or caller-provided canonical 21-bit edge mask with --mask. The only external mathematical
input is the independently proved possible anomaly type classification of the global 25 case."""
from pathlib import Path
import sys,os,itertools,tempfile,subprocess,argparse,shutil
from collections import Counter
def run(args):
 root=Path(__file__).resolve().parent;E=list(itertools.combinations(range(7),2));V=[v for v in range(1,128)if v.bit_count()<=3];miss={914:[(0,1),(2,3),(3,6),(4,5),(4,6),(5,6)],920:[(1,2),(1,3),(2,3),(4,5),(4,6),(5,6)],808:[(2,3),(2,6),(3,6),(4,5),(4,6),(5,6)]};mask=args.mask if args.mask is not None else sum(1<<i for i,e in enumerate(E)if e not in miss[args.graph]);p=mask.bit_count();D=[max(0,10-sum((v>>u^v>>w)&1 for i,(u,w)in enumerate(E)if mask>>i&1))for v in V];N=[(60,(-4,1,1,1,1,1,1)),(60,(-3,0,1,1,1,1,1)),(60,(-2,-1,1,1,1,1,1)),(60,(-2,0,0,1,1,1,1)),(60,(-1,-1,0,1,1,1,1)),(60,(-1,0,0,0,1,1,1)),(48,(-3,-1,1,1,1,1,2)),(48,(-2,-2,1,1,1,1,2)),(46,(-3,-2,1,1,1,1,3)),(45,(-2,-1,0,1,1,1,2)),(45,(-1,-1,-1,1,1,1,2))]
 atoms=[]
 for wt,c in N:
  for a in sorted(set(itertools.permutations(c))):
   h=sum(1<<k for k,v in enumerate(V)if sum(a[i]for i in range(7)if v>>i&1)==1);assert sum((10,2,1)[v.bit_count()-1]for k,v in enumerate(V)if h>>k&1)==wt;atoms.append((len(atoms),wt,a,h))
 assert len(atoms)==len({h for _,_,_,h in atoms})==1946
 # Label order only affects timing: maximize original-demand variance captured by each successive mark.
 from fractions import Fraction
 def val(s):
  b={}
  for i,v in enumerate(V):z=b.setdefault((v.bit_count(),s&v),[0,0]);z[0]+=D[i];z[1]+=1
  return sum(Fraction(x*x,n)for x,n in b.values())
 vs=[val(s)for s in range(128)];order=max(itertools.permutations(range(7)),key=lambda v:tuple(vs[sum(1<<j for j in v[:i])]for i in range(1,7)))
 if args.order is not None:order=tuple(map(int,args.order));assert sorted(order)==list(range(7))
 def work(w):
  w.mkdir(exist_ok=True);assert not list(w.iterdir());f=w/'native.dat';o=f.open('w');print(args.graph,p,25-p,1946,*order,file=o);print(*D,file=o)
  for i,wgt,a,h in atoms:print(i,wgt,*a,h,file=o)
  o.close();subprocess.run(['c++','-O3','-std=c++17',root/'chain.cpp','-o',w/'solve'],check=True)
  z=subprocess.run([w/'solve',f,'6',str(args.cap),'-'],capture_output=True,text=True,check=True);(w/'native.log').write_text(z.stdout);print(z.stdout.strip())
  if 'WITNESS' in z.stdout:
   ids=list(map(int,z.stdout.split('WITNESS')[-1].split()));assert len(ids)==25-p and all(sum(atoms[j][3]>>i&1 for j in ids)>=D[i]for i in range(63));print('PASS: genuine positive')
  elif 'cap-open 0 buckets 0' in z.stdout:print('PASS: no system with this exact cut graph. No conclusion about all graphs.')
  else:print('INCOMPLETE: limit reached, no exclusion.');sys.exit(2)
 if args.work:work(args.work.resolve())
 else:
  with tempfile.TemporaryDirectory()as t:work(Path(t))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--graph',type=int,default=914);a.add_argument('--mask',type=int);a.add_argument('--order');a.add_argument('--cap',type=int,default=50000000);a.add_argument('--work',type=Path);run(a.parse_args())
