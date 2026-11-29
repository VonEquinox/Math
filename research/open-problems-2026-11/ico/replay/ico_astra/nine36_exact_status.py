"""Enumerate true status EXACTLY, unlike the down-monotone weak-block solver. Permute only the two actually identical quotient slots; independent lifts of equal rays are still exchangeable by renaming. First mask of a source never taken as an exhaustive status unless rebuilt here. Logs certify a source only if every orbit is NONE."""
from pathlib import Path
import json,gzip,sys,os,subprocess
from itertools import combinations
from collections import Counter
T=Path(__file__).resolve().parent/'nine_true_top';H0=Path('/tmp/ico_gall30.dat')
def init():
 U=set(json.load((T/'pending36_final.json').open())); X=json.load((T/'run36.json').open());ret={}
 for i,m,n,ng,*v in X:
  if i not in U or i in ret:continue
  q=v[0].split();C=list(map(int,q[2:2+n]));hh=sum(t.bit_count()==3 for t in C);assert hh in (11,12,13,14,15) and all(t.bit_count()==3 for t in C[:hh]);F=(1<<hh)-1;g=[list(map(int,s.split()))for s in v[1:1+ng]];assert all(len(l)==n and set(l)==set(range(n))for l in g)
  options=[F^sum(1<<t for t in t0)for k in range(hh-10)for t0 in combinations(range(hh),k)];seen=set();can=[]
  for f in sorted(options):
   if f in seen:continue
   can.append(f);Q={f}
   while Q-seen:
    for w in Q-seen:
     seen.add(w)
     for p in g:Q.add(sum(1<<p[j]for j in range(hh)if w>>j&1))
   assert Q<=set(options)
  assert seen==set(options)
  ret[i]=can
 print('PASS exact all true states incl maximal',len(ret),sum(map(len,ret.values())),dict(Counter(map(len,ret.values()))),flush=True);(T/'exactstatus36.json').write_text(json.dumps(ret,separators=(',',':')))
def summary():
 f=T/'exactstatus36.json'
 if not f.exists():return set()
 src=json.load(f.open());s=T/'exactstatus36_static.json';src.update(json.load(s.open())if s.exists()else{});need={int(i):set(t)for i,t in src.items()};U=set(need);tested=0
 for q in T.glob('exactstatus36_*.log'):
  for l in q.open():
   t=l.split()
   if t and t[-1]=='NONE':
    s,i,m=t[0].split('_');assert s=='xs36';need[int(i)].discard(int(m));tested+=1
 return {i for i in U if not need[i]}
def run(j,n,lim):
 X=json.load((T/'run36.json').open());ret={int(i):a for i,a in json.load((T/'exactstatus36.json').open()).items()};s=T/'exactstatus36_static.json';ret.update({int(i):v for i,v in json.load(s.open()).items()}if s.exists()else{});U=set(json.load((T/'pending36_final.json').open()));used=set();jobs=[];virt=os.environ.get('NATIVE_VIRTUAL');D=T/f'exactstatus36_{j}{"v"if virt else""}.log';out={p.split()[0]for p in D.read_text().splitlines()if p.split()and p.split()[-1]=='NONE'}if D.exists()else set()
 for i,m,N,ng,*v in X:
  if i not in U or i%n!=j or i in used or i not in ret:continue
  used.add(i);s0=v[0][v[0].index(' '):]
  for b in ret[i]:
   tag=f'xs36_{i}_{b}'
   if tag not in out:jobs.append((len(ret[i]),i,b,[tag+s0]+v[1:]))
 jobs.sort();H=H0.read_text().splitlines();H=H[:3+int(H[2])]
 with D.open('a')as f:
  for o in range(0,len(jobs),7):
   V=[t[3]for t in jobs[o:o+7]];subprocess.run(['/tmp/ico9sixpure/'+('signVirtualNative9'if virt else'fixedStatusNative9'),str(lim),'8'],input='\n'.join(H+[str(len(V))]+[v for vs in V for v in vs])+'\n',text=True,stdout=f,stderr=subprocess.DEVNULL,env=dict(os.environ,ICO_MINFAILED='11'),check=True)
if __name__=='__main__':
 if len(sys.argv)==1:init()
 elif sys.argv[1]=='count':print('sources fully certified',len(summary()))
 else:run(*map(int,sys.argv[1:]))
