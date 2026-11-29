"""Resume only the marked alternatives that are still genuinely pending in each original nine-direction seven-incidence source. Uses rebuilt full native backend with ALL-facet strong Hall; each true mark is a true nonzero, not an optional allowed support. NONEs append to the established same-tag proof streams (the newer necessary Hall constraint has a separately certified mathematical justification). Confirm whole-source progress by original dedup counter."""
from pathlib import Path
import sys,json,gzip,os,subprocess
from collections import Counter
h=Path(__file__).resolve().parent;L=h/'nine_seven';D=Path('/tmp/ico9sixpure')
def run(t,j,n,cap):
 hd=Path('/tmp/ico_gall30.dat').read_text().splitlines();hd=hd[:3+int(hd[2])];R={int(a):set(b)for a,b in json.loads((L/f'resume_{t}_required.json').read_text()).items()};H={int(i):row for i,row in json.load(gzip.open(L/f'hardtrue{t}.json.gz','rt')).items()if int(i)in R};old=set()
 for f in L.glob(f'hardtrue{t}_*.log'):
  for l in f.open():
   a=l.split()
   if a and a[-1]=='NONE':old.add(a[0])
 Q=[]
 for i,r in R.items():
  for m,*v in H[i]:
   tag=v[0].split()[0]
   if m in r and tag not in old:Q.append((len(r),-m.bit_count(),i,m,tag,v))
 Q.sort()
 with (L/f'hardtrue{t}_r{j}.log').open('a')as f:
  for a in range(j,len(Q),n):
   v=Q[a][-1];subprocess.run([D/'robustNative',str(cap),'8'],env=dict(os.environ,ICO_MINFAILED='11'),text=True,stdout=f,stderr=subprocess.DEVNULL,input='\n'.join(hd+['1',*v])+'\n',check=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
