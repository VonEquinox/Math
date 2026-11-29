"""Optimize actual surviving source-state alternatives using monotonic private marks: test a large common subset M of several exact statuses. A zero full search for M can remove every such status; one need not treat labels outside M as nonzero. No positive solver results or timing limits are certificates. Relabel only literally interchangeable source slots."""
from pathlib import Path
from functools import reduce
from itertools import combinations
import json,sys,subprocess,os
from collections import Counter
P=Path(__file__).resolve().parent;T=P/'nine_true_top'
def prep():
 U={int(i):v for i,v in json.load((T/'fused_status37.json').open()).items()};res={};hist=Counter()
 for i,F in U.items():
  if not F:continue
  ff=set(F);gr=set();L=[]
  while len(ff)>1:
   a=reduce(int.__and__,ff)
   if a.bit_count()>=8:gr.add(a);break
   opts={}
   for f in ff:
    s=[j for j in range(14)if f>>j&1];m=min(10,len(s));
    for k in (m,m-1):
     for z in combinations(s,k):
      b=sum(1<<j for j in z);opts[b]=opts.get(b,0)+1
   t=max(opts,key=lambda z:(opts[z],z.bit_count(),-z));assert opts[t]>=2;gr.add(t);ff.difference_update({v for v in ff if v&t==t})
  else:gr.update(ff)
  res[i]=sorted(gr);hist[len(F),len(gr)]+=1
 (T/'adaptive37.json').write_text(json.dumps(res,separators=(',',':')));print('PASS adaptive real positive mark groups over exact-status remainder',len(res),'true masks',sum(map(len,U.values())),'weak tests',sum(map(len,res.values())),'hist',dict(hist),flush=True)
def run(sh,nd,lim):
 Q={int(i):v for i,v in json.load((T/'adaptive37.json').open()).items()};X=json.load((T/'run37.json').open());H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];seen=set();q=[];f=T/f'adaptive37_{sh}.log';skip={z[0]for l in f.open()if(z:=l.split())and z[-1]=='NONE'}if f.exists()else set()
 for i,_,n,g,*v in X:
  if i not in Q or i in seen or i%nd!=sh:continue
  seen.add(i)
  for m in Q[i]:
   tag=f'aw37_{i}_{m}';
   if tag not in skip:q.append((len(Q[i]),-m.bit_count(),i,m,[tag+' '+v[0].split(' ',1)[1],*v[1:]]))
 q.sort();
 with f.open('a')as dst:
  for j in range(0,len(q),5):
   z=q[j:j+5];subprocess.run(['/tmp/ico9sixpure/robustNative',str(lim),'8'],input='\n'.join(H+[str(len(z))]+[x for *_,v in z for x in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=dst,stderr=subprocess.DEVNULL,check=True)
if __name__=='__main__':prep()if len(sys.argv)==1 else run(*map(int,sys.argv[1:]))
