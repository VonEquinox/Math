"""Explore only verified real N=37 chart equivalence classes not yet physically excluded under any already-certified representative. A run completing NONE transfers only through the verified actual native isomorphism."""
from pathlib import Path
import subprocess,os,json,sys,gzip
T=Path(__file__).resolve().parent/'ten_rich10';sh,mo,lim=map(int,sys.argv[1:]);L=37;G={int(k):v[0]for k,v in json.load((T/'verifiedNative37.json').open()).items()};done=set();work={}
for f in T.glob('native_ph_*.log'):
 for ln in f.open():
  q=ln.split()
  if len(q)<4 or q[-1]not in('NONE','OPEN')or int(q[3])!=L:continue
  i=int(q[0].split('_')[-2])
  if i not in G:continue
  if q[-1]=='NONE':done.add(G[i])
  elif 'branches'in q:work[i]=max(work.get(i,0),int(q[q.index('branches')+1]))
if not done:raise ValueError('missing historical coverage')
X=json.load(gzip.open(T/'native.gz','rt'));V={i:(h,n,v,w,ms)for i,h,n,v,w,ms in X if n==L};todo=[]
for c in sorted(set(G.values())-done):
 if c%mo!=sh:continue
 cand=[i for i,v in G.items()if v==c];i=min(cand,key=lambda j:(work.get(j,0)>100000,work.get(j,0),j));h,n,v,w,ms=V[i];assert ms==[2047];todo.append([f'r0p1_{i}_2047'+v[0],*v[1:]])
head=Path('/tmp/ico_gall30.dat').read_text().splitlines();head=head[:3+int(head[2])];print('actual unresolved mapped native representative cases',len(todo),flush=True)
with(T/f'native_ph_1_actualRich37G_{sh}_{mo}_{lim}.log').open('a')as f:
 for j in range(0,len(todo),2):
  g=todo[j:j+2];subprocess.run(['/tmp/ico9sixpure/k6GraphNative10',str(lim),'8'],input='\n'.join(head+[str(len(g))]+[x for u in g for x in u])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
