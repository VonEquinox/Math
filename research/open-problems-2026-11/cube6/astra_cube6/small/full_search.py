from pathlib import Path
import sys,json,time,argparse,os
from collections import Counter
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csc_matrix
p=Path(__file__).parent
meta=json.loads((p/'group-meta.json').read_text())
def change(t,g):return sum(1<<g[j] for j in range(7) if t>>j&1)
def orb(t,gg,f):
 o={t};q=[t]
 for a in q:
  for g in gg:
   b=f(a,g)
   if b not in o:o.add(b);q.append(b)
 return o
def sub(id,k,m,lim,random,axis,ynon):
 fn=p/f'g{id}.txt';f=fn.open();h=list(map(int,next(f).split()))[1:];ar=np.loadtxt(f,dtype=int,ndmin=2)
 gg=meta[str(id)]['gens'];pr=np.array([(10,2,1)[s.bit_count()-1]*len(orb(s,gg,change)) for s in h]);budget=60*m-147*k
 wt=ar[:,0];size=ar[:,9];cost=(60-wt)*size;keep=np.where((cost<=budget)&(size<=m))[0];a=ar[keep];s=size[keep];c=cost[keep];M=a[:,10:].T;r=len(keep)
 matrix=[*M,s,c];ll=[k]*len(pr)+[m,0];uu=list(k+budget//pr)+[m,budget]
 # count true edge cut columns: when normal is 1 on two labels, else 0
 if axis is not None:
  cc=s*np.array([(int((v[2:9]==v[1]).sum())==2 and int((v[2:9]==0).sum())==5) for v in a]);matrix.append(cc);ll.append(axis[0]);uu.append(axis[1])
 if ynon:matrix.append(s*(c>0));ll.append(1);uu.append(m)
 C=csc_matrix(np.array(matrix));ub=np.minimum(m//s,np.where(c>0,budget//np.maximum(c,1),m))
 if random is None: obj=np.zeros(r)
 else: obj=np.random.default_rng(random).random(r)
 t0=time.monotonic()
 res=milp(obj,integrality=np.ones(r),bounds=Bounds(0,ub),constraints=LinearConstraint(C,ll,uu),options={'time_limit':lim,'mip_rel_gap':0. if random is None else 2.})
 dt=time.monotonic()-t0
 if res.x is None:return res.status,dt,r,None
 x=np.rint(res.x).astype(int);cover=Counter()
 for z,row in zip(x,a):
  if not z:continue
  d=int(row[1]);norm=tuple(map(int,row[2:9]));gset=orb(norm,gg,lambda t,g:tuple(t[i] for i in g));assert len(gset)==row[9]
  for v in gset:cover[(d,v[:6])]+=int(z)
 vals=[sum(z for (d,v),z in cover.items() if sum(v[j] for j in range(6) if mask>>j&1)==d) for mask in range(64)]
 assert sum(cover.values())==m and vals[0]==0 and min(vals[1:])>=k
 cert={'n':6,'k':k,'planes':[[d,list(v),z] for (d,v),z in sorted(cover.items())],'hist':dict(Counter(vals[1:]))}
 path=p/f'full-{k}-{m}-{id}.json';path.write_text(json.dumps(cert));return res.status,dt,r,cert
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--ks',type=int,nargs='+',default=[4,5,6,7,8,10,13,15]);ap.add_argument('--ids',type=int,nargs='*',default=range(53));ap.add_argument('--lim',type=float,default=1);ap.add_argument('--random',type=int,default=None);ap.add_argument('--axis',type=int,nargs=2);ap.add_argument('--ynon',action='store_true')
 a=ap.parse_args()
 for id in a.ids:
  for k in a.ks:
   m=11 if k==4 else (49*k+19)//20
   if any(p.glob(f'full-{k}-{m}-*.json')):continue
   st,dt,nc,cert=sub(id,k,m,a.lim,a.random,a.axis,a.ynon);print(id,k,m,nc,st,round(dt,3),bool(cert),flush=True)
