from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter,defaultdict
import random,sys,json,os,time,subprocess,select
p=Path(__file__).resolve().parent; rng=random.Random(451519);T=list(combinations(range(7),3));E=list(combinations(range(7),2));tc=lambda r:tuple(i for i,c in enumerate(r)if c<=0);sources=[]
for f in(p/'frame-from-5.res',p/'frame-from-3.res',p/'frame-from-16.res',p/'plant4.fullstate',p/'plant0.fullstate'):
 v=[0]*35
 for a in f.read_text().splitlines()[0].split()[5:]:
  s,k=map(int,a.split(':'));v[T.index((s//100,s//10%10,s%10))]=k
 sources.append(v)
jobs=[];seen=set();Q=json.loads((p/'surplus-h6-h7-ordered.json').read_text())
for score,name,pars,ids,P,tr in Q:
 _,k,h,a,b,c,d,e,y,z=pars
 if a+c+d+e>4 or (a+c==0 and b<=3) or y>15 or int(name.split('_')[-1]):continue
 if (a,b,c,e)==(3,0,1,0):continue
 W=tr+d+e
 if W>37:continue
 for s0,V in enumerate(sources):
  for o in [()]+[(i,)for i in range(42)]+[tuple(rng.sample(range(42),2))for v in range(24)]:
   r=[j%3 for j in V]
   # Correct Kr shift between input and output: k=20 or6 is different from k13; the ternary seed is W+k.
   old_k=[13,13,16,6,20][s0];r=[(j+old_k-k)%3 for j in r]
   for i in o:
    edge=E[i//2];a0=(i%2)*2-1
    for j,t in enumerate(T):
     if edge[0]in t and edge[1]in t:r[j]=(r[j]+a0)%3
   diff=W-sum(r)
   if diff<0 or diff%3:continue
   for qi in range(diff//3):j=max(range(35),key=lambda t:V[t]-r[t]+.4*rng.random());r[j]+=3
   key=(tuple(pars[1:]),tuple(r))
   if key in seen:continue
   seen.add(key);pr=sum(abs(v-l)for v,l in zip(V,r))+.2*d+.03*b+(0.3 if h==7 else 0)+rng.random()*3
   jobs.append((pr,name,tuple(pars[1:]),r,s0))
jobs.sort();print('true-height-targeted different nearby colour/lift configurations',len(jobs),flush=True)
# Send one physical W at a time, never treating any incomplete batch as proof about the whole shape.
sys.argv=['q','839-6','x','ownerfirst','2','1',sys.argv[1]];import stream_839 as ss
for n,(pr,name,par,r,s0)in enumerate(jobs[:5000]):
 i=name.split('_')[0]+'x'+str(n);m=sum(r);k,h,a,b,c,d,e,y,z=par;P=5*b+8*d+4*e+9*y+10*z-(20*k+h);tr=10*c+4*d+12*e+12*y+20*z-35*k
 raw='leaf '+str(m)+' orbit 1 signal '+' '.join(str(100*a+10*b+c)+':'+str(v)for(a,b,c),v in zip(T,r)if v)
 j=(i,'123456789abcdef',0,raw,par,P,tr,m);ans=ss.go(j,1.4)
 if ans and ans['verdict']=='YES':
  f=p/'construct-starline-true.rows';f.write_text(ans['genuine']);print('GENUINE',name,s0,ans,flush=True);break
 if n%100==0:print('attempt-count (not a height proof)',n,'latest',name,flush=True)
