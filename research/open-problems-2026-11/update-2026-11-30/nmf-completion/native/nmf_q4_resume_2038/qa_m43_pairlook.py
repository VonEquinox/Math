"""Unclipped control/accelerated canonical output equality incl. nonempty cases. Reimplement the look-ahead in pure Python on random small states."""
from pathlib import Path
import re,os,subprocess as sp,resource,time,random,itertools
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_pairlook_qa';Z.mkdir(exist_ok=True)
B={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','ROW_ORDER','ROW_CLASS_ORDER','COL_REVERSE','CAN_EARLY_MASK','FLIP_DEGREE','SIG_ASC')}
def masks():
 rng=random.Random(543);ncase=nv=pass0=0
 for _ in range(1000):
  p=rng.randrange(5,10);q=rng.randrange(5,10);h=rng.randrange(1,p);rows=[set(rng.sample(range(q),rng.randrange(2,q+1)))for k in range(p)];d=list(map(len,rows));e=[sum(j in x for x in rows)for j in range(q)];C=[{i for i in range(h)if j in rows[i]}for j in range(q)];rem=[e[j]-len(C[j])for j in range(q)];mis=[{z for z in range(q)if z!=j and not(C[j]&C[z])}for j in range(q)];upper=[sum(sorted((v-1 for v in d[h+1:]),reverse=True)[:k])for k in range(p+1)];sl=lambda x:sum(e[j]-1 for j in x)-(p-1);cap=[1+sl(rows[i])-sum(len(rows[z]&rows[i])-1 for z in range(h)if z!=i)for i in range(h)]
  F={j for j in range(q)if rem[j]==p-h};A={j for j in range(q)if rem[j]}
  req=[len(mis[j])-upper[rem[j]-1] if rem[j]else 0 for j in range(q)]
  for j in range(q):
   if rem[j]<=p-h-1 and len(mis[j])>upper[rem[j]]:F.add(j)
   if rem[j]and req[j]>d[h]-1:A.discard(j)
  valid=True
  for _ in range(16 if h>=3 else 0):
   old=(F.copy(),A.copy())
   if not F<=A:valid=False;break
   for i in range(h):
    av=rows[i]&A
    if not av:valid=False;break
    if len(av)==1:F.update(av)
    v=len(rows[i]&F)
    if v>cap[i]:valid=False;break
    if v==cap[i]:A-=rows[i]-F
   if not valid or len(F)>d[h]or len(A)<d[h]:valid=False;break
   if len(F)==d[h]:A&=F
   if len(A)==d[h]:F|=A
   if old==(F,A):break
  ncase+=1
  for xx in itertools.combinations(range(q),d[h]):
   x=set(xx);nv+=1;z=[len(x&u)for u in rows[:h]];c1=[u|({h}if j in x else set())for j,u in enumerate(C)];rr=[e[j]-len(v)for j,v in enumerate(c1)]
   true=(all(0<=k<=p-h-1 for k in rr)and all(sum(z!=j and not(c1[j]&c1[z])for z in range(q))<=upper[rr[j]]for j in range(q))and all(1<=u<=b for u,b in zip(z,cap))and sum(u-1 for u in z)<=sl(x))
   got=(valid and F<=x<=A and all(len(mis[j]&x)>=req[j]for j in x)and all(1<=u<=b for u,b in zip(z,cap))and sum(u-1 for u in z)<=sl(x))
   assert true==got,(p,q,h,F,A,x,req,true,got);pass0+=true
 print('PASS Python independently matched each direct-child condition:',ncase,'random prefixes',nv,'candidate rows',pass0,'survivors',flush=True)
if __name__=='__main__':
 masks()
 for p,q,i,mode in [(9,9,433,137),(10,10,4292,140),(10,10,652,147),(10,9,2455,137),(9,9,251,137),(10,10,3072,147)]:
  A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)];n=None;env=dict(B,**parameters(mode),CAN_EARLY_MASK='1016');tt=[];vs=[]
  for h in ['pairinc','pairlook']:
   start=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime;rr=sp.run([str(D/('r8_43gen_'+h)),*map(str,[p,q,7,43,i,len(A)])],env=env,capture_output=True,check=True)
   cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-start;tt.append(round(cpu,3));lg=rr.stderr;v=int(re.search(rb'visits (\d+)',lg)[1]);vs.append(v);proof=[int(re.search(rb' '+s+rb' (\d+)',lg)[1])for s in [b'leaves',b'paritysurvivorleaves',b'parityorbits']]
   pref=Z/f'{p}x{q}_{i}_{mode}_{h}';Path(str(pref)+'.log').write_bytes(lg);Path(str(pref)+'.raw').write_bytes(rr.stdout)
   if n is None:n=rr.stdout,proof
   else:assert n==(rr.stdout,proof)and v<=vs[0]
  print('PASS full viable leaves and emissions identical',p,q,i,'calls before/after',vs,'emissions',len(n[0].splitlines()),'CPU',tt,flush=True)
