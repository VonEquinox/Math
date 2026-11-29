"""Positive witness search for a true first regular cyclic period; every accepted orbit is expanded at the real cube."""
import sys,itertools,warnings,math,json
from pathlib import Path
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore',message='Unrecognized options')
def go(N,mode,limit):
 from fractions import Fraction as F
 n=N-1;full=(1<<N)-1;h=sum(F(1,i)for i in range(1,N));K=(N//2)*h.denominator;L=math.lcm(*range(1,N));a=list(range(1,(1<<n)));ps=set(a);reps=[]
 def ro(s):return {(s<<d|s>>(N-d))&full for d in range(N)}
 while ps:
  s=min(ps);O={min(v,full^v)for v in ro(s)};ps-=O;reps.append(s)
 S0=(1<<(N//2))|1;mc=sorted(ro(S0));cols=[];data=[];fr=[]
 for s in range(1,1<<N):
  w=s.bit_count()
  if w==2:
   O=ro(s)
   if s!=min(O):continue
   cols.append([sum((S&t).bit_count()==1 for t in O)for S in reps]);data.append(('P',s));fr.append(F(3*K,N*n));continue
  if s&1 or w<3 or w>=N:continue
  # every connected orbit with one unique negative contains precisely one representative with centre at anchor0
  O=[((s<<d|s>>(N-d))&full,1<<d)for d in range(N)]
  cols.append([sum((S&t).bit_count()+(2-w)*bool(S&c)==1 for t,c in O)for S in reps]);data.append(('S',s));fr.append(F(K,N*n*math.comb(n-1,w-1)))
 A=np.array(cols,dtype='int32').T;f=np.array([int(t)for t in fr],dtype='int64');y=np.ones(len(reps),dtype='int64')*K;Y=y-A@f;assert all(t.denominator in(1,2)for t in fr)
 half=[i for i,t in enumerate(fr)if t.denominator==2];rng=np.random.default_rng(711)
 if mode==5:
  from star_cover_witness import solve_mod
  for p in [2,3,5,7,11]:
   try:solve_mod(A,Y,p,p**2);print("native local tori",p,True,flush=True)
   except AssertionError:print("native local tori",p,False,flush=True)
  np.savez_compressed("/tmp/maxplane_c12half.npz",A=A,Y=Y,f=f,fr=np.array([float(t)for t in fr]),pure=np.array([d=='P'for d,z in data]),mask=np.array([z for d,z in data]),ps=reps)
  return
 if mode==0:ids=half+list(range(N//2));lo=np.zeros(len(ids));up=np.ones(len(ids))
 elif mode==1:ids=[i for i,tag in enumerate(data)if tag[0]=='P' or i in half or (tag[1].bit_count()in(3,4,7,8))];lo=np.maximum(-f[ids],-2);up=np.ones(len(ids))*2
 elif mode==2:ids=list(range(len(f)));lo=np.maximum(-f[ids],-1);up=np.ones(len(ids))*2
 elif mode==3:ids=list(range(len(f)));lo=np.maximum(-f[ids],-3);up=np.ones(len(ids))*4
 print('start',N,mode,len(reps),len(ids),'k',K,'q',N//2,'rows range',min(Y),max(Y),flush=True)
 res=milp(np.arange(len(ids))*0.0 if mode%2==0 else rng.uniform(.2,1,len(ids)),integrality=np.ones(len(ids)),bounds=Bounds(lo,up),constraints=LinearConstraint(A[:,ids],Y,Y),options={'time_limit':limit,'presolve':True,'threads':1,'mip_rel_gap':1})
 print('finish',mode,res.status,res.x is not None,flush=True)
 if res.x is None:return
 f[ids]+=np.rint(res.x).astype('int64');assert np.all(A@f==y)and min(f)>=0
 R=Path(__file__).parent/'certificate_examples';J=dict(N=N,k=K,orbits=[[tag,s,int(x)]for (tag,s),x in zip(data,f)if x]);(R/('regular_cycle_first_N%02d.json'%N)).write_text(json.dumps(J,separators=(',',':'))+'\n')
if __name__=='__main__':go(*map(int,sys.argv[1:]))
