"""Try all integer off-flat levels when splitting one projective label of a genuine 25-plane 5D near-cover. Only a native checked six-dimensional positive witness counts."""
from pathlib import Path
from collections import Counter
from itertools import product
import ast,sys,itertools,numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
P=Path(__file__).resolve().parent
def lift(B,g,sec=2):
 w=np.array([(10,2,1)[min(1+s.bit_count(),6-s.bit_count())-1]for s in range(32)],int);ww=Counter(tuple(b)for b in B);U=[i for i in range(6)if i!=g];choices=[];js=[];nn=0;mxs=[];nums=[]
 for b,n in ww.items():
  f=[sum((1-b[j])for i,j in enumerate(U)if s>>i&1)for s in range(32)];R=[]
  for h in sorted(set(f)):
   a=np.array([int(c==h)for c in f],int);R.append((h,a));nn+=1
  choices.append(R);mxs.append(max(sum(a)for h,a in R));nums.append(n)
 qs=[max(int(w@a)for h,a in R)for R in choices];bgt=sum(i*j for i,j in zip(qs,nums))-9*sum(w);k=sum(x*y for x,y in zip(mxs,nums))-32*9
 if bgt<0:return None,'weightcap'+str(bgt)
 if k<0:return None,'cap'+str(k)
 cols=[];meta=[];N=len(ww);count=0
 for j,((b,n),R)in enumerate(zip(ww.items(),choices)):
  for h,a in R:
   loss=qs[j]-int(w@a)
   if mxs[j]-sum(a)>k or loss>bgt:continue
   t=np.zeros(N,int);t[j]=1;cols.append(np.r_[a,t,int(loss>0),loss]);meta.append((b,h));count+=1
 A=np.column_stack(cols);low=np.r_[np.full(32,9),nums,0,0];up=np.r_[9+bgt//w,nums,bgt//10,bgt]
 res=milp(np.zeros(count),integrality=np.ones(count),bounds=Bounds(0,max(nums)),constraints=LinearConstraint(A,low,up),options={'time_limit':sec,'mip_rel_gap':0})
 if res.x is None:return None,'status'+str(res.status)+'offweight'+str(bgt)
 y=np.rint(res.x).astype(int);val=A@y
 if not np.all(val>=low)or not np.all(val<=up):return None,'numerical-invalid'
 edge=[0]*7;edge[g]=edge[6]=1;out=[tuple(edge),tuple(edge)]
 for n,(b,h)in zip(y,meta):
  c=[1-x for x in b]+[1-h];c[g]-=c[6];out.extend([tuple(c)]*n)
 assert len(out)==27 and all(sum(c)==2 for c in out)
 cv={s:sum(sum(a[i]for i in range(6)if s>>i&1)==1 for a in out)for s in range(64)}
 loss=sum(max(11-v,0)for s,v in cv.items()if s)
 assert cv[0]==0 and loss<=2
 return out,('TRUE',loss,[(s,v)for s,v in cv.items()if 0<s and v<11],dict(Counter(cv.values())))
def check(B,tag):
 for g in range(6):
  out,z=lift(B,g);print(tag,'split',g,z,flush=True)
  if out:
   (P/'two-lift-certificate.json').write_text(__import__('json').dumps(out));print('found 27 actual integer coefficient hyperplanes',flush=True);return True
 return False
if __name__=='__main__':
 for j,l in enumerate((P/'five-small.log').read_text().splitlines()):
  if l.startswith('TRUE 5D') and check(ast.literal_eval(l.split(' columns ')[1]),j):break
