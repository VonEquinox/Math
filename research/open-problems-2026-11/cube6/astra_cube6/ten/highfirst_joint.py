"""Reverse high-Walsh reconstruction of pure systems with few triple-layer excesses.
Fix upper true columns first, enumerate the small triple excess, determine every pair-degree and pair-entry parity, then recurse only on half-sized graphs.
"""
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import sys,subprocess,tempfile,numpy as np
sigma,beta=map(int,sys.argv[1:3]);fix=int(sys.argv[3])if len(sys.argv)>3 else -1;SPEC=[(15,(-2,-1,0,1,1,1,2)),(15,(-1,-1,-1,1,1,1,2)),(16,(-3,-2,1,1,1,1,3)),(18,(-3,-1,1,1,1,1,2)),(18,(-2,-2,1,1,1,1,2))];assert fix==-1 or (sigma==0 and fix in range(5));J=30 if fix==-1 else SPEC[fix][0];fixed=None if fix==-1 else SPEC[fix][1];T=J-10*sigma-2*beta;assert sigma in(0,1)and 0<=T<=4
I=range(7);E=list(combinations(I,2));Tr=list(combinations(I,3));FE=[sum(1<<a for a in z)for z in E];FT=[sum(1<<a for a in z)for z in Tr];V=np.array([1<<i for i in I]+FE+FT);F=np.array([127^(1<<i)for i in I]+[127^t for t in FT]+FE);W=(1-2*(np.bitwise_count(F[:,None]&V[None,:]).astype(np.int16)%2))
sig=np.zeros(7,dtype=np.int16);sig[0]=sigma
shape=[(5,0,0,0,0,0,0),(3,2,0,0,0,0,0),(4,1,0,0,0,0,0),(2,2,1,0,0,0,0)]
B=[];btype=[]
for t,s in enumerate(shape):
 for b in sorted(set(permutations(s))):B.append(b);btype.append(t)
Bidx={b:i for i,b in enumerate(B)};H=np.array([[int(sum((1-b[i])for i in I if int(s)>>i&1)==1)for s in V]for b in B],dtype=np.int16);FH=H@W.T
fixedW=np.zeros(63,dtype=np.int16)if fixed is None else W@np.array([sum(fixed[i]for i in I if int(v)>>i&1)==1 for v in V],dtype=np.int16)
per=[z for z in permutations(I)if (not sigma or z[0]==0)and(fixed is None or all(fixed[i]==fixed[z[i]]for i in I))]
pm=np.array([[Bidx[tuple(b[k]for k in z)]for b in B]for z in per],dtype=np.int16)
C=int(70+J-5*sigma-5*beta+sum(map(int,fixedW[:7])));plans=[(a,b,c,d)for a in range(C//30+1)for b in range(C//35+1)for c in range(C//10+1)for d in range(C//20+1)if 30*a+35*b+10*c+20*d==C]
by=[np.flatnonzero(np.array(btype)==j)for j in range(4)];tri=np.atleast_2d(np.array(list(combinations_with_replacement(range(35),T)),dtype=np.int16));tri=tri.reshape(-1,T)if T else np.zeros((1,0),dtype=np.int16)
Z1=np.array([[int(k in t)for k in I]for t in Tr],np.int16);Z2=np.array([[int(u in t and v in t)for u,v in E]for t in Tr],np.int16);cd=Z1[tri].sum(1,dtype=np.int16);cp=Z2[tri].sum(1,dtype=np.int16)
ii=np.array([u for u,v in E]);jj=np.array([v for u,v in E]);QU=sum(sig)+beta+T;dsum=QU
@lru_cache(None)
def pairs(deg):
 if not any(deg):return (bytes(21),)
 if min(deg)<0 or sum(deg)%2 or max(deg)*2>sum(deg):return ()
 i=next(j for j,v in enumerate(deg)if v);neighbors=[k for k,v in enumerate(deg)if v and k!=i];out=[]
 for nb in combinations_with_replacement(neighbors,deg[i]):
  a=list(deg);a[i]=0;ok=True;ee=[]
  for k in nb:
   a[k]-=1;ee.append(E.index(tuple(sorted((i,k)))))
   if a[k]<0:ok=False;break
  if not ok:continue
  for b in pairs(tuple(a)):
   z=bytearray(b)
   for e in ee:z[e]+=1
   out.append(bytes(z))
 return tuple(out)
N=Counter();requests=set()
def leaf(choice):
 N['high']+=1;hw=fixedW+(FH[list(choice)].sum(0,dtype=np.int16)if choice else np.zeros(63,dtype=np.int16))
 # F_i(6)= -10-sigma+beta-T+2*(sigma_i-b_i+c_i). Recover b_i.
 scratch=-10-sigma+beta-T-hw[:7]; 
 if any(scratch%2):return
 b=cd+sig+scratch//2;good=np.all((b>=0)&(b<=beta),axis=1)&(b.sum(1)==2*beta)
 J=np.flatnonzero(good);N['degree']+=len(J)
 if not len(J):return
 b=b[J];c=cd[J];p=cp[J]
 # four * pair entry parity is determined by degree-two residual modulo 8.
 r=hw[42:]+10-QU+2*(sig[ii]+sig[jj]+b[:,ii]+b[:,jj]+c[:,ii]+c[:,jj])-4*p
 keep=np.all(r%4==0,axis=1);J=J[keep];b=b[keep];par=(r[keep]//4)%2
 pd=par@np.array([[int(i in e)for i in I]for e in E],dtype=np.int16);dd=b-pd
 keep=np.all((dd>=0)&(dd%2==0),axis=1);N['par']+=int(keep.sum())
 for loc in np.flatnonzero(keep):
  for zz in pairs(tuple(map(int,dd[loc]//2))):
   pe=par[loc]+2*np.frombuffer(zz,'u1');N['enew']+=1
   prof=np.zeros(63,dtype=np.int16);prof[:7]=sig;prof[7:28]=pe;np.add.at(prof,28+tri[J[loc]],1)
   wtar=-10+W@prof;assert np.all(wtar[:7]==hw[:7]);diff=hw-wtar
   if np.any(diff[7:]%8) or np.min(diff[7:42])<0:continue
   x=tuple(map(int,diff[7:]//8));requests.add(x);N['valid']+=1
def iterp(items,j,prev,sg,choice):
 if j==len(items):leaf(choice);return
 typ=items[j];lower=prev if j and items[j-1]==typ else -1;se=set()
 for q0 in by[typ]:
  q=int(q0)
  if q in se:continue
  orb=pm[sg,q];se.update(map(int,orb));assert min(orb)==q
  if q<lower:continue
  sg1=sg[orb==q];iterp(items,j+1,q,sg1,choice+[q])
for plan in plans:
 items=[i for i,n in enumerate(plan)for _ in range(n)];iterp(items,0,-1,np.arange(len(per)),[])
 print('highfirst plan',sigma,beta,plan,dict(N),len(requests),flush=True)
print('HIGHFIRST FINAL',fix,sigma,beta,T,'upper plans',plans,'stats',dict(N),'low instances',len(requests),flush=True)
if requests:
 with tempfile.TemporaryDirectory()as tmp:
  tmp=Path(tmp);fn=tmp/'instances';fn.write_text(''.join('0 '+str(i)+' '+' '.join(map(str,x))+'\n'for i,x in enumerate(sorted(requests))))
  p=Path(__file__).resolve().parent;root=p.parent.parent if (p.parent.parent/'astra_cube6').exists()else Path.cwd();exe=tmp/'low'
  subprocess.run(['c++','-std=c++17','-O3',root/'astra_cube6'/'lower_exact.cpp','-o',exe],check=True);ans=subprocess.check_output([exe,fn],text=True);print(ans.splitlines()[-1],flush=True)
  if 'SAT 'in ans:print('POSITIVE IN LOW MODEL NEEDS HIGH RECOMBINATION AND FULL 63 ROW CHECK',flush=True)

