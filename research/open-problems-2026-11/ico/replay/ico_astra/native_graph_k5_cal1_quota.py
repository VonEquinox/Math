"""Rank-one interpolation-defect census: the m uncalibrated profiles vanish on every actually disturbed fixed row, balanced on all other facets. Two prescribed hinge factors, exactly m noncalibrated, 9-m calibrated residuals. Explore finite true E-orbits with exact quota duals (no floating-point feasibility is accepted)."""
from native_graph_k5_calibration_families import *
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
import numpy as np
from residual_screen import sign,sub,mul,O,matrix_rank
from fractions import Fraction as F
Z=json.load((c/'eligible.json').open());FULL=json.load((t/'K5rank6RightGammaCertificate.json').open());SS=[sum(1<<j for j,q in enumerate(row)if q!=O)for row in S];C0=[(i,j)for i in range(24)for j in range(30)if SS[i]>>j&1];cv={e:k for k,e in enumerate(C0)};A=[[tuple(map(F,q))for q in r]for r in K['eq']];Rcal=[tuple(r)for r in FULL['rect']];hinge=[(sum(1<<i for i,s in enumerate(SS)if SS[h]&~s==0),SS[h])for h in H];hmask=sum(1<<i for i in H);P2=[]
for j,e in enumerate(C0):
 i,v=e
 for k,f in enumerate(C0[:j]):
  a,b=f
  if i!=a and v!=b and sign(sub(mul(S[i][v],S[a][b]),mul(S[i][b],S[a][v])))>0:P2.append((j,k))
def raycone(mask):
 q=[r for k,r in enumerate(A)if not mask>>(k//2)&1];data=f'{len(q)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in row)for row in q)+'\n';s=subprocess.run(['/tmp/ico9sixpure/r4dd'],input=data,text=True,capture_output=True,check=True).stdout.split();n,_,_,*L=map(int,s);assert n==len(set(L));return L
def rectangles(rays,allowed):
 full=(1<<30)-1;inter={full}
 for i,u in enumerate(SS):
  if allowed>>i&1:inter|={u&v for v in list(inter)}
 R=set()
 for q in inter:
  y=0
  for r in rays:
   if r&~q==0:y|=r
  if y:
   a=sum(1<<i for i,s in enumerate(SS)if allowed>>i&1 and not y&~s)
   if a:R.add((a,y))
 return sorted(R)
def bitmem(R):
 return [sum(1<<j for j,(a,b)in enumerate(R)if a>>i&b>>k&1)for i,k in C0]
def work(E):
 fixedE=sum(1<<v for j,v in enumerate(fixed)if E>>j&1)
 L=raycone(E);ff=((1<<24)-1)^hmask;C=rectangles(FULL['rays'],ff);T0=rectangles(L,ff^fixedE);(c/f'{E}.cone.json').write_text(json.dumps({'rays':L,'c':C,'u':T0},separators=(',',':')));R=C+T0;n=len(R);nc=len(C);cap9=(1<<len(C))-1;Hown=bitmem(hinge);CM=bitmem(R);ranks=Z['allranks'][str(E)];print('true EMASK',E,'rank',ranks,'Gamma',len(L),'phase rectangle counts',nc,len(T0),flush=True)
 for m0 in range(5,9-ranks):
  dtypes=(9-m0,m0);DEM=[];zz=[];seen=set()
  def mk(ms,d,who):
   if d<=0 or(ms,d)in seen:return
   zz.append(ms);DEM.append((d,who));seen.add((ms,d))
  for i,e in enumerate(C0):mk(CM[i],1-Hown[i].bit_count(),e)
  for i in fixed:mk(sum(1<<k for k,(a,b)in enumerate(R)if a>>i&1),2,(-1,i))
  pair={}
  for e,f in P2:
   d=2-(Hown[e]|Hown[f]).bit_count()
   if d>0:pair[CM[e]|CM[f],d]=(e,f)
  for step in range(28):
   I=[];J=[];data=[]
   for i,ms in enumerate(zz):
    m=ms
    while m:b=m&-m;m^=b;I.append(i);J.append(b.bit_length()-1);data.append(-1.)
   n0=len(zz)
   for k in range(n):I.append(n0+int(k>=nc));J.append(k);data.append(1.)
   I.extend((n0,n0+1));J.extend((n,n));data.extend((-float(dtypes[0]),-float(dtypes[1])));mat=coo_matrix((data,(I,J)),shape=(n0+2,n+1)).tocsr();f=linprog(np.r_[np.zeros(n),1.],A_ub=mat,b_ub=-np.array([d for d,who in DEM]+[0,0]),bounds=(0,None),method='highs');assert f.success
   wt=np.maximum(0,np.rint(-f.ineqlin.marginals[:n0]*10**6)).astype(np.int64);load=[0]*n;dem=0;proof=[]
   for (d,e),w,ms in zip(DEM,wt,zz):
    if w:
     w=int(w);dem+=d*w;proof.append((w,d,e));m=ms
     while m:b=m&-m;m^=b;load[b.bit_length()-1]+=w
   sc=max(load[:nc]);su=max(load[nc:]);bound=dtypes[0]*sc+dtypes[1]*su
   if dem>bound:
    (c/f'{E}_{m0}.weighted.json').write_text(json.dumps({'E':E,'m':m0,'w':proof,'demand':dem,'lc':sc,'lu':su},separators=(',',':')));print('CALONE',E,m0,'E count',E.bit_count(),'weighted strictly',dem,'>',bound,'steps',step,flush=True);break
   occ=[(1<<j,u)for j,u in enumerate(f.x[:n])if u>1e-8];V0=[]
   for key,(e,f0)in pair.items():
    ms,d=key
    if(ms,d)in seen:continue
    a=sum(v for j,v in occ if ms&j)
    if a<d-1e-7:V0.append((a/d,ms,d,e,f0))
   if not V0:print('CALONE',E,m0,'relaxation ceiling lambda',float(f.fun),'no strict certificate',flush=True);break
   for _,ms,d,e,f in sorted(V0)[:60]:mk(ms,d,(*C0[e],*C0[f]))
if __name__=='__main__':
 sh,mo=map(int,sys.argv[1:]);U=sorted(Z['eligible'],key=lambda x:(x.bit_count(),x));print('rank-one defect live target orbit models',len(U),flush=True)
 for j,m in enumerate(U):
  if j%mo==sh:work(m)
