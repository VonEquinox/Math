"""Dual separation for mixed types (labels seeing all opposite-axis groups vs not). Global without invariance of factorization, integer check on full orbit catalogue."""
from even_refined_weights import *
import subprocess as sp
def pack():
 rr=np.load(RFILE)['reps'];PP,II,ss,V,mem=prepare();path='/tmp/ico_midpoint_pair_profiles.bin';fp='/tmp/ico_midpoint_profile_input'
 with open(fp,'w')as f:
  print(len(E),len(PP),len(ss),len(rr),file=f)
  for i,j in E:print(i,j,file=f)
  for (x,y),o in zip(PP,II): print(x,y,o,file=f)
  for r,c,w in rr:print(r,c,file=f)
 tool='/tmp/ico_midpoint_load';sp.run(['g++','-O3','-std=c++17',str(here/'midpoint_all_profiles.cpp'),'-o',tool],check=True)
 with open(fp)as f:sp.run([tool,path],stdin=f,check=True)
 Q=np.fromfile(path,dtype=np.uint8).reshape((len(rr),len(ss)));co=np.load(RFILE)['counts'];d=np.load(RFILE)['sizes'];D=np.r_[d,2*ss];Z=np.concatenate((co.astype(np.uint8),Q),axis=1);np.save('/tmp/ico_mid_all.npy',Z);return rr,Z,D,mem
def small_lp(c,d,fullsel,ngood,nother):
 # w>=0, good*w<=q0, others*w<=q1, fix q0 and q1 budget <=1; maximize d*w. Separate on all profiles; approximate LP, integer reconstruction below.
 n,t=c.shape;mask=np.ones(n,bool);v0=np.flatnonzero(fullsel);v1=np.flatnonzero(~fullsel);ma=np.zeros((1,t+2));ma[0,t:]=[ngood,nother];rows=[ma];rhs=[1.];idx=set()
 for j in [v0[c[v0,0].argmax()],v1[c[v1,0].argmax()]]:idx.add(int(j))
 reps=set()
 for steps in range(65):
  I=sorted(idx);A=np.zeros((len(I),t+2));A[:,:t]=c[I];A[:,-2]=-fullsel[I].astype(float);A[:,-1]=-(~fullsel[I]).astype(float);al=np.r_[ma,A];rhs=np.r_[1.,np.zeros(len(I))]
  r=linprog(np.r_[-d,0.,0.],A_ub=al,b_ub=rhs,bounds=(0,None),method='highs')
  if not r.success:
   # Give every coordinate at least one row bounded; all positive cell/pair orbit coordinates do have individual feasible incidences.
   if r.status==3:
    for i in range(t):idx.add(int(np.argmax(c[:,i])))
    continue
   raise RuntimeError(r.message)
  w=r.x[:-2];nz=np.flatnonzero(w>1e-10);score=(c[:,nz]@w[nz]);over=score-np.where(fullsel,r.x[-2],r.x[-1]);bad=np.flatnonzero(over>1e-8)
  if not len(bad):return w,float(-r.fun),score
  # batched top cuts for both classes, exclude tangential repeats
  for zz in [bad[fullsel[bad]],bad[~fullsel[bad]]]:
   if len(zz):idx.update(map(int,zz[np.argsort(over[zz])[-min(12,len(zz)):]]))
 print('cutting-plane partial iteration',steps,'active',len(idx),flush=True);return w,float(-r.fun),score
def run():
 from fractions import Fraction
 import math
 rr,Z,D,mem=pack();J=np.arange(len(D));out=[]
 for side in range(2):
  fullsel=np.array([full(int([a,b][side]),[road,vc][side])for a,b,w in rr]);
  for ngood in [10,9,8,7]:
   w,val,score=small_lp(Z,D,fullsel,ngood,11-ngood);nz=np.flatnonzero(w>1e-10)
   for scale in (50,100,500,1000,5000,10000,100000,1000000):
    a=np.floor(w*scale+.5).astype(np.int64);nz=np.flatnonzero(a)
    if not len(nz):continue
    loads=Z[:,nz]@a[nz];good=int(loads[fullsel].max());bad=int(loads[~fullsel].max());v=int(D@a);sd=ngood*good+(11-ngood)*bad
    if v>sd or scale==1000000:break
   print('side ngood',side,ngood,'upper separated',val,'exact weighted ratio',v,'/',sd,'positive excl',v>sd,'weights',len(nz),flush=True)
   if v>sd:
    js=[([E[x]for x in mem[i-10][0]]if i>=10 else[orbs[i][2][0]],int(a[i]))for i in nz];out.append(dict(side=side,ngood=ngood,good=good,bad=bad,demand=v,terms=js));(here/'midpoint_mixed_exact.json').write_text(json.dumps(out)+'\n')
   else:break
if __name__=='__main__':run()
