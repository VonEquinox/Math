"""Recover the four balanced heights for the single four-slot K2,2 profile on the physical square, then bound each actual remaining slack entry with original numerical values."""
from polar_coplanar_four_cones import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from polar_dd_audit import dd as fullcone
import json,sys
D=(0,2,4,6)
def run():
 _,_,M,U=pre([]);pp=prlist(D);pr=pp[104];assert pr==(5,17,68,80)
 K,H,Z,I,si=sqshape(pr,U,M);r=dd(I,len(K));assert len(K)==len(r)==1 and len(Z)==1
 def dol(w):return sumq(mul(a,b)for a,b in zip(w,r[0]))
 t=dol(Z[0]);assert sign(t)>0;hh=[[div(dol(a),t)for a in H[l]]for l in range(4)];assert all(sumq(hh[l][i]for l in range(4)if pr[l]>>j&1)==S[i][j]for i in range(30)for j in D)
 E=[];Lo={}
 for j in set(range(32))-set(D):
  cap=[min([div(S[k][j],hv)for k,hv in enumerate(h)if hv!=O],key=keyq)for h in hh]
  for i in range(30):
   u=sub(S[i][j],sumq(mul(hh[l][i],cap[l])for l in range(4)))
   if sign(u)>0:E.append((i,j));Lo[i,j]=u
 E.sort();Y,N=fullcone(D,'/tmp/ico_polar_dd');Ys=sorted({tuple(k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)for r,c in Y}-{()});rr=[];cc=[]
 for n,y in enumerate(Ys):rr.extend([n]*len(y));cc.extend(y)
 A=csr_matrix((np.ones(len(rr),dtype=np.int32),(rr,cc)),shape=(len(Ys),len(E)));z=linprog(-np.ones(len(E)),A_ub=A,b_ub=np.ones(len(Ys)),bounds=(0,None),method='highs');assert z.success;w=np.rint(z.x*10**7).astype(np.int64);mx=int(np.max(A@w));total=int(w.sum());ww=w.tolist();print('exact square K22 unique full numerical shapes; forced exterior cells',len(E),'pure',sum(Lo[i,j]==S[i][j]for i,j in E),'rectangles',len(Ys),'fractional actual original',total,mx,'for seven',total>7*mx,flush=True)
 X={'D':D,'E':E,'w':ww,'sum':total,'cap':mx};Path('polar_coplanar_last_value.json').write_text(json.dumps(X,separators=(',',':'))+'\n')
 if total>7*mx:return
 bad=[[b for b,(p,q)in enumerate(E[:a])if i!=p and j!=q and sign(sub(mul(Lo[i,j],Lo[p,q]),mul(S[i][q],S[p][j])))>0]for a,(i,j)in enumerate(E)];f0=Path('/tmp/ico_coplanar_s4.dat')
 with open(f0,'w')as f:
  print(len(E),len(Ys),mx,file=f)
  for k,bb in enumerate(bad):print(ww[k],len(bb),*bb,file=f)
  for y in Ys:print(len(y),*y,file=f)
 import subprocess
 for a in ['polar_fixed_generic']:
  ex=f'/tmp/ico_{a}_s4';subprocess.run(['g++','-O3','-std=c++17',a+'.cpp','-o',ex],check=True);res=subprocess.run([ex,'7','0'],stdin=f0.open(),text=True,capture_output=True,check=True).stdout;print(res,flush=True)
if __name__=='__main__':run()
