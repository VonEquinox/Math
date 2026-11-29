#!/usr/bin/env python3
"""Finite-field nonzero minors certify nonexistence when full column rank; p-adically recover a witness when one exists."""
import numpy as np
from math import gcd,isqrt,lcm
from pathlib import Path
import sys,json,time
from four_catalan_jets import solve
P=100003
def rr(x,m):
 b=isqrt(m//2);v,u=m,x;w,y=0,1
 while u>b:
  a=v//u;v,u=u,v-a*u;w,y=y,w-a*y
 if y<0:u,y=-u,-y
 if abs(u)>b or not 0<y<=b or gcd(u,y)!=1 or (x*y-u)%m:return None
 return u,y
def mode(k,sh,rows):
 nr,n=len(rows),len(sh); st=time.monotonic()
 pm=np.array([[x%P for x in row] for row in rows],dtype=np.int64);a=pm.copy(); rowids=list(range(nr)); piv=[];i=0
 for j in list(range(1,n))+[0]:
  r=np.flatnonzero(a[i:,j])
  if not len(r):continue
  ix=i+int(r[0])
  if ix!=i:a[[ix,i]]=a[[i,ix]];rowids[i],rowids[ix]=rowids[ix],rowids[i]
  v=pow(int(a[i,j]),-1,P);a[i]=a[i]*v%P
  if i+1<nr:a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i])%P
  piv.append(j);i+=1
  if i==nr:break
 if len(piv)==n:
  print(k,2*k-1,'NO-fullminor',nr,n,len(piv),round(time.monotonic()-st,2),flush=True);return False
 if 0 in piv:
  print(k,2*k-1,'mod-NO-nonfull; need rigorous characteristic-zero rank upper',nr,n,len(piv),flush=True);return False
 print(k,2*k-1,'mod-YES under consideration',nr,n,len(piv),round(time.monotonic()-st,2),flush=True)
 if '--lift' not in sys.argv:return True
 sel=rowids[:i];A=np.array([[rows[t][j] for j in piv] for t in sel],dtype=object);b=np.array([-rows[t][0] for t in sel],dtype=object)
 mat=pm[sel][:,piv].copy();B=np.eye(i,dtype=np.int64)
 for j in range(i):
  h=np.flatnonzero(mat[j:,j]);assert len(h); t=j+int(h[0])
  if j!=t:mat[[j,t]]=mat[[t,j]];B[[j,t]]=B[[t,j]]
  t=pow(int(mat[j,j]),-1,P);mat[j]=mat[j]*t%P;B[j]=B[j]*t%P
  c=mat[:,j].copy();c[j]=0;mat=(mat-c[:,None]*mat[j])%P;B=(B-c[:,None]*B[j])%P
 assert np.array_equal(mat,np.eye(i,dtype=np.int64))
 z=[0]*i;m=1;res=b.copy();stage=1;Ast=zip(*A);max_steps=1500
 for step in range(1,max_steps+1):
  d=B@np.asarray(res%P,dtype=np.int64)%P;dx=[int(x)for x in d];z=[x+m*y for x,y in zip(z,dx)]
  res=(res-A@np.array(dx,dtype=object))//P;m*=P
  if step<stage:continue
  stage=max(step+1,step*5//4);R=[rr(x,m) for x in z]
  if any(x is None for x in R):continue
  den=lcm(*(f[1]for f in R));xx=[0]*n;xx[0]=den
  for j,f in zip(piv,R):xx[j]=f[0]*(den//f[1])
  if any(sum(t*w for t,w in zip(row,xx))for row in rows):continue
  f=Path(__file__).parent/'certificate_examples'/f'catalan_four_k{k}_D{2*k-1}.json'
  f.write_text(json.dumps(dict(n=4,k=k,D=2*k-1,normalization=den,catalan_R=[(a,c)for a,c in zip(sh,xx) if c]),separators=(',',':'))+'\n')
  print(k,'EXACT-yes',round(time.monotonic()-st,2),step,'digits',len(str(den)),'terms',sum(bool(x)for x in xx),flush=True);return True
 print(k,'p-adic deadline; not a certificate',flush=True);return False
if __name__=='__main__':
 for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
  if solve(k,mode=mode) and '--first' in sys.argv:break
