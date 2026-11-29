#!/usr/bin/env python3
"""Standalone exact checker and ETR-INV reduction generator. Python stdlib.
Default: demo gate factorization plus exhaustive rational-grid local checks.
Arguments: SOURCE.json [WITNESS.json] emits independent fixed-support instance.
0-based SOURCE schema: {"n":4,"one":[1],"sum":[[0,1,2]],"prod1":[[0,3]]}.
WITNESS is optional list of rational strings, used only to independently verify exact reconstruction.
No arbitrary real-feasibility solver.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,sys
P=(0,1,0);Q=(1,0,0);D=(-1,1,0);E=(1,-2,0);J=(1,1,0);O=(0,0,1)
H=lambda x,y:(x,y,1)
TRACK={
 'X':lambda s:H(s,-100),'Y':lambda s:H(-100,s),'B':lambda s:H(s-200,100),
 'C':lambda s:H(s,100),'W+':lambda s:H(s+100,-100),'U':lambda s:H(100,-s),
 'N':lambda s:H(-100,-s),'W*':lambda s:H(-1,-s),'R':lambda s:H(s,1)}
ell=lambda a:a[0]+2*a[1]+10*a[2]
def phi(a):
 w=F(ell(a));x=F(a[0])/w;y=F(a[1])/w
 return F(1,3)+x/10000,F(1,3)+y/10000,F(1,3)-(x+y)/10000
class Gate:
 def __init__(self,source,witness=None):
  self.M=[];self.S=[];self.V=[];self.A={};v=[F(x)for x in witness] if witness is not None else [None]*source['n']
  if witness is not None:
   assert len(v)==source['n'] and all(F(1,2)<=x<=2 for x in v)
   assert all(v[i]==1 for i in source.get('one',[]))
   assert all(v[i]+v[j]==v[k]for i,j,k in source.get('sum',[]))
   assert all(v[i]*v[j]==1 for i,j in source.get('prod1',[]))
  self.x=[self.track('X',s)for s in v]
  for i in source.get('one',[]):self.row((self.x[i],),TRACK['X'](1))
  for i,j,k in source.get('sum',[]):self.add(i,j,k,v)
  for i,j in source.get('prod1',[]):self.inv(i,j,v)
 def label(self,coords):
  i=len(self.V);self.V.append(phi(coords)if coords is not None else None);return i
 def row(self,labs,p):
  assert 1<=len(labs)<=2 and len(set(labs))==len(labs) and all(0<=k<len(self.V)for k in labs)
  u=phi(p);assert sum(u)==1 and min(u)>0
  self.S.append(tuple(labs));self.M.append(u)
 def constant(self,coords):
  if coords not in self.A:
   j=self.label(coords);self.row((j,),coords);self.A[coords]=j
  return self.A[coords]
 def track(self,kind,s):
  p=TRACK[kind];k=self.label(p(s)if s is not None else None)
  L=self.constant(p(0));U=self.constant(p(3));self.row((L,k),p(F(1,2)));self.row((k,U),p(2))
  return k
 def add(self,i,j,k,v):
  ax,ay,az=self.x[i],self.x[j],self.x[k];x,y,z=v[i],v[j],v[k]
  Y=self.track('Y',y);B=self.track('B',y);C=self.track('C',z);Wp=self.track('W+',z)
  self.row((ay,B),D);self.row((Y,B),D);self.row((az,C),P);self.row((C,Wp),E)
  Z=self.label(H(x,y)if x is not None else None)
  self.row((ax,Z),P);self.row((Y,Z),Q);self.row((Z,Wp),D)
 def inv(self,i,j,v):
  x,y=v[i],v[j];R=self.track('R',x);U=self.track('U',y);N=self.track('N',y);W=self.track('W*',y)
  self.row((self.x[i],R),P);self.row((self.x[j],U),J);self.row((U,N),Q);self.row((N,W),Q);self.row((R,W),O)
 def rows(self):
  return dict(labels=len(self.V),allowed=self.S,observations=[list(map(str,row))for row in self.M])
 def verify(self):
  assert all(v is not None and sum(v)==1 and min(v)>0 for v in self.V)
  weights=[]
  for S,K in zip(self.S,self.M):
   F0=self.V[S[0]]
   if len(S)==1:assert F0==K;w=(F(1),)
   else:
    F1=self.V[S[1]]
    if F0==F1:assert F0==K;w=(F(1,2),F(1,2))
    else:
     i=next(i for i in range(3)if F0[i]!=F1[i]);t=(K[i]-F0[i])/(F1[i]-F0[i]);w=(1-t,t)
   assert len(w)==len(S)and min(w)>=0 and sum(w)==1
   assert all(sum(w[k]*self.V[j][i]for k,j in enumerate(S))==K[i]for i in range(3))
   weights.append(tuple(map(str,w)))
  return dict(left_weights_in_allowed_order=weights,normalized_right_labels=[list(map(str,p))for p in self.V])
def mul(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]
def in_segment(a,b,c):
 # Independent of the convex reconstruction used by Gate.verify: signed homogeneous cross products only.
 if mul(c,cross(a,b)):return False
 s=lambda u,v,i:(u[i]*ell(v)-v[i]*ell(u))*(1 if ell(u)*ell(v)>0 else -1)
 i=next((i for i in range(3)if s(a,b,i)),None)
 return all(s(a,c,j)==0 for j in range(3))if i is None else s(a,c,i)*s(b,c,i)<=0
def qa():
 def I(t,j):return tuple(int(F(x)*12)for x in TRACK[t](F(j,12)))
 guard=bridge=add=inv=0;R=range(6,25)
 for N in TRACK:
  for s in range(37):
   A=I(N,s);assert min(phi(A))>0
   assert (in_segment(I(N,0),A,I(N,6))and in_segment(A,I(N,36),I(N,24)))==(6<=s<=24)
   guard+=1
 for u,v in product(R,repeat=2):
  for a,b,d in [('X','B',D),('Y','B',D),('X','C',P),('C','W+',E),('X','U',J),('U','N',Q),('N','W*',Q),('X','R',P)]:
   assert in_segment(I(a,u),I(b,v),d)==(u==v);bridge+=1
  assert in_segment(I('R',u),I('W*',v),O)==(u*v==144);inv+=1
  Z=(u,v,12);assert in_segment(I('X',u),Z,P)and in_segment(I('Y',v),Z,Q)and min(phi(Z))>0
  for z in R:assert in_segment(Z,I('W+',z),D)==(u+v==z);add+=1
 example=dict(n=4,one=[1],sum=[[0,1,2]],prod1=[[0,3]])
 G=Gate(example,['1/2','1','3/2','2']);assert G.rows()==Gate(example).rows();G.verify()
 print('PASS independently checked signed rational endpoints; guards',guard,'bridges',bridge,'addition',add,'reciprocal',inv,'explicit matrix',len(G.M),'x3 labels',len(G.V))
if __name__=='__main__':
 if len(sys.argv)==1:qa()
 else:
  a=json.loads(Path(sys.argv[1]).read_text());v=json.loads(Path(sys.argv[2]).read_text())if len(sys.argv)>2 else None;g=Gate(a,v);d=g.rows()
  if v is not None:d['witness']=g.verify()
  print(json.dumps(d,ensure_ascii=False,indent=1))
