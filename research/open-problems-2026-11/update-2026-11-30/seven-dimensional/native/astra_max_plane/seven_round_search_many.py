"""Finite, positive one-period certificate accelerator for the unrestricted seven-cube.
Small orbit subfamilies are only construction devices, never lower-bound assumptions.
"""
import itertools,sys,json,warnings,random
from math import comb
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from one_excess_symmetry import norm
from star_cover_witness import solve_mod
from seven_orbit_repair import left
warnings.filterwarnings('ignore',message='Unrecognized options')
R=Path(__file__).parent/'certificate_examples'; qs=[0,7,42,105,140,105,42,7]
def group(name):
 # Each generator is a tuple of disjoint cycles.
 a,b,c,d=[((j,j+1),)for j in range(0,8,2)]
 s=[((0,2),(1,3)),((4,6),(5,7))];rotwp=((0,2,4,6),(1,3,5,7));pair23=((2,4),(3,5));seq={
 'c5c2':[((0,1,2,3,4),),((5,6),)],'c3c2':[((0,1,2),),((3,4),)],'c3c2c2':[((0,1,2),),((3,4),),((5,6),)],'c3c2diag':[((0,1,2),),((3,4),(5,6))],'c3diag':[((0,1,2),(3,4,5))],'cross24':[((0,1,2,3),(4,5)),((0,2),(4,5),(6,7))],'diag4':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7))],'c6diag':[((0,1,2,3,4,5),)],'c62':[((0,1,2,3,4,5),(6,7))],'d3diag':[((0,1,2),(3,4,5)),((1,2),(4,5))],'d8diag':[((0,1,2,3),(4,5,6,7)),((1,3),(5,7))],'c4diag':[((0,1,2,3),(4,5,6,7))],'c3diag_two':[((0,1,2),(3,4,5)),((6,7),)],'c3swap':[((0,1,2),),((3,4,5),),((0,3),(1,4),(2,5))],'d8v4':[a,b,c,d,s[0]],'v16':[a,b,c,d],'w128':[a,b,c,d,*s,((0,4),(1,5),(2,6),(3,7))],'d8c4':[a,b,s[0],((4,5,6,7),)],'c4v4':[((0,1,2,3),),c,d],'v8':[a,b,c],'aff2':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7)),((0,4),(1,5),(2,6),(3,7))],'aff16':[((0,1),(2,3),(4,5),(6,7)),((0,2),(1,3),(4,6),(5,7)),((0,4),(1,5),(2,6),(3,7)),((2,3),(6,7))],'d8d8':[a,b,c,d,*s], 'pair64':[a,b,c,d,rotwp], 'd8s2':[a,b,c,s[0]],'s3v8':[((0,1),),((0,1,2),),((3,4),),((5,6),)],'s3s3':[((0,1),),((0,1,2),),((3,4),),((3,4,5),)],'c3c3':[((0,1,2),),((3,4,5),)],'s3c3':[((0,1),),((0,1,2),),((3,4,5),)],'f42':[((0,1,2,3,4,5,6),),((1,3,2,6,4,5),)],'fano168':[((0,1,2,3,4,5,6),),((0,1),(2,4)),((1,2,4),(3,6,5))],'c5c3':[((0,1,2,3,4),),((5,6,7),)],'c7':[((0,1,2,3,4,5,6),)],'f21':[((0,1,2,3,4,5,6),),((1,2,4),(3,6,5))],'c5':[((0,1,2,3,4),)],'c3':[((0,1,2),)],'d14':[((0,1,2,3,4,5,6),),((1,6),(2,5),(3,4))],'c8':[((0,1,2,3,4,5,6,7),)],'c4c4':[((0,1,2,3),),((4,5,6,7),)],'s4s3':[((0,1),),((0,1,2,3),),((4,5),),((4,5,6),)],'s4s4':[((0,1),),((0,1,2,3),),((4,5),),((4,5,6,7),)],'s4v4':[((0,1),),((0,1,2,3),),c,d], 's3cube': [a,b,c,((0,2,4),(1,3,5)),((0,2),(1,3))]}
 gi=[]
 for cs in seq[name]:
  g=list(range(8))
  for C in cs:
   for i,j in zip(C,C[1:]+C[:1]):g[i]=j
  gi.append(g)
 G={tuple(range(8))};todo=list(G)
 while todo:
  p=todo.pop()
  for g in gi:
   h=tuple(p[i]for i in g)
   if h not in G:todo.append(h);G.add(h)
 return G
def build(name):
 G=group(name);pt=set(range(1,128));ps=[];weight=[]
 while pt:
  s=min(pt);O={min(z:=sum(1<<p[i]for i in range(8)if s>>i&1),255^z)for p in G};pt-=O;ps.append(s);weight.append(len(O)*420//qs[s.bit_count()])
 U=set(norm(7,None));orb=[]
 while U:
  c=min(U);O={tuple(c[i]for i in p)for p in G};U-=O;orb.append(sorted(O))
 A=np.array([[sum(sum(v[i]for i in range(7)if s>>i&1)==1 for v in O)for O in orb]for s in ps]+[[len(O)for O in orb]],dtype='int64')
 return A,orb,ps,weight
def go(groupname,jlo,jhi,klim,tm,min_k=0,attempts=100):
 A0,grp,ps,weights=build(groupname);h=len(weights);weights=np.array(weights);jorder=list(range(jlo,jhi+1));print('group',groupname,len(ps),len(grp),flush=True)
 for j in jorder:
  k0=113*j%140
  prior=sorted(R.glob('seven_round_j%03d_k*.json'%j));maxk=min([klim]+[json.loads(x.read_text())['k']-1 for x in prior])
  for k in range(k0 if k0 else 140,maxk+1,140):
   if k<min_k:continue
   m=(k*363+j)//140;assert m*140-k*363==j;cols=[i for i,O in enumerate(grp)if len(O)<=m];A=A0[:,cols];ors=[grp[i]for i in cols];budget=3*j;opt=[i for i,w in enumerate(weights)if w<=budget];E=np.zeros(h,dtype='int64');V=[]
   def rec(z,r):
    if z==len(opt):
     if r==0:V.append(E.copy())
     return
    i=opt[z]
    for l in range(r//weights[i]+1):E[i]=l;rec(z+1,r-l*weights[i])
    E[i]=0
   rec(0,budget)
   # Raw integral congruence annihilator of A modulo each small prime, for all eligible targets at once.
   pos=[];test=np.ones(h+1,dtype='int64')
   for p in [2,3,5,7]:
    # left(A,b) returns only b-nonzero forms, hence get full left kill via applying to each coordinate.
    vv={tuple(v)for i in range(h+1)for v in left(A,np.eye(h+1,dtype='int64')[i],p)}
    if vv:pos.append((p,np.array(list(vv),dtype='int64')))
   poss=[]
   for e in V:
    y=np.array([k+z for z in e]+[m],dtype='int64')
    if any(np.any(L@y%p)for p,L in pos):continue
    try:
     for p,v in [(2,8),(3,9)]:solve_mod(A%v,y%v,p,v)
    except AssertionError:continue
    poss.append(y)
   rng=random.Random(1+j+k);rng.shuffle(poss);ok=False
   import os
   if os.getenv("SEVEN_SCAN"):
    print("screen",groupname,k,j,len(poss),flush=True);continue
   for y in poss[:attempts]:
    z=milp(np.array([sum(sum(v<0 for v in c)for c in O)for O in ors],dtype='float'),integrality=np.ones(len(ors)),bounds=Bounds(0,[m//len(O)for O in ors]),constraints=LinearConstraint(A,y,y),options={'time_limit':tm,'mip_rel_gap':1,'threads':1,'random_seed':41,'presolve':True})
    if z.x is None:continue
    x=np.rint(z.x).astype('int64');assert np.array_equal(A@x,y)and min(x)>=0
    C={c:int(b) for O,b in zip(ors,x)if b for c in O};assert sum(C.values())==m
    yall=[sum(b for c,b in C.items()if sum(c[i]for i in range(7)if s>>i&1)==1)for s in range(1,128)]
    assert min(yall)>=k;out=dict(n=7,k=k,m=m,j=j,group=groupname,planes=[dict(normal=c[:7],mult=b)for c,b in sorted(C.items())]);(R/('seven_round_j%03d_k%04d.json'%(j,k))).write_text(json.dumps(out,separators=(',',':'))+'\n');print('OK',j,k,m,groupname,flush=True);ok=True;break
   if ok:break
if __name__=='__main__':go(sys.argv[1],*map(int,sys.argv[2:]))
