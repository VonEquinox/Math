"""Dominated rank-one labels via compressed integer and fractional log_phi potentials.
Hope: raw refined pair-only upper certificate replaced/strengthened by arbitrarily long alternating path constraints.
All transformations preserve feasibility for genuine real NMF; proof in LOGRANK.md.
"""
from positive_orbits import *
import shutil

def encode_log(base,out,S,k,fields,flags='strict',control=None):
 n,m=len(S),len(S[0]);P=[(i,j)for i,r in enumerate(S)for j,v in enumerate(r)if v!=O];T={};num=(m+n)*k
 for e in P:
  num+=k
  for l in range(k):num+=1;T[e,l]=num
 with open(base,'rb')as f:oldn,oldc=map(int,f.readline().split()[2:]);assert oldn>=num
 nv=oldn;c=0;tmp=out+'.extra';fd=open(tmp,'wb')
 def new():
  nonlocal nv;nv+=1;return nv
 def add(*u):
  nonlocal c;c+=1;fd.write((' '.join(map(str,u))+' 0\n').encode())
 def AND(a,b):
  w=new();add(-a,-b,w);add(-w,a);add(-w,b);return w
 def XOR(a,b):
  w=new();add(-a,-b,-w);add(a,b,-w);add(-a,b,w);add(a,-b,w);return w
 zfalse=new();add(-zfalse);ztrue=-zfalse
 def shift(a,t):
  if not t:return a
  v=list(a);ii=0 if abs(t)==1 else 1;carry=ztrue
  for i in range(ii,len(a)):
   v[i]=XOR(a[i],carry);carry=AND(a[i] if t>0 else -a[i],carry)
  return v
 def lt(a,b): # least significant first
  q=zfalse
  for x,y in zip(a,b):
   h=new();add(x,-y,h);add(-x,y,-h);add(x,y,-q,h);add(x,y,q,-h);add(-x,-y,-q,h);add(-x,-y,q,-h);q=h
  return q
 full={};rF={};cF={}
 for l in range(k):
  re=[[new()for _ in range(8)]for i in range(n)];ce=[[new()for _ in range(8)]for j in range(m)];rf=[[new()for _ in range(6)]for i in range(n)];cf=[[new()for _ in range(6)]for j in range(m)]
  if control is not None:
   for bits,nums in [(re,control[l][0]),(ce,control[l][1]),(rf,control[l][2]),(cf,control[l][3])]:
    for bb,number in zip(bits,nums):
     for bit,literal in enumerate(bb):add(literal if (number>>bit)&1 else -literal)
  for yy in ce:add(*yy[1:]);add(*[-v for v in yy[1:]]); # exp between 2 and 253 => can shift by ±2 without wrap
  vb={(j,a):cf[j]+shift(ce[j],a)for j in range(m)for a in (-2,-1,0,1,2)};vr=[rf[i]+re[i]for i in range(n)];
  for i in range(n):rF[i,l]=new()
  for j in range(m):cF[j,l]=new()
  for i,j in P:
   lo,hi=fields[i][j];t=T[(i,j),l];add(-t,rF[i,l]);add(-t,cF[j,l]);x=vr[i]
   if lo==hi:
    sh=vb[j,lo];gt=lt(sh,x);add(-gt);sg=lt(x,sh);add(-t,-sg);full[i,j,l]=-sg
   else:
    # s lies strictly between phi^lo and phi^hi; all u_i/v_j below phi^hi, private implies strictly above phi^lo
    add(lt(x,vb[j,hi]));add(-t,lt(vb[j,lo],x))
 for (i,j,l),f in full.items():
  add(-f,rF[i,l]);add(-f,cF[j,l]);
  for a in range(k):
   if a!=l:add(-f,-rF[i,a],-cF[j,a]);
 fd.close()
 with open(base,'rb')as b,open(out,'wb')as w,open(tmp,'rb')as f:
  b.readline();w.write(f'p cnf {nv} {oldc+c}\n'.encode());shutil.copyfileobj(b,w);shutil.copyfileobj(f,w)
 Path(tmp).unlink();print('log bounds CNF: new vars',nv-oldn,'new clauses',c,'total',nv,oldc+c,flush=True)

def levels(slacks):
 # normalization is required; all signs and comparisons exact in Q(phi)
 V=[(2,-1),(-1,1),(1,0),(3,-1),(0,1),(2,0)];g=[(-2,-2),(-1,-1),(0,0),(0,1),(1,1),(1,2)];return [[g[V.index(x)] if x!=O else None for x in row]for row in slacks]
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('base');p.add_argument('out');p.add_argument('--remove',action='store_true');args=p.parse_args();S=load(False);ss=[[div(x,F[f][1]) for x in row]for row,f in zip(S,fs)];
 if args.remove:S=[r[2:]for r in S];ss=[r[2:]for r in ss]
 encode_log(args.base,args.out,S,10 if args.remove else 11,levels(ss))
