"""Exact integer layer certificates under the hypothesis all off-A half masks are a single B. No LP in verify mode."""
import subprocess,sys,json,itertools,math
from pathlib import Path
D=Path(__file__).resolve().parent
def mat(s,b,i,cmd):
 ns=(11-s-b+i,s-i,b-i,i);rows=subprocess.check_output([cmd,*map(str,ns)],text=True).splitlines();T=int(rows[0]);H=sorted([list(map(int,z.split()))for z in rows[1:T+1]])
 assert sum(x[1]for x in H)==512
 C=[list(map(int,z.split()))for z in rows[T+1:]];U=[(nB+nAB)%2 for _,__,n0,nA,nB,nAB in H]
 DD=[4*sz*(4-(0 if u else 3))for (_,sz,*_),u in zip(H,U)]+[256*(16-9),256*16]
 CC=[[4*k for k in v[:T]]+[4*sum(x for x,u1 in zip(v[:T],U)if u1==u)for u in (0,1)]for v in C];cost=[v[T:T+4]for v in C]
 return DD,CC,cost
def search(DD,C,cost):
 import numpy as np
 from scipy.optimize import linprog
 h=len(DD);A=np.c_[np.array(C),-np.ones(len(C)),-np.array(cost)]
 rr=linprog([-x for x in DD]+[8,2,1,1,1],A_ub=A,b_ub=np.zeros(len(A)),A_eq=[[1]*h+[0]*5],b_eq=[1],bounds=[(0,None)]*h+[(None,None)]+[(0,None)]*4,method='highs')
 if rr.fun>=-1e-7:return None
 from fractions import Fraction
 y=[Fraction(float(v)).limit_denominator(100000)for v in list(rr.x[:h])+list(rr.x[h+1:])];LC=math.lcm(*(u.denominator for u in y));wi=[int(k*LC)for k in y]
 if check(wi,DD,C,cost)<=0:wi=[round(float(t)*10**9)for t in list(rr.x[:h])+list(rr.x[h+1:])]
 assert check(wi,DD,C,cost)>0;return wi
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def check(w,DD,C,cost):
 n=len(DD);assert len(w)==n+4 and min(w)>=0
 y,z=w[:n],w[n:];M=max(dot(y,c)-dot(z,co)for c,co in zip(C,cost));return dot(y,DD)-8*M-dot(z,[2,1,1,1])
def main():
 proof=D/'ten_common_unmixed_witnesses.json';cmd=sys.argv[1];fresh=len(sys.argv)>2;bag={}if fresh else json.loads(proof.read_text())
 for s in (4,6):
  left=[]
  for b in (4,6,8,10):
   for i in range(max(0,s+b-11),min(s,b)+1):
    if not s+b-2*i:continue
    key=f'{s},{b},{i}';dd,cc,u=mat(s,b,i,cmd)
    if fresh:
     w=search(dd,cc,u)
     if w:bag[key]=w
    if key in bag:assert check(bag[key],dd,cc,u)>0
    else:left.append((b,i))
  print(s,'no certificate',(left),flush=True)
  assert left==([(4,1),(4,2),(4,3),(6,4)] if s==4 else [(4,4)])
 if fresh:proof.write_text(json.dumps(bag,separators=(',',':'))+'\n')
 print('PASS',len(bag),'verified nonnegative rational obstructions')
if __name__=='__main__': main()
