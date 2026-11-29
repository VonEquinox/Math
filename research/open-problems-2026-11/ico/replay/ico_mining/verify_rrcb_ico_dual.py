"""Exact integer dual verification. No numerical optimizer or SAT solver."""
from construct_ico import build, O, mul, sub, sign
from pathlib import Path
import json, sys
here=Path(__file__).parent

def verify(p):
 data=json.loads(p.read_text())
 a,b=data['fold_masks']; d=data['fold_cost']; k=data['budget']
 assert k==11-d and 0<=a<1<<32 and 0<=b<1<<30
 fs=build()[1]; whole=[r[2] for r in fs.values()]
 S=[[whole[i][j] for j in range(30) if b>>j&1] for i in range(32) if a>>i&1]
 n,m=len(S),len(S[0]); assert list((n,m))==data['shape']
 fmask=[sum(1<<j for j,t in enumerate(row) if t!=O) for row in S]
 colsets={(1<<m)-1}
 for row in fmask:
  colsets|={old&row for old in colsets}
 clauses=[];rhs=0
 for raw in data['clauses']:
  w,*p=raw; assert type(w)==int and w>0
  demand=len(p)//2; assert demand in (1,2) and 2*demand==len(p)
  i,j=p[:2]; assert 0<=i<n and 0<=j<m and sign(S[i][j])>0
  if demand==2:
   f,g=p[2:]; assert 0<=f<n and 0<=g<m and f!=i and g!=j
   assert sign(S[f][g])>0 and sign(sub(mul(S[i][j],S[f][g]),mul(S[i][g],S[f][j])))>0
  clauses.append((w,tuple(p)))
  rhs+=demand*w
 lmax=0;counter=0
 for B in colsets:
  if not B:continue
  A=sum(1<<i for i,t in enumerate(fmask) if B&t==B)
  if not A:continue
  counter+=1
  load=0
  for w,p in clauses:
   owns=lambda i,j:((A>>i)&(B>>j)&1)==1
   if owns(*p[:2]) or (len(p)==4 and owns(*p[2:])): load+=w
  lmax=max(lmax,load)
 assert counter==data['rect_count']
 assert lmax==data['max_load'] and rhs==data['demand_sum']
 assert rhs>k*lmax
 print(f'PASS: state cost {d}, shape {n}x{m}, {counter} rectangles, {len(clauses)} clauses, {rhs} > {k} * {lmax}')
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions must remain enabled')
 for v in sys.argv[1:]:verify(Path(v))
