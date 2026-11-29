from polar_dd_audit import S,here
from refined_cnf import mul,sub,sign,O
import json,sys
def run(D,out):
 name='_'.join(map(str,D))or'full';X=json.loads((here/f'polar_value_table_{name}.json').read_text());E=[(i,j)for i,r in enumerate(S)for j,x in enumerate(r)if x!=O];Y=X['rectangles'];d=X['demand'];th=max(sum(v for j,v in p)for r,c,p in Y);q=sum(d)-10*th;keep=[v for v in Y if sum(h for j,h in v[2])>=q];Y=keep
 with open(out,'w')as f:
  print(len(E),len(Y),*d,file=f)
  for t,(i,j)in enumerate(E):
   a=[b for b,(g,h)in enumerate(E[:t])if i!=g and j!=h and S[i][h]!=O and S[g][j]!=O and sign(sub(mul(S[i][j],S[g][h]),mul(S[i][h],S[g][j])))>0];print(len(a),*a,file=f)
  for r,c,z in Y:
   p=dict(z);A=[t for t,(i,j)in enumerate(E)if r>>i&c>>j&1];print(len(A),*A,*(p.get(j,0)for j in range(32)),file=f)
  from positive_orbits import G
  from polar_line_residual import physical
  import collections
  case=json.loads((here/f'polar_value_exact_{name}.json').read_text());W=case['w'];group=[g for g in G if {g[j]for j in physical(D)}==set(physical(D))];todo=set(E);charge={};t=0
  while todo:
   i,j=min(todo);O0={(g[32+i],g[j])for g in group};assert O0<=todo;todo-=O0
   for e in O0:charge[e]=W[t]
   t+=1
  assert t==len(W)and [sum(p for (f,h),p in charge.items()if h==j)for j in range(32)]==d
  print(*(charge[e]for e in E),file=f);print(*(j for i,j in E),file=f)
 print('polar numerical collective quotas',D,'demand',sum(d),'max',th,'per-face necessary minimum',q,'individual viable',len(keep),'of',len(X['rectangles']),flush=True)
if __name__=='__main__':run(list(map(int,sys.argv[2:])),sys.argv[1])
