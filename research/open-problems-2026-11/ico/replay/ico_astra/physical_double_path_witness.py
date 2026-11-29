"""Find/audit two disjoint-interior private five-edge paths in the actual 32x30 slack. No property asserted of *every* width-eleven support. A true specific support obstruction on a five-by-five restriction whose isolated paths and pair-only quotas agree, but whose two exact forced contributions jointly exceed one target cell."""
from audit_monomial_partial import S,O,sub,mul,div,add,sign,Q
from pathlib import Path
from itertools import combinations
from collections import Counter
import random,json,sys
h=Path(__file__).resolve().parent;E=(1,0);fl=lambda a:a[0]+1.6180339887498948*a[1];W=[[fl(v)for v in row]for row in S]
def assess(H,X):
 i,j=H;a,b,c,d=X;P=[(i,c),(a,c),(a,d),(b,d),(b,j)];r=[i,a,b];s=[c,d,j]
 if any(S[u][v]==O for u in r for v in s):return
 U=[E,div(S[a][c],S[i][c]),None];U[2]=div(mul(U[1],S[b][d]),S[a][d]);V=[S[i][c],div(S[a][d],U[1]),div(S[b][j],U[2])]
 if any(sign(sub(mul(p,q),S[u][v]))>0 for p,u in zip(U,r)for q,v in zip(V,s)):return
 vals={(u,v):mul(p,q)for p,u in zip(U,r)for q,v in zip(V,s)};assert all(vals[u,v]==S[u][v]for u,v in P)
 T=div(vals[i,j],S[i][j]);B=div(mul(S[i][c],S[b][j]),mul(S[b][c],S[i][j]));assert sign(sub(T,B))>=0 and sign(sub(T,E))<=0
 return P,T,B,vals
def verify(H,A,B):
 x=assess(H,A);y=assess(H,B);assert x and y and set(A[:2]).isdisjoint(B[:2])and set(A[2:]).isdisjoint(B[2:]);px,tx,qx,vx=x;py,ty,qy,vy=y
 assert set(vx)&set(vy)=={H}and sign(sub(add(tx,ty),E))>0 and sign(sub(add(qx,qy),E))<=0 and sign(sub(E,tx))>0 and sign(sub(E,ty))>0
 for rows in [px,py]:
  for (a,b),(c,d)in combinations(rows,2):assert sign(sub(mul(S[a][b],S[c][d]),mul(S[a][d],S[c][b])))<=0
 print('PASS physical target',H,'two true private paths',px,py,'each full 3x3 forced block within actual slack; paths overlap ONLY at target. Pair-only strongest cross lower shares',qx,qy,'sum',add(qx,qy),'<=1; exact alternating-path shares',tx,ty,'sum',add(tx,ty),'>1; each strictly subunit.',flush=True)
 return {'target':H,'internal':[A,B],'paths':[px,py],'pair':[[str(w)for w in z]for z in(qx,qy)],'forced':[[str(w)for w in z]for z in(tx,ty)]}
def find():
 rd=random.Random(1157005);ps=[(i,j)for i,r in enumerate(S)for j,v in enumerate(r)if v!=O];rd.shuffle(ps)
 for i,j in ps:
  old=[]
  for z in range(140000):
   aa=rd.sample(range(32),2);bb=rd.sample(range(30),2)
   if i in aa or j in bb:continue
   a,b=aa;c,d=bb;r=[i,a,b];s=[c,d,j]
   if any(not W[u][v]for u in r for v in s):continue
   U=[1.,W[a][c]/W[i][c],W[a][c]*W[b][d]/(W[i][c]*W[a][d])];V=[W[i][c],W[a][d]/U[1],W[b][j]/U[2]]
   if any(p*q>W[u][v]+1.e-9 for p,u in zip(U,r)for q,v in zip(V,s)):continue
   tq=V[2]/W[i][j];bq=W[i][c]*W[b][j]/(W[b][c]*W[i][j]);X=(a,b,c,d)
   if tq>=1-1.e-8 or tq<0.19 or bq>.82:continue
   for xt,xb,Y in old:
    if xt+tq<=1+1.e-9 or xb+bq>1+1.e-9 or set(Y[:2])&set(aa)or set(Y[2:])&set(bb):continue
    obj=verify((i,j),Y,X);(h/'physical_double_path_witness.json').write_text(json.dumps(obj,separators=(',',':'))+'\n');return
   old.append((tq,bq,X))
 raise SystemExit('no selected witness')
if __name__=='__main__':
 f=h/'physical_double_path_witness.json'
 if f.exists()and '--find'not in sys.argv:
  x=json.loads(f.read_text());assert x==json.loads(json.dumps(verify(tuple(x['target']),*x['internal'])))
 else:find()
