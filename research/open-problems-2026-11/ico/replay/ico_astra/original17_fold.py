"""Exhibit literal rank-one reflection terms on the concrete 4D seventeen-vertex witness; no symmetry is required of another optimal intermediate or original lift. Fold submatrices algebraically; exact leaf cone / finite partition bounds."""
from gamma_fast_verify import G,here as h
from ten_seven_three_pair_box import F,mul,div,sign,add,sub,neg,O,U,ref
from gale_full_vertex_space import ker
from itertools import combinations
import json,sys
def canon(x):
 q=next((a for a in x if a!=O),None);return tuple(div(a,q)for a in x)if q else tuple(x)
def go():
 V=[[tuple(map(F,x))for x in t]for t in json.loads((h/'original_17_vertices_witness.json').read_text())['source_columns']];W={canon(v):i for i,v in enumerate(V)};ss=[tuple(map(sum,zip(*v)))for v in V];V=[[div(x,q)for x in v]for v,q in zip(V,ss)];B=list(map(list,zip(*V)));P=[]
 for g in G:
  p=tuple(g[:32]);b=[sum(1<<i for i,v in enumerate(x)if v!=O)for x in V];lookup={v:i for i,v in enumerate(b)};M=[]
  for z in b:
   u=sum(1<<p[i]for i in range(32)if z>>i&1)
   if u not in lookup:break
   M.append(lookup[u])
  if len(M)!=17 or all(j==k for j,k in enumerate(M)):continue
  q=tuple(M);assert all(B[p[i]][q[j]]==B[i][j]for i in range(32)for j in range(17))
  D0=[[sub(x,y)for x,y in zip(aa,B[p[i]])]for i,aa in enumerate(B)]
  if len(ref(D0)[0])==1:P.append((p,q))
 assert len(P)==3
 def compress(C):
  ix=[next(i for i,t in enumerate(C)if canon(t)==v)for v in sorted(set(canon(t)for t in C))if any(z!=O for z in v)];r0=[C[i]for i in ix];M=list(zip(*r0));jx=[next(i for i,t in enumerate(M)if canon(t)==v)for v in sorted(set(canon(t)for t in M))if any(z!=O for z in v)];return ix,jx,[[C[i][j]for j in jx]for i in ix]
 def conic(q,V):
  for n in range(1,min(len(V),5)+1):
   for t in combinations(range(len(V)),n):
    rr=[[V[j][i]for j in t]+[u]for i,u in enumerate(q)];p,red=ref(rr)
    if p==list(range(n)):
     x=[r[-1]for r in red[:n]]
     if all(sign(v)>=0 for v in x):return t,x
  return None
 def eval(C,c,seq,extra):
  ii,jj,rr=compress(C);best=min(len(ii),len(jj));ds=[];che=0
  for typ,mm in enumerate((rr,list(zip(*rr)))):
   stay=list(range(len(mm)));rem=[]
   for j in list(stay):
    oth=[k for k in stay if j!=k];v=conic(mm[j],[mm[t]for t in oth]); 
    if v:rem.append((j,[(oth[k],s)for k,s in zip(*v)]));stay.remove(j)
   best=min(best,len(stay));ds.append((typ,stay,rem))
  if len(seq)>=2:
   print('fold seq',seq,'cost',c,'rows/cols',len(ii),len(jj),'extreme costs',[(s,len(x))for s,x,d in ds],'simplest total',c+best,flush=True)
  if len(seq)==3:
   k=''.join(map(str,seq));out={'r':ii,'c':jj,'matrix':[[[str(a),str(b)]for a,b in r]for r in rr]}
   (h/f'original17_small_fold_{k}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
  return best+c
 def rec(C,seq,left,ex):
  v=eval(C,len(ex),seq,ex)if len(seq)>=2 else 17;mi=v
  for t in left:
   p,q=P[t];D=[[sub(x,y)for x,y in zip(a,C[p[i]])]for i,a in enumerate(C)];assert all(C[i][j]==C[p[i]][q[j]]for i in range(32)for j in range(17));i,j=next((i,j)for i in range(32)for j in range(17)if D[i][j]!=O);a=[r[j]for r in D];b=[div(x,D[i][j])for x in D[i]];assert all(D[i][j]==mul(s,t0)for i,s in enumerate(a)for j,t0 in enumerate(b));E=[([x if sign(x)>0 else O for x in a],[x if sign(x)>0 else O for x in b]),([neg(x)if sign(x)<0 else O for x in a],[neg(x)if sign(x)<0 else O for x in b])]
   R=[[sub(sub(C[i][j],mul(E[0][0][i],E[0][1][j])),mul(E[1][0][i],E[1][1][j]))for j in range(17)]for i in range(32)];assert min(sign(x)for rr in R for x in rr)>=0;ne=[q for q in E if any(x!=O for x in q[0])and any(x!=O for x in q[1])];u=rec(R,(*seq,t),left-{t},ex+ne);mi=min(mi,u)
  return mi
 print('PASS source literal rank-one fold total certified upper',rec(B,(),set(range(3)),[]),flush=True)
if __name__=='__main__':go()
