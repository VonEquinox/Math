"""Write a twelve-term exact NMF of four-dimensional extremizer's full 32x17 slack, following the three true rank-one physical mirror swaps, then its six nonproportional remainder columns. Also verify the four-dimensional section factors compose to all 960 original entries."""
from gamma_fast_verify import G,here as h,SS
from ten_seven_three_pair_box import F,O,U,mul,div,add,sub,neg,sign,ref
from original17_fold import canon
from functools import reduce
import json
def deterseq():
 obj=json.loads((h/'original_17_vertices_witness.json').read_text());cols=[[tuple(map(F,x))for x in t]for t in obj['source_columns']];targ=[[tuple(map(F,x))for x in t]for t in obj['target_coefficients']];cs=[tuple(map(sum,zip(*v)))for v in cols];V=[[div(x,q)for x in v]for v,q in zip(cols,cs)];B=list(map(list,zip(*V)));Z=[sum(1<<i for i,v in enumerate(x)if v!=O)for x in V];mapz={v:j for j,v in enumerate(Z)};P=[]
 for g in sorted(G):
  p=tuple(g[:32]);q=tuple(mapz.get(sum(1<<p[i]for i in range(32)if z>>i&1),-1)for z in Z)
  if min(q)<0 or all(j==k for j,k in enumerate(q)):continue
  assert all(B[p[i]][q[j]]==B[i][j]for i in range(32)for j in range(17))
  D=[[sub(x,y)for x,y in zip(bb,B[p[i]])]for i,bb in enumerate(B)]
  if len(ref(D)[0])==1:P.append((p,q))
 assert len(P)==3
 print('three literal reflection permutations number of source transpositions',[sum(i!=j for i,j in enumerate(q))//2 for _,q in P],flush=True)
 C=B;E=[];re=[]
 for p,q in P:
  assert all(C[i][j]==C[p[i]][q[j]]for i in range(32)for j in range(17))
  D=[[sub(x,y)for x,y in zip(rr,C[p[i]])]for i,rr in enumerate(C)];i0,j0=next((i,j)for i in range(32)for j in range(17)if D[i][j]!=O);aa=[z[j0]for z in D];bb=[div(x,D[i0][j0])for x in D[i0]];assert all(D[i][j]==mul(x,y)for i,x in enumerate(aa)for j,y in enumerate(bb));xp=lambda q,sg:[(u if sg>0 else neg(u))if sign(u)*sg>0 else O for u in q]
  ee=[(xp(aa,s),xp(bb,s))for s in (1,-1)];assert all(any(v!=O for v in a)and any(u!=O for u in b)for a,b in ee);E.extend(ee);C=[[sub(sub(x,mul(ee[0][0][i],ee[0][1][j])),mul(ee[1][0][i],ee[1][1][j]))for j,x in enumerate(row)]for i,row in enumerate(C)];assert all(sign(v)>=0 for row in C for v in row);re.append([sum(1 for v in set(canon(t)for t in C)if any(x!=O for x in v)),sum(1 for v in set(canon(t)for t in zip(*C))if any(x!=O for x in v))])
 D=list(zip(*C));J=[k for k in sorted(set(canon(v)for v in D))if any(x!=O for x in k)];assert len(J)==6
 for q in J:E.append((q,[next(x for x in z if x!=O)if canon(z)==q else O for z in D]))
 E=[(a,[mul(v,s)for v,s in zip(b,cs)])for a,b in E];U0=list(map(list,zip(*[a for a,b in E])));W=[b for a,b in E];assert len(W)==12
 sm=lambda v:reduce(add,v,O);assert all(sm(mul(x,b[j])for x,b in zip(rr,W))==cols[j][i]for i,rr in enumerate(U0)for j in range(17));K=[[sm(mul(v,tt[j])for v,tt in zip(rr,targ))for j in range(30)] for rr in W];assert all(sm(mul(x,t[j])for x,t in zip(rr,K))==SS[i][j]for i,rr in enumerate(U0)for j in range(30))
 en=lambda A:[[[str(x),str(y)]for x,y in r]for r in A];(h/'original17_exact_xc12_nmf.json').write_text(json.dumps(dict(U= en(U0),V=en(W),original_composed_V=en(K),frobs=P,leaf_shapes=re),separators=(',',':'))+'\n');print('PASS exact 32x12 and 12x17 NMF all544 entries, nonnegative and composition all960 recover the original body; steps (distinct rows, columns ignoring identically zero)',re,flush=True)
if __name__=='__main__':deterseq()
