"""Transfer the exact pinned 2×2 source-shape positivity into all 30 true
columns, including the 19 exterior nonfault columns. Conservatively leave
free physical row entries unmarked and replace unknown long-circuit values
by the union of every eligible true calibrated ray type."""
from t10_44_actual_residual import *
from native_graph_disconnected_k2_types import getray
from native_global_balance_joint_exact import S as SS,Gp,X,perm
from refined_cnf import load
from collections import Counter
from functools import lru_cache
M=(1<<32)-1
Y,J=getray(0);ID=[i for i,j in enumerate(J)if j]
R=[sum(1<<p for p,t in enumerate(Y[i])if t)for i in ID];assert len(R)==12
MINV={q:0 for q in range(4096)}
for m in range(1,4096):
 b=m&-m;MINV[m]=MINV[m^b]|R[b.bit_length()-1]
C=load(False)
SZ=[sum(1<<i for i,r in enumerate(C)if r[j]==O)for j in range(30)]
# Exact primitive support of any known usable calibrated ray from its
# physical zero rows; its allowed column's four extreme rays are independent.
def types(v):
 m=sum(1<<i for i,x in enumerate(v)if x!=O);ct=[s for j,s in enumerate(SS)if not m&SZ[j]]
 if not ct:return 0
 has=[i for i in range(1,4096)if all(i&t==i for t in ct)and MINV[i]==m]
 assert len(has)==1,(m,has)
 return has[0]
q0=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())[-1]['q'];qss=set()
for _,g1 in Gp:
 for s in [-1,1]:
  q=[0]*12
  for i in range(12):q[g1[i]]=s*q0[i]
  qss.add(tuple(q))
assert len(qss)==30
def sigok(q,m):
 s={q[i]for i in range(12)if m>>i&1}
 return not s or s=={0}or{-1,1}<=s
@lru_cache(None)
def recipe(E,V,b,fs,for1,pack):
 X=[V[k]for k in fs if k!=b];j,=sc(for1)
 k,x=pack[0];assert x in [15,23]
 W=[*X,V[E[j][int(x==23)]]]
 K=ker(list(zip(*(negv(v)if i==3 or i==k else v for i,v in enumerate(W)))));assert len(K)==1
 q=K[0]
 if sign(q[0])<0:q=negv(q)
 assert all(sign(q0)>0 for q0 in q)
 L=[scaled(A,b)for A,b in zip(W,q)]
 off=[i for i in range(3)if i!=k];hh=[L[3],L[off[0]],L[off[1]],L[k]]
 m=[0]*4
 for i,(a,b,c,d)in enumerate(zip(*hh)):
  k0=sub(a,c);lo=k0 if sign(k0)>0 else O
  hi=a if sign(sub(a,b))<0 else b
  assert sign(sub(hi,lo))>=0
  # May be positive on free rows when its lower bound >0. Four actual
  # individual raw values are w,c-a+w,a-w,b-w.
  lower=[lo,sub(c,sub(a,lo)),sub(a,hi),sub(b,hi)]
  assert all(sign(z)>=0 for z in lower)
  for t,x in enumerate(lower):
   if sign(x)>0:m[t]|=1<<i
 return tuple(types(v)for v in W),tuple(m)
cols=[]
for j,Sj in enumerate(SS):cols.append([(h,MINV[h])for h in range(1,4096)if h&Sj==h])
def main():
 C0=Counter();left=[]
 for ig,b,d,e,j,F0,F1,Z in json.loads((P/'t10_44_physical_residual_cases.json').read_text()):
  E0=tuple(map(tuple,g[ig][0]));V=D[E0,tuple(Z)]
  qcal=types(V[b]);assert qcal
  for f,D0,k in F0:
   t0,L0=recipe(E0,V,b,tuple(f),d^D0,tuple(map(tuple,k)))
   for h,D1,p in F1:
    t1,L1=recipe(E0,V,b,tuple(h),e^D1,tuple(map(tuple,p)))
    Kset={q for q in qss if all(sigok(q,m)for m in set(t0+t1+(qcal,)))}
    if not Kset:C0['reject all signatures']+=1
    else:
     for q in Kset:
      L=tuple(t0+t1+(qcal,));good=False
      for k0 in [0,1]:
       masks=[a|v for i,a in enumerate(L0)for j0,v in enumerate(L1)if ((i>=2)^(j0>=2))==k0]
       for j0,Sj in enumerate(SS):
        if (d|e|(1<<j))>>j0&1:continue
        z=0
        for m in L:
         if m&Sj==m:z|=m
        # The third-group pair height lies on native j's line, same slope.
        # Overapproximate by taking both canonical endpoint shapes and the
        # single S_j, even though only one can be present.
        for m in [SS[j],*(types(V[x])for x in E0[j])]:
         if m&Sj==m:z|=m
        for t,raw in cols[j0]:
         if t&z==t or not sigok(q,t):continue
         if any(x&raw==x for x in masks):z|=t
        if z!=Sj:break
       else:good=True;left.append((ig,b,d,e,j,q,k0));continue
       C0['unfilled actual exterior primitive']+=1
      if good:C0['passes at least one oriented parity']+=1
 print('actual all-column coverage through true grid backgrounds:',dict(C0),'open marked states',len(left),flush=True)
 (P/'t10_44_exterior_coverage_open.json').write_text(json.dumps(left,separators=(',',':'))+'\n')
if __name__=='__main__':main()
