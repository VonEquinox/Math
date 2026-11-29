"""For any p<=7 on 28 actual native contacts, one row hits at least four stars. After projecting a suitable nonphysical exact four-star span kernel, enumerate its real rank1/2/3 slopes. Two independent coordinate rings for the 1D and 2D height fans. Outputs only upward-closed pairs on planes (consecutive true atoms may merge on fan walls)."""
from three_source_large_anchor_slopes import *
from three_source_pencil_endpoints import evaluate
from original_balanced_real import sub,mul,sumq,div
from fractions import Fraction as F
from math import lcm
from functools import lru_cache
from pathlib import Path
import tempfile,subprocess
def generate(D,k):
 A,I,P=data();R=basis(A,P,D);n=len(R[0]);Z,ms,cc=probe(R,I,D);G={};ds=[sumq(mul(A[D[0]][i],R[i][j])for i in range(32))for j in range(4,n)];assert any(t!=O for t in ds)
 for J,B in Z.items():
  if J.bit_count()<k:continue
  f=sorted({f for j in range(30)if J>>j&1 for f in I[j]});X=[R[i]for i in f];rk=len(ref(X)[0]);assert rk==len(B),(J,rk,len(B))
  V=ker(X);assert all(any(x!=O for x in a[4:])for a in V);p,r=ref([v[4:]for v in V]);assert len(p)==len(V)
  if all(sumq(mul(x,y)for x,y in zip(v[4:],ds))==O for v in V):continue
  K=tuple(tuple(a)for a in r[:len(p)]);G[K]=G.get(K,[])+[J]
 print('PASS total large true exact row codimension slope dimensions',Counter(map(len,G)),flush=True);return R,I,P,G
def main(D=(0,1),k=4):
 from three_source_pencil_endpoints import en
 R,I,P,G=generate(D,k);S=prep(30)[0];Y=[j for j in range(30)if j not in D];GS=[];K3=[b for b in G if len(b)==3];assert all(1<=len(b)<=3 for b in G);F3=[]
 for j in Y:
  T=[]
  for t in range(4,8):
   z=[O]*4;pv,rr=ref([P[i]+[R[i][t]]for i in I[j]]);assert len(pv)==3 and 4 not in pv
   for l,i in enumerate(pv):z[i]=rr[l][4]
   T.append([div(sub(R[i][t],sumq(mul(x,y)for x,y in zip(z,P[i]))),S[i][j])if i not in I[j]else O for i in range(32)])
  GS.append(T)
 with tempfile.TemporaryDirectory()as tmp:
  m=Path(tmp);q=m/'q';p=m/'p'
  subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',h/'three_source_pencil_endpoints.cpp','-o',p],check=True);subprocess.run(['g++','-O3','-std=c++20','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',h/'nearfull_grid_extremal_planes.cpp','-o',q],check=True)
  Ds=[str(len(Y))]
  for j,T in zip(Y,GS):Ds.extend([str(j),str(sum(1<<i for i in I[j])),*(en(g[i])for i in range(32)if i not in I[j]for g in T)])
  K12=[b for b in G if len(b)<3];Ds.append(str(len(K12)));[Ds.extend([str(len(b)),*(en(z)for r in b for z in r)])for b in K12];chk=subprocess.run([p],text=True,capture_output=True,input=' '.join(Ds),check=True);print(chk.stdout.strip().splitlines()[-1],flush=True)
  ds=[str(len(K3))]
  for K in K3:
   ds.append(str(len(Y)))
   for j,T in zip(Y,GS):
    dic={}
    for i in range(32):
     if i in I[j]:continue
     a=tuple(sumq(mul(v,c[i])for v,c in zip(b,T))for b in K);dic[a]=dic.get(a,0)|(1<<i)
    den=lcm(*(v.denominator for a in dic for z in a for v in z));ds.extend([str(sum(1<<i for i in I[j])),str(len(dic))])
    for a,mask in dic.items():ds.extend([str(mask),*(str(int(v*den))for z in a for v in z)])
  arr=subprocess.run([q],text=True,input=' '.join(ds),check=True)
if __name__=='__main__':main(tuple(map(int,sys.argv[2:]))if len(sys.argv)>2 else(0,1),int(sys.argv[1])if len(sys.argv)>1 else 4)
