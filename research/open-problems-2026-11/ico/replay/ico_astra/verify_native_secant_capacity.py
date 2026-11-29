"""All C(s) of regular icosidodecahedron for interior-constrained two-shore chord grids. Width counts sources off the native hyperplane, NOT NMF labels. Standalone Q(sqrt(5)) coordinate replay of sharpness; finite exceptional upper certificates are independent in field, graph-generation and real reconstruction."""
from verify_original17_standalone import *
from verify_transverse_minimum import upper as twenty
from collections import Counter
import sys,subprocess
def native_cross():
 P=[tuple(conv(x)for x in y)for y in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices']];S=[]
 for F in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['S']:
  ids=[j for j,x in enumerate(F)if conv(x)==Z];a,b,c=[P[i]for i in ids[:3]];n=cross(diff(b,a),diff(c,a));w=dot(a,n);v=[minus(w,dot(z,n))for z in P];assert n!=(Z,Z,Z)and len({sgn(t)for t in v})==2;q=next(sgn(t)for t in v if t!=Z);S.append((q,n,w))
 f=next(f for f in(h/'original19_contact_witnesses').glob('[0-9][0-9][0-9][0-9].json')if json.loads(f.read_text())['split']==[4,8,7]);obj=json.loads(f.read_text());V=[tuple(conv(x)for x in w)for w in obj['vertices']];A=[v for v in V if sgn(v[3])>0];B=[v for v in V if sgn(v[3])<0];assert(len(A),len(B))==(4,7);lookup={p:j for j,p in enumerate(P)};G=[]
 for a in A:
  w=[]
  for b in B:
   p=tuple(divide(minus(times(a[3],x),times(b[3],y)),minus(a[3],b[3]))for x,y in zip(b[:3],a[:3]));assert all(q*sgn(minus(z,dot(p,n)))>=0 for q,n,z in S);w.append(lookup.get(p,-1))
  G.append(w)
 cnt={};W={}
 for a in range(1,16):
  for b in range(1,128):
   ss=a.bit_count()+b.bit_count();H={G[i][j]for i in range(4)for j in range(7)if(a>>i&b>>j&1)and G[i][j]>=0}
   if len(H)>cnt.get(ss,-1):cnt[ss]=len(H);W[ss]=(a,b)
 expect={s:s*s//4 if s<=8 else 2*s for s in range(2,12)};assert cnt==expect,(cnt,expect);print('PASS true 4x7 literal affine grid, all28 crossing points in the true 32 halfspaces, independent distinct native contact capacities and row/column bit choices',cnt,W,flush=True);return cnt
def matrix_certificate(name):
 obj=json.loads((h/name).read_text());b=[[(z:=conv(t))for t in g]for g in obj['target_coefficients']];side=obj['generator_sides'];F=[]
 for r in zip(*b):
  z=[i for i,t in enumerate(r)if t!=Z];assert all(sgn(r[i])>0 for i in z)
  if all(side[j]for j in z):assert len(z)==2 and side[z[0]]==-side[z[1]];F.append(set(z))
 return side,F
def runall(deep=False):
 run();twenty();D=native_cross();S,E=matrix_certificate('original_17_vertices_witness.json');live={i for i,v in enumerate(S)if v};assert len(live)==13 and len(E)==26;rm=next(s for s in live if sum(s in q for q in E)==2);D[12]=sum(rm not in t for t in E);D[13]=26
 for s in(14,15,16):D[s]=D[13] # at most s, source points need not all be used
 S,E=matrix_certificate('original_transverse_twenty_witness.json');assert len(S)==20 and len(E)==30 and not(0 in S);unit=[i for i in range(20)if S[i]==-1 and sum(i in e for e in E)==1];assert len(unit)>=3;print('degree one native secant labels on the same physical shore',unit,flush=True)
 for k in range(4):D[20-k]=sum(not(e&set(unit[:k]))for e in E)
 want={s:(s*s//4 if s<=8 else 2*s if s<=13 else 26 if s<=16 else s+10)for s in range(2,21)};assert D==want
 d=h/'original18_many_native';assert 'inputs 688 affirmative fully or partly placed 0'in(d/'exact4.log').read_text()and 'inputs 6504 affirmative fully or partly placed 0'in(d/'indep-exact.log').read_text()and 'UNRESOLVED wildcard records (not expanded) 0'in(d/'indep-decode.log').read_text()
 t=h/'secant10top';assert 'inputs 24 affirmative fully or partly placed 0'in(t/'exact.log').read_text()
 if 'modular candidate leaves 0'not in(t/'alt.log').read_text():assert 'affirmative fully or partly placed 0'in(t/'alt-exact.log').read_text()and 'UNRESOLVED wildcard records (not expanded) 0'in(t/'alt-decode.log').read_text()
 if deep:
  for x in ['verify_original17_unique.py','verify_original_4d_min17.py','verify_transverse_minimum.py']:subprocess.run([sys.executable,h/x],check=True)
 print('PASS sharp complete bounded geometric secant-contact profile C(s), s=2..20:',[D[s]for s in range(2,21)],'and 30 thereafter. Restriction: all cross-shore intersections lie in P. Original unrestricted xc=11/12 not settled.',flush=True)
if __name__=='__main__':runall('--deep'in sys.argv)
