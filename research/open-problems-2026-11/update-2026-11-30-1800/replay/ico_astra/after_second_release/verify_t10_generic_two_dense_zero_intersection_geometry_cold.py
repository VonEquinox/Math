"""Necessary two saturated polygons for zero dense raw intersection and two
actual singleton classes. All raw K6 support and selected numerical graph IDs."""
from pathlib import Path
import json
R=Path(__file__).resolve().parent
s=(R/'t10_concurrent_large_m3_saturations.py').read_text()
exec(s[:s.index('p=(R/')])
p=(R/'t10_four_singleton_w20_saturated.py').read_text()
g={**globals()};exec(p[p.index('P=set()'):p.index('def canon')],g)
known=g['sets']
F0=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
D=defaultdict(list)
for j,x in enumerate(K):
    D[x].append(j)
assert len(D)==15 and all(len(j)==2 for j in D.values())
def hcan(F,h):
    def rank(E):
        base=[0]*6
        for a in E:
            while a:
                k=a.bit_length()-1
                if base[k]:a^=base[k]
                else:base[k]=a;break
        return sum(x!=0 for x in base)
    A=[K[i]for i in bits(F)]+[h]
    r=rank(A)
    return all(rank(A[:i]+A[i+1:])==r for i in range(len(A)))
G=Counter();out=[]
for E0,Z,Y in F0:
 w=Y[0][-1]
 if w not in (20,22):continue
 E=tuple(mask(e)for e in E0)
 assert all(not E[j]&E[k]for j,k in D.values())
 C4=set()
 for F in combinations(range(30),4):
    D1=Counter(i for j in F for i in bits(E[j]))
    if len(D1)==4 and all(k==2 for k in D1.values()):C4.add((mask(D1),mask(F)))
 for J,F4 in C4:
  K0=Counter(v for j in bits(F4)for v in bits(K[j]))
  assert sorted(K0.values())==[1,1,2,2,2]
  end=mask(j for j,v in K0.items()if v==1)
  assert hcan(F4,end)
  L0,L1=D[end];small=(1<<L0)|(1<<L1)
  if small&F4:continue
  for b in bits(J):
   bj=1<<b
   z=E[L0]&bj;z1=E[L1]&bj
   if not z and not z1:continue
   assert not(z and z1)
   smallshared=L0 if z else L1
   q=E[smallshared]^bj
   for U,F in C4:
    if not U&bj or (F4|small)&F:continue
    if (U&J).bit_count()>2:continue
    for j,e in enumerate(E):
     if not e&bj or ((F|F4|small)>>j&1):continue
     F5=F|(1<<j)
     if F5 not in known or not hcan(F5,end):continue
     if not (J|U|e)&q:continue
     nb=0
     for c in bits(F4|F5|small):nb|=K[c]
     if nb!=63:continue
     G[w,'simultaneous saturated same-h families']+=1
     if J&q:G[w,'small shared assigned to 4-failure class']+=1
     if (U|e)&q:G[w,'small shared assigned to 5-failure class']+=1
     out.append((w,E0,b,q,F4,F5,smallshared))
print('two true saturated groups with common endpoint boundary',dict(G),'records',len(out))
(R/'t10_generic_two_dense_zero_intersection_geometry_cold_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
