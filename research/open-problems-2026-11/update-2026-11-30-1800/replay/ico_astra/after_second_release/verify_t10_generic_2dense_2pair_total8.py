"""Eight total calibrated local shapes saturate W20->11 native targets.
One dense class of four needs a true physical square including b. Enumerate
all other labels by the necessary pairwise nonzero K6 circulation."""
from replay_common import *
from math import comb
import json
p=(R/'t10_four_singleton_w20_saturated.py').read_text();exec(p[p.index('from native_global'):p.index('P=set()')])
def rch(J,o,a):
 S={a}
 while True:
  old=set(S)
  for n in J:
   if n!=o and S.intersection(K[n]):S.update(K[n])
  if old==S:return S
@lru_cache(None)
def pure(m):
 J=list(bits(m))
 return all(K[j][1]in rch(J,j,K[j][0])for j in J)
Z=[]
for S0 in combinations(range(14),8):
 J=mask(S0)
 F=[j for j,a in enumerate(Hh)if a.bit_count()==2 and a&J==a]
 if len(F)>11:raise RuntimeError('redo short cap')
 if len(F)==11:Z.append((J,F))
print('all actual width20 eight-point saturation blocks',len(Z),flush=True)
C=Counter();out=[]
for J,F in Z:
 for q in combinations(F,4):
  H=Counter(v for i in q for v in E[i])
  if len(H)!=4 or set(H.values())!={2}:continue
  C['four-failure geometric square']+=1
  Q=mask(q);S=set(F)-set(q)
  for a in combinations(S,2):
   A=mask(a)
   if not pure(Q|A):continue
   for b in combinations(S-set(a),2):
    B=mask(b)
    if not pure(A|B)or not pure(Q|B):continue
    D=mask(S)^A^B
    if not pure(D|Q)or not pure(D|A)or not pure(D|B):continue
    C['fully pairwise coflow']+=1;out.append((J,Q,A,B,D))
print('exact saturation families after necessary pairwise K6 circulation',dict(C),'remaining',len(out),flush=True)
(P/'t10_generic_2dense_2pair_total8_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
