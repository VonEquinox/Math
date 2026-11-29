"""Portable standard-library verifier for a stand-alone spectrum_release/certificates.json."""
from pathlib import Path
from collections import Counter
import json,sys
if len(sys.argv)>1:p=Path(sys.argv[1])
else:p=Path(__file__).resolve().parent/'certificates.json'
d=json.loads(p.read_text());T=d['sufficient_threshold'];G={};zeros={}
def H(k):return (29*k+11)//12+int(k%60 in(7,12,19,24,31,36,43,48))
for f in d['blocks']:
 k,m=f['k'],f['m'];B=f['hyperplanes'];assert k>0 and k not in G and all(len(c)==7 and all(type(x)is int for x in c)and sum(c)==2 and type(mu)is int and mu>0 for c,mu in B)
 h=[sum(mu for c,mu in B if sum(c[i]for i in range(6)if v>>i&1)==1)for v in range(64)];assert h[0]==0 and sum(mu for c,mu in B)==m and all(h[v]>=k for v in range(1,64)if v!=3)
 if d.get('strict',False):assert h[3]==0
 G[k]=m;zeros[k]=tuple(h)
assert G[60]==145 and zeros[60]==tuple(0 if v in(0,3)else 60 for v in range(64))
for st,J in d['positive_formulas'].items():
 k=int(st);assert sum(J)==k and sum(G[j]for j in J)==H(k)
assert all(str(k)in d['positive_formulas']for k in range(T,T+60))
assert sorted(set(d['certified_smaller'])|set(d['not_verified_equal_to_formula_smaller']))==list(range(1,T)) and not(set(d['certified_smaller'])&set(d['not_verified_equal_to_formula_smaller']))
assert all(str(k)in d['positive_formulas']for k in d['certified_smaller'])
print('PASS',('strict double-hole'if d.get('strict',False)else'free pair hole'),'native primitive blocks',len(G),'all 64 Boolean points per block; range',T,T+59,'plus exact uniform 60/145; covers meet lower bound for every k>=',T)
print('PASS eight surcharge residues:',[k for k in range(60)if H(k)>(29*k+11)//12]);print('Additional previously verified matches below sufficient T:',d['certified_smaller']);print('No implication of mismatch, unknown optimum or impossibility for other smaller k:',d['not_verified_equal_to_formula_smaller'])
