"""All literal W20 minima: exact same selected set at width≤21, opposite
native edges always both internal/external, no same shared endpoint."""
from replay_common import *
import json
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
for i in range(6):
    for r in range(32):
        assert sum(((a==i)-(b==i))*A[j][r] for j,(a,b)in enumerate(K))==0
U={(j,k)for j,(a,b)in enumerate(K)for k,(c,d)in enumerate(K)if (c,d)==(b,a)and j<k};assert len(U)==15
ct=0
for E,Z,Y in json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text()):
    if Y[0][-1]!=20:continue
    ct+=1
    D=Counter(i for e in E for i in e);S0=mask(i for i,k in D.items()if k>=2)
    EM=[mask(e)for e in E]
    assert S0.bit_count()==14 and sum(e&S0!=e for e in EM)==6
    for C in range(1<<14):
        s=mask(j for i,j in enumerate(bits(S0))if C>>i&1)
        n=s.bit_count()+30-sum(e&s==e for e in EM)
        if s==S0:assert n==20
        else:assert n>=22
    for j,k in U:
        assert (EM[j]&S0==EM[j])==(EM[k]&S0==EM[k])
        assert not (EM[j]&EM[k]&S0)
assert ct==12
print('PASS: all 12 literal W20 minimum inventories; every width 20 or 21 selects full14; all reverse-edge pairs have identical internal status and no shared endpoint')
