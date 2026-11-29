"""Authenticate the optimum-table arithmetic and native-coordinate local positive witnesses.
This fast checker is not a proof of the hard nonexistence claims; see ALL_K6_ZH.md.
"""
from pathlib import Path
from itertools import product
from collections import Counter
import json
P=Path(__file__).resolve().parent;M=P.parent/'astra_max_plane'
special={1:3,2:2,4:2,**dict.fromkeys((3,5,6,8,10,11,13,15,22,31),1)}
def h(k):return (49*k+19)//20
def f(k):return h(k)+special.get(k,0)
def check(k,p):
 d=json.loads(p.read_text());assert sum(d.values())==f(k)
 cc={b:tuple(1-int(b[i])for i in range(6))for b in d}
 assert all(len(b)==7 and sum(map(int,b))==5 and all(t in '012345'for t in b)and type(m)==int and m>0 for b,m in d.items())
 y=[sum(d[b]for b,c in cc.items()if sum(a*x for a,x in zip(c,v))==1)for v in product((0,1),repeat=6)]
 assert y[0]==0 and min(y[1:])==k,(k,p)
 return dict(sorted(Counter(y[1:]).items()))
small=[6,7,9,12,14,16,18,21,23,26,28,30,33,35,38]
assert [f(k)for k in range(1,16)]==small
for k in range(4,16):print(k,f(k),check(k,P/'small'/f'upper-{k}-{f(k)}-weight1.json'))
paths={20:P/'cover-20-49-cyclic.json',22:M/'upper-22-plus1.json',31:P/'cover-31-77-cyclic.json',42:M/'cover-42.json',51:P/'cert-51-0.json',62:M/'cover-62.json',82:M/'cover-82.json',102:M/'cover-102.json'}
for k,p in paths.items():print(k,f(k),check(k,p))
base=[]
for p in sorted((P/'upper_bridge').glob('k*.json')):
 k=int(p.stem[1:]);assert 16<=k<=51;check(k,p);base.append(k)
print('additional direct certificates 16–51:',len(base),'of 36; relying on published theorem where not duplicate:',sorted(set(range(16,52))-set(base)))
assert f(31)==77 and f(51)==125 and f(22)==55 and f(42)==103
assert all(k<32 for k in special) and special[31]==1
# The covering-block identities h(k+20)=h(k)+49 and f(k)=h(k) for all k>=32 are symbolic;
# finite spots below are guards against transcribing the table wrongly.
assert [k for k in range(16,1000)if f(k)!=h(k)]==[22,31]
assert f(51)-f(31)==48 and all(f(k+20)-f(k)==49 for k in range(32,1000))
print('PASS six-dimensional threshold 32 for both closure laws. Does not rerun hard lower bounds.')
