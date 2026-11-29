from pathlib import Path
from collections import Counter
import json,gzip
p=Path(__file__).resolve().parent;t=p/'ten_rich10';y=p/'nine_true_top'
def completions(D,q):
 S=set();O=set()
 for f in D.glob(q):
  for l in f.open():
   a=l.split()
   if a and a[-1]in('NONE','OPEN'):(S if a[-1]=='NONE' else O).add(a[0])
 return S,O-S
G={int(i):v[0]for i,v in json.load((t/'verifiedNative37.json').open()).items()};R=set(G.values());s,o=completions(t,'native_ph_1_fullRepN37_*.log');S={int(x.split('_')[1])for x in s};assert S<=R
print('ten N37 mandatory h11: full physical equivalence classes',len(R),'of',len(G),'source charts; physically terminal NONE',len(S),'covering',sum(x in S for x in G.values()),'true source records; cap OPEN',len(o))
s,o=completions(t,'repeatPhysicalN38_*.log');print('ten N38 supplementary independently physically permuted repetition',len(s),'of 297',len(o),'cap OPEN (first all 297 already cold closed)')
s,o=completions(p/'mixed36','actual_*.log');print('nine mixed N36',len(s),'of 573',len(o),'cap OPEN')
s,o=completions(y,'h11Native36_*.log');print('nine pure N36 raw 10150, h11 additional direct trial',len(s),'NONE, cap OPEN',len(o))
