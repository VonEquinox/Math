"""Independently realize a successful split-line search with absolute integer coefficients. Accept optional prospective output and intended k, m, without trusting solver's cached coverage vector."""
import sys,json
from pathlib import Path
from collections import Counter
from itertools import combinations
p=Path(__file__).resolve().parent;src=Path(sys.argv[1]);lines=src.read_text().splitlines();hd=lines[0].split();assert hd[0]=='TRUE';k,m,idx,pole,label=map(int,hd[1:6]);assert (k,m)==tuple(map(int,sys.argv[2:4]));assert 0<=label<5 and 0<=pole<6
R=[list(map(int,l.split()))for l in lines[1:]];assert len(R)==m and all(len(c)==8 and c[0]>0 and sum(c[1:])==2*c[0] for c in R);g=[label,5]+[j for j in range(7)if j not in(label,5)];C=[(a[0],[a[1+i]for i in g])for a in R]
y=[]
for s in range(64):y.append(sum(sum(c[i]for i in range(6)if s>>i&1)==t for t,c in C))
Q=[s for s in range(1,64)if s!=3];assert y[0]==0 and min(y[s]for s in Q)>=k
for u in range(7):
 I=[i for i in range(7)if i!=u];W={}
 for n in range(7):
  for z in combinations(I,n):
   v=sum(1<<i for i in z);W[min(v,127^v)]=sum(sum((1-2*int(i in z))*c[i]for i in range(7))==0 for t,c in C)
 assert y==[W[s]for s in range(64)]
w=dict(k=k,m=m,actual_h=y[3],group=f'five-dimensional sampled positive split; pointed base {idx}, splitter {pole} and short label {label}',planes=C,hits=y)
fn=p.parent/'positive_real_spectrum'/f'{"strict"if not y[3]else"free"}-k{k}-m{m}.json'
if not fn.exists():fn.write_text(json.dumps(w,separators=(',',':')))
alt=p/f'level-split-native-{k}-{m}-q{y[3]}.json';alt.write_text(json.dumps(w,separators=(',',':')))
print('PASS direct raw 64 and all seven charts',k,m,'q',y[3],'others',dict(sorted(Counter(y[s]for s in Q).items())),'where',alt)
