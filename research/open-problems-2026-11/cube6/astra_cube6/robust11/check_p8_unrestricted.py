"""Independent postfilter: unrestricted regenerated high columns, then enforce p=8 shape counts and native quartic residual."""
import itertools
import sys
from collections import Counter
from pathlib import Path
s=Path(sys.argv[1] if len(sys.argv)>1 else 'p8-unrestricted')
read=lambda ext:Path(str(s)+ext).read_text().splitlines()
data=[b for b in itertools.product(range(6),repeat=7)if sum(b)==5]
assert len(data)==462
tp=lambda b:tuple(sorted((j for j in b if j),reverse=True))
up={}
for line in read('-upper.in'):
 i,j,*v=map(int,line.split()); assert (i,j)not in up;up[i,j]=list(map(lambda h:tp(data[h]),v))
targets={}
for line in read('-targets.in'):
 z=line.split();targets[int(z[0])]=int(z[z.index('B')+1])
x=y=0;keys=set();per=Counter()
for line in read('-lower.in'):
 a=list(map(int,line.split()));assert len(a)==58;i,j=a[:2];assert(i,j)not in keys;keys.add((i,j));D=a[2:37]
 n32=int(targets[i]==6); n221=1 if n32 else 3
 if Counter(up[i,j])!=Counter([(3,2)]*n32+[(2,2,1)]*n221):continue
 x+=1;per[targets[i]]+=1
 if all(v>=0 and v%3==0 for v in D)and sum(D)//3==19-n32-n221:y+=1
assert set(up)==keys
print('all regenerated upper systems',len(keys),'frozen high types',x,'by positive pair counts',dict(sorted(per.items())),'remaining 2111/cut quartic completions',y)
assert (len(keys),x,y)==(286,30,0)
