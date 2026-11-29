from itertools import combinations,combinations_with_replacement,permutations
from ast import literal_eval
from pathlib import Path
import sys,collections
p=Path(__file__).resolve().parent;co=[tuple(z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)];idc={v:i for i,v in enumerate(co)};G=[a+b for a in permutations(range(2))for b in permutations(range(2,7))];ee=list(combinations(range(7),2))
for h in map(int,sys.argv[1:]or [5,4,3,2]):
 for c,n,B0 in ((0,5,7),(1,3,8),(2,1,9)):
  f=p/f'boundary-h{h}-c{c}e{n}.txt';z={};seen=set();rep=[]
  for line in f.read_text().splitlines():
   if not line:continue
   high,cent,b,dm=literal_eval(line);key=(tuple(high),tuple(cent));assert key not in z;z[key]=b,dm
  for hi,cn in sorted(z):
   if (hi,cn)in seen:continue
   b,dm=z[hi,cn];o=set();gg=[]
   for g in G:
    def im(l):
     out=[0]*7
     for i,j in enumerate(g):out[j]=l[i]
     return out
    imhi=tuple(sorted(idc[tuple(im(co[j]))]for j in hi));imcn=tuple(sorted(g[j]for j in cn));k=(imhi,imcn);dd=[0]*21
    for i,(u,v)in enumerate(ee):dd[ee.index(tuple(sorted((g[u],g[v]))))]=dm[i]
    assert z[k]==(im(b),dd);o.add(k)
    if k==(hi,cn):gg.append(g)
   assert not(o&seen);seen|=o;assert len(o)*len(gg)==240;rep.append((hi,cn,b,dm,gg,len(o)))
  assert seen==set(z)
  with (p/f'boundary-h{h}-c{c}e{n}.in').open('w')as ff:
   B=B0-h;print(h,c,n,B,25-2*h-2*B,len(z),len(rep),file=ff)
   for hi,cn,b,dm,gg,z in rep:
    print(*(t for j in hi for t in co[j]),*cn,*b,sum(t<<i for i,t in enumerate(dm)),len(gg),z,file=ff)
    for g in gg:print(*g,file=ff)
  print(h,c,n,'all',len(seen),'reps',len(rep))
