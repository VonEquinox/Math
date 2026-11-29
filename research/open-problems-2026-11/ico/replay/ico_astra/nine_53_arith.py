from itertools import combinations
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent/'nine_two_rich';tri=list(combinations(range(9),3));Z={}
for ci,l in enumerate((D/'rankcharts.dat').read_text().splitlines()):
 v=list(map(int,l.split()))[2:];Z[ci]={tuple(sorted(set(i for t,s in zip(tri,v)if not s and set(e)<=set(t)for i in t)))for e in combinations(range(9),2)}-{()}
R=Counter();J={}
for l in(D/'reduced.dat').open():
 t=l.split();ix,ci,d,z=map(int,t[:4]);C=sorted(map(int,t[7:]));F=sorted(Z[ci],key=len,reverse=True)
 if tuple(map(len,F))!=(5,3):continue
 g,=(set(F[0])&set(F[1]));gp=[i//2 for i,v in enumerate(t[4])for _ in range(ord(v)-97)];c=[tuple(gp[i]for i in range(11)if w>>i&1)for w in C if w.bit_count()<=3];typ=(sum(len(w)==2 and w[0]==g for w in c),sum(len(w)==2 and w[0]!=g for w in c),sum(len(w)==3 and set(w)<=set(F[0])for w in c),sum(len(w)==3 and set(w)<=set(F[1])for w in c),gp.count(g));R[typ]+=1;J[ix]=typ
A=set();bad=[]
for f in D.glob('physical_?.log'):
 for l in f.read_text().splitlines():
  s=l.split()
  if s and s[0].startswith('nineD_')and s[-1]=='NONE':A.add(int(s[0].split('_')[1]))
  elif s and s[-1]=='OPEN':bad.append(int(s[0].split('_')[1]))
print('real five+three preliminary rank/positive dictionaries, type = active opposite pair on/off common direction, triangle circuits five-line, three-line, multiplicity of common native direction:',R,flush=True);print('actually excluded',len(A&J.keys()),'remaining',Counter(tp for i,tp in J.items()if i not in A),'open budgeted first calls',len(bad),flush=True)
