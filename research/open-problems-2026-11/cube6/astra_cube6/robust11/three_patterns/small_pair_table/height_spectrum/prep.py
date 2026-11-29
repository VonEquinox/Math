from pathlib import Path
import sys,random
p=Path(__file__).resolve().parent;h=int(sys.argv[1]);R=[]
def g(i,n,v):
 if i==6:R.append(tuple(v+[1-n]));return
 for j in range(n+1):g(i+1,n-j,v+[1-j])
g(0,5,[]);V=[sum(1<<s for s in range(1,64)if sum(c[j]for j in range(6)if s>>j&1)==1)for c in R];S=set();allD=set()
for f in p.glob('h*.txt'):
 try:z=[R.index(tuple(map(int,l.split()[1:])))for l in f.read_text().splitlines()[1:]]
 except ValueError:continue
 if len(z)==32:allD.add(tuple(sorted(z)))
for s in Path('/tmp/euler-pair-k13-physical-near').read_text().splitlines():
 d=tuple(sorted(map(int,s.split())))
 if len(d)==32:allD.add(d)
def lvl(d):
 y=[sum(V[i]>>s&1 for i in d)for s in range(64)];tar=[0]+[h if i==3 else 13 for i in range(1,64)];D=sum(max(0,a-b)for a,b in zip(tar,y));t=sum(1<<s for s in range(1,64)if y[s]<=tar[s]);u=sum(1<<s for s in range(1,64)if y[s]<tar[s]);return D,t,u
for d in allD:
 dd,t,u=lvl(d)
 if dd==1:S.add(d)
 if dd>2:continue
 for a,old in enumerate(d):
  if a and old==d[a-1]:continue
  m=V[old]
  for j,n in enumerate(V):
   if j==old:continue
   if dd+(m&~n&t).bit_count()-(n&~m&u).bit_count()==1:S.add(tuple(sorted(d[:a]+(j,)+d[a+1:])))
ls=list(S);random.Random(h).shuffle(ls);(p/f'seed{h}').write_text(''.join(' '.join(map(str,v))+'\n'for v in ls));print('target=',h,'seeds',len(ls),flush=True)
