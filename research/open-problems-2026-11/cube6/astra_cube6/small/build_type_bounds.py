from pathlib import Path
import numpy as np,json,itertools
T=[tuple(map(int,l.split()[1:])) for l in open('type5.layers')];I={t:i for i,t in enumerate(T)};NT=len(T);full=(1<<NT)-1;cut=I[(2,8,6)];H=[]
for e in range(6,18):
 p=Path(f'sig5-7-17-{e}.json')
 if not p.exists():continue
 j=json.loads(p.read_text());ix=[I[tuple(v)] for v in j['types']]
 for o in j['options']:
  a=[0]*NT
  for i,q in zip(ix,o):a[i]=q
  a[cut]=e;assert sum(a)==17;H.append(a)
A=np.array(H,dtype=np.int16);S=set()
for n in (1,2):
 for sub in itertools.combinations(range(NT),n):
  m=sum(1<<i for i in sub);S.update([m,full^m])
# Add geometric type-price families, including all nonunits, sign-threshold unions.
for w in itertools.product(range(-4,5),repeat=3):
 y=np.array(T)@w
 for b in set(y):
  m=sum(1<<i for i,v in enumerate(y) if v<=b);S.update((m,full^m))
cm=np.fromfile('typeext5.bin','<u4');S.update(map(int,np.unique(cm)))
S=sorted(S-{0,full});P=np.array([[int(m>>i)&1 for i in range(NT)] for m in S],dtype=np.int16);out=open('local5bounds7.txt','w')
for E in range(2,16):
 XX=A[A[:,cut]>=E-1].copy()
 if not len(XX):continue
 XX[:,cut]-=E-1;h=18-E;ux=np.max(XX@P.T,axis=0)
 rows=sorted(((m,int(u)) for m,u in zip(S,ux) if u<h),key=lambda p:(p[1],-p[0].bit_count()))
 keep=[]
 for m,u in rows:
  if any(not(m&~n) for n,r in keep):continue
  keep.append((m,u))
 print(E,len(keep),file=out)
 for m,u in keep:print(m,u,file=out)
 print(E,'families examined',len(S),'nondominated',len(keep),'allowed 5D histograms',len(XX),flush=True)
