"""Cold exact quota lower bound for each true group of fixed facets that can only be supplied by one common 2D-quotient direction. Re-derives kernel equations, 20 symmetries and cone supports from native source, using rank-adjacency rather than support-incidence DD. Then rebuilds every cell/pair quota without invoking the discovery LP."""
from pathlib import Path
source=(Path(__file__).resolve().parent/'verify_native_k5_cal1_quota.py').read_text();exec(source[:source.index('A,R0=gen')]);allv=t/'cal2';results={}
for ff in sorted(allv.glob('grp*.json')):
 d=json.load(ff.open());G=d['G'];assert G in RR;I=[i for j,i in enumerate(fx)if G>>j&1];eq=sum([AA[j]for j in reversed(range(10))if G>>j&1],[]);rs,R=gen(eq,sum(1<<i for i in I));assert rs==set(d['rays'])and R==set(map(tuple,d['rect']));L={r:0 for r in R};dm=0
 for w,n,e in d['w']:
  assert int(w)==w>0
  if len(e)==4:
   i,j,k,l=e;assert i in I and k in I and sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0 and n==2;fn=lambda a,b:bool((a>>i&b>>j&1)or(a>>k&b>>l&1))
  elif e[0]<0:
   _,i=e;assert i in I and n==2;fn=lambda a,b:a>>i&1
  else:
   i,j=e;assert i in I and S[i][j]!=O and n==1;fn=lambda a,b:a>>i&b>>j&1
  dm+=w*n
  for r in L:L[r]+=w*fn(*r)
 hi=max(L.values());lb=(dm+hi-1)//hi;assert (dm,hi,lb)==(d['demand'],d['cap'],d['lb']);results[G]=lb;print('PASS exact common-direction group',G,'size',len(I),'certified bound',lb,flush=True)
assert len(results)>=14 and len([m for m in results if m.bit_count()>=7])==14
