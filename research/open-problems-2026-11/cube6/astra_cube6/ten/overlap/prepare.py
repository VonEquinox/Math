from pathlib import Path
from itertools import combinations
import numpy as np,json,collections
p=Path('../../small');V=[x for x in range(1,128)if x.bit_count()<=3];E=list(combinations(range(7),2));H=np.fromfile(p/'nonedge.bin','<u8');ls=np.array([sum(1<<i for i,v in enumerate(V)if v.bit_count()==l)for l in[1,2,3]],np.uint64);wt=np.bitwise_count(H[:,None]&ls)@np.array([10,2,1]);sel=np.flatnonzero(np.isin(wt,[45,46,48,60]));HH=list(map(int,H[sel]))+[sum(1<<i for i,v in enumerate(V)if (v>>a^v>>b)&1)for a,b in E];kw=len(sel);I={m:i for i,m in enumerate(HH)};np.array(HH,np.uint64).tofile('nonedge.bin');assert len(HH)==1967
base=[]
for k,n in json.load(open(p/'upper-7-18-weight1.json')).items():
 a=tuple(1-int(j)for j in k);h=sum(1<<i for i,v in enumerate(V)if sum(a[j]for j in range(7)if v>>j&1)==1);base += [I[h]]*n
np.savetxt('rawid-map',np.r_[sel,[-j-1 for j in range(21)]],fmt='%d');F=open('core.graphs','w');f=open('test18.in','w');f1=open('test17.in','w');f2=open('test16.in','w');ledger=open('fixed.meta','w');g=0
for q in range(3):
 for missing in combinations(range(18),q):
  keep=[j for i,j in enumerate(base) if i not in missing];de=[max(0,10-sum(HH[j]>>i&1 for j in keep))for i in range(63)];canon={j for j in keep if j>=kw};ids=[i for i in range(len(HH)) if i not in canon];h=25-len(keep)
  print(g,0,0,0,0,*de,file=F);print(g,*keep,file=ledger);fw=[f,f1,f2][q]
  # unit, or one exceptional. No additional symmetry used.
  for o in range(2):
   us=[j for j in ids if j>=kw or wt[sel[j]]==60];bad=[j for j in ids if j<kw and wt[sel[j]]!=60];u=[g,o,1+o,0,h-o,len(us)];u+=([1,1,len(bad)]if o else[]);print(*u,*us,*(bad if o else[]),file=fw)
  g+=1
