from pathlib import Path
import sys,json,hashlib
from itertools import combinations,permutations
from collections import Counter
p=Path(__file__).resolve().parent;sys.argv=['u','849-3','none','jointmark','2','1'];import root_lanes as roots,lift_lanes as L
ii='849-3';rootkey='b0f7d1d22c981fa0e943b2441b53cdc116efb8f7769db1d46a5da9cd900ec9f0';target=next(z for z in roots.subset(ii)if z[1]==rootkey);r=L.parse(target[3]);E=2;known=L.ready();ws=list(L.lifts(target[3],target[2]));out=[];pairs=[];R=p/'849d3-bridge-b0f7.pool';f=R.read_text().splitlines();Z=[list(map(int,l.split()[1:]))for l in f[:-1]];assert(len(Z),len(ws),len(L.group))==(111,82,5040);G=L.group
mp={};B=[]
for b in Z:
 k=tuple(v%3 for v in b)
 if k not in mp:mp[k]=[g for g in G if all(k[g[i]]==r[i]for i in range(35))]
 assert len(mp[k])==16
 B.append({tuple(b[g[i]]for i in range(35))for g in mp[k]})
wu={i for i,w,a,k in ws if(ii,rootkey,i)not in known};allPs=0
for j,bs in enumerate(B):
 valid=set()
 for i,w,a0,_ in ws:
  a=L.parse(w);a=tuple(a)
  for b in bs:
   C=[(v-w)//3 for v,w in zip(a,b)];assert all((v-w)%3==0 for v,w in zip(a,b))
   if sum(max(0,n)for n in C)<=E and all(n<=v for n,v in zip(C,a)):valid.add(i);break
 pairs.append(sorted(valid));allPs+=len(valid)
 if valid&wu:out.append(j)
print('exact physical prerequisite g=B−W /3=Y−E, 82×111 unlabelled overlap pairs',allPs,flush=True);print('unclosed true W lifts',len(wu),'signed B retainable for open W',len(out),'after',(len(ws)-len(wu)),'previous complete W-lift certs',flush=True)
(P:=p/'849d3-bridge-open-snapshot.json').write_text(json.dumps({'root':rootkey,'known':sorted(set(i for i,w,a,k in ws)-wu),'retained_B_indices':out,'possible_W_by_B':pairs},separators=(',',':')))
with (p/'849d3-bridge-open.pool').open('w')as g:
 for j in out:print(f[j],file=g)
 print('SUMMARY 13 25 2 BRIDGE-OPEN ONLY, integralB '+str(len(out)),file=g)

