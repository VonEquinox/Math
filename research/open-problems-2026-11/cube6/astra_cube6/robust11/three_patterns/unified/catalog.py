"""All real nonunit row multisets and singleton positive marks allowed by harmonic budget; identity, stabilizer, and labelled multiplicity recomputed from actual coefficients."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement as CW,product
from collections import Counter
from functools import lru_cache
import json,sys
p=Path(__file__).resolve().parent;base=p.parent;hs=list(map(int,sys.argv[1:]))or list(range(13));V=[s for s in range(128)if 1<=s.bit_count()<=3];Q=[s for s in range(128)if not s.bit_count()%2];G=tuple(a+b for a in permutations(range(2))for b in permutations(range(2,7)));assert len(G)==240
sh={}
for l in (base.parents[2]/'astra_clifton4/real_orbits6.tsv').open():
 D,*a,mask=map(int,l.split());co=tuple(sorted(a+[2*D-sum(a)]));sh[D,co]=None
assert len(sh)==243
def mask(c,D):return tuple(int(sum(c[j]for j in range(7)if s>>j&1)==D)for s in V)
rv=[];loss=[];inc=[];shape=[];dic={}
for D,c in sorted(sh):
 v=mask(c,D);l=60-sum(vv*(0,10,2,1)[s.bit_count()]for vv,s in zip(v,V));assert l==0 or l>=12
 if not 1<=l<=25:continue
 for r in sorted(set(permutations(c))):dic[D,r]=len(rv);rv.append((D,r));inc.append(mask(r,D));loss.append(l)
rev=[tuple(dic[D,tuple(c[j]for j in gp)]for D,c in rv)for gp in G];li={s:i for i,s in enumerate(V)};q=li[3];oned=[li[1<<j]for j in range(7)];pairs=[i for i,s in enumerate(V)if s.bit_count()==2]
pos0=len(rv);price=Counter(loss);print('nonunit real eligible extrema',len(rv),price,flush=True)
GT=tuple(range(240));rep1=[];seen=set()
for i in range(len(rv)):
 if i not in seen:orb={r[i]for r in rev};seen.update(orb);st=tuple(g for g,r in enumerate(rev)if r[i]==i);assert len(st)*len(orb)==240;rep1.append(((i,),st))
rep2=[];seen=set();lo=[i for i,l in enumerate(loss)if l==12 and not inc[i][q]]
for i,j in CW(lo,2):
 if (i,j)in seen:continue
 orb={tuple(sorted((r[i],r[j])))for r in rev};seen.update(orb);st=tuple(g for g,r in enumerate(rev)if tuple(sorted((r[i],r[j])))==(i,j));assert len(orb)*len(st)==240;rep2.append(((i,j),st))
assert len(seen)==len(lo)*(len(lo)+1)//2
vto=[tuple(1-2*((s&v).bit_count()%2) for v in V)for s in range(128)]
for h in hs:
 out=p/f'h{h}';out.mkdir(exist_ok=True);pool=[((),GT)]+rep1+(rep2 if h==0 else []);cases={};N=Counter();nouter=0;labelled=Counter();drops=Counter()
 for R,st in pool:
  m=len(R);ll=sum(loss[i]for i in R);rem=25-2*h-ll
  if rem<0:continue
  vv=tuple(sum(inc[k][i]for k in R)for i in range(63));h0=vv[q];z=sum(vv[i]for i in oned);pa=sum(vv[i]for i in pairs);rf=sum(vv[li[3|1<<j]]-vv[li[1<<j]]for j in range(2,7))
  if h0>h:continue
  for A in range(rem//10+1):
   Sseen=set()
   for ss in CW(range(7),A):
    if ss in Sseen:continue
    acts=[tuple(sorted(G[g].index(i)for i in ss))for g in st];orb=set(acts);Sseen.update(orb);fullst=[g for g,y in zip(st,acts)if y==ss];assert len(orb)*len(fullst)==len(st)
    hmax=h-h0;fee=3*hmax+rf+sum(i>=2 for i in ss);L=23+A+2*m-z;U=27-h-A-12*m+z+pa;rr=rem-10*A
    folds=[];a0=max(0,fee)//4
    for a,w,c,e in product(range(1+min(L//4,U//6,fee//4)),range(1+min(L//3,U//2,fee//3)),range(1+min(L//3,U//7)),range(1+min(L//2,U//4))):
     B=U-6*a-2*w-7*c-4*e;C=rr-2*B
     if min(B,C)<0 or 4*a+3*w+3*c+2*e>L or 4*a+3*w>fee:continue
     # among leftover rows d,f,g satisfy 2d+f=L-4a-3w-3c-2e, d+f+g=27-m-(a+w+c+e).
     rest=L-4*a-3*w-3*c-2*e;k=27-m-a-w-c-e
     if rest>2*k:continue
     folds.append((a,w,c,e,B,C))
    nouter+=1;labelled[m,A]+=240//len(fullst);N[m,A]+=1
    if not folds:drops[m,A]+=1;continue
    delta=[int(s.bit_count()==1)*ss.count(s.bit_length()-1)-vv[i]for i,s in enumerate(V)]
    beta=[sum(s*t for s,t in zip(chi,delta))for chi in vto];finc=[vv[li[s]]if s in li else vv[li[127^s]]if s and s!=127 else 0 for s in range(128)];assert finc[0]==0
    k=len(cases);cfg=dict(h=h,nonunit=[rv[j]for j in R],singletons=ss,loss=ll,h0=h0,z=z,pairs=pa,gamma=rf,hcap=hmax,budget=fee,S=A,L=L,U=U,rr=rr,gorder=len(fullst),orbit=240//len(fullst),folds=folds);cases[k]=cfg
    (out/f'{k}.dat').write_text(' '.join(map(str,(h,m,A,rr,L,U,hmax,fee,len(fullst))))+'\n'+' '.join(map(str,beta))+'\n'+' '.join(map(str,finc))+'\n'+'\n'.join(' '.join(map(str,G[g]))for g in fullst)+'\n')
 (out/'cases.json').write_text(json.dumps(cases,separators=(',',':')))
 assert all(s<3 for _,s in N)
 print('h',h,'exception/single mark orbits',nouter,'survive short ledger',len(cases),'high-type jobs',sum(len(x['folds'])for x in cases.values()),'classes',dict(N),'killed algebraically',dict(drops),flush=True)
