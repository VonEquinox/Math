"""Aggregate only exact closed-negative leaves, with an explicit provenance table.
This is a ledger check, not a fresh replay of mathematical branching. For fresh
search independent of the 5D structural conclusions see ../small8proof/replay8.py.
"""
from pathlib import Path
from collections import Counter
import json,sys,itertools
P=Path(__file__).resolve().parent
def rows(fn):
 out={}
 for line in (P/fn).open():
  vals=list(map(int,line.split()));g,o,n=vals[:3];z=3+3*n;gs=[]
  for t in range(n):
   k,c,q=vals[3+3*t:6+3*t];assert q>0 and len(set(vals[z:z+q]))==q
   gs.append((k,c,tuple(vals[z:z+q])));z+=q
  assert z==len(vals) and (g,o) not in out;out[g,o]=gs
 return out
def dominated(a,b): # Can use an exact earlier pass on a superset of columns instead.
 return len(a)==len(b) and all(l[:2]==r[:2] and set(l[2])<=set(r[2]) for l,r in zip(a,b))
def certs(fn,src):
 out={}
 for line in (P/fn).open():
  if ' opt ' not in line:continue
  a=line.split();key=int(a[0]),int(a[2]);
  assert key in src and key not in out and int(a[a.index('yes')+1])==0,(fn,key)
  out[key]=int(a[a.index('closed')+1])==1
 return out
def main():
 glob5=list(map(str.split,(P/'six8-feas0.log').read_text().splitlines()))
 base6={int(a[0]):a[4]=='1' for a in glob5 if len(a)>4 and a[3]=='cert'};assert set(base6)==set(range(681))
 old=rows('sig8-phase0.in');full=rows('sig8-mom2.in');assert len(full)==1590 and len(old)==2969 and set(full)<=set(old)
 for key in full:assert dominated(full[key],old[key])
 # Reduced column files after projection, higher-order GF(2) flat moments and
 # integer excess syndromes: subsidiary necessary tests only, mathematically
 # documented separately; bare late-stage passes remove this dependency.
 D={};issues=[];bare=set()
 ordered=[
 ('phase0','phase0',False),('cuttrial','cuttrial',False),('cutall','cutall',False),
 ('hard2','hard2',False),('last','last',False),('barefinal','barefinal',False),
 ('top','top',True),('mid','mid',True),('hardnow','hardnow',True)]
 print('root orbits:',len(base6),'root-complete:',sum(base6.values()),'survivors:',sum(not x for x in base6.values()))
 print('capacity survivors:',len(old),'of which scalar moments leave:',len(full))
 for nm,inp,aux in ordered:
  nm='sig8-'+nm;ip=P/('sig8-'+inp+'.in');lp=P/(nm+'.log')
  if not ip.exists() or not lp.exists():continue
  src=rows(ip);rr=certs(lp.name,src);added=0;exact=0
  for k,cl in rr.items():
   if not cl or k not in full:continue
   eq=dominated(full[k],src[k])
   if not eq:assert aux and dominated(src[k],full[k]);issues.append((nm,k))
   if not aux:assert eq;bare.add(k)
   exact+=1
   if k not in D:D[k]=nm;added+=1
  print(nm,'recorded',len(rr),'full-negative',exact,'new distinct leaves',added)
 # Verify complete automorphism disjunction in original graph case. The
 # separate generator must account for every labeled multiset; only then
 # may a written-off child count as its contribution to a parent profile.
 pre=rows('sig8-lastsplit.in');mor=rows('sig8-lastsplit-m.in');sa=certs('sig8-lastsplit.log',mor)
 assert set(mor)<=set(pre) and all(dominated(mor[k],pre[k]) for k in mor)
 assert {k for k in sa if sa[k]}==set(mor)
 for code,num,passn in [(12,77,51),(29,4,4)]:
  pre2={k for k in pre if k[1]//10000==code};mor2={k for k in mor if k[1]//10000==code}
  assert pre2=={(52,code*10000+j) for j in range(num)} and len(mor2)==passn
  D[52,code]='K2,5 stabilizer disjunction';bare.add((52,code))
  print('K2,5',code,'orbits',num,'moment survivors',passn,'individually closed',len(mor2))
 missing=set(full)-set(D);print('unique',len(D),'of',len(full),'unresolved',len(missing),sorted(missing)[:25]);assert not missing
 # Ensure the 681 graphs are exactly covered even if every type for an
 # unresolved coarse graph was eliminated by the group capacity check.
 gt={int(q.stem[1:]) for q in (P/'six8-sig1').glob('g*.txt')}
 assert gt=={g for g,b in base6.items() if not b};print('bare exact branches (no 5D cut rigidity or later filters):',len(bare),'/',len(full))
 print('PASS original joint ledger (not a second fresh replay).')
 if '--bare' in sys.argv:
  print('unresolved without auxiliary evidence',len(set(full)-bare),sorted(set(full)-bare));assert set(full)==bare
 if '--write-bare' in sys.argv:
  target=set(full)-bare;z=open(P/'sig8-barefinal.in','w')
  for ln in (P/'sig8-mom2.in').open():
   if tuple(map(int,ln.split()[:2])) in target:z.write(ln)
  z.close();print('selected',len(target),'bare rechecks')
if __name__=='__main__':main()
