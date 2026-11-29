"""Transparent cutoff-safe census of the original-side nine-direction branch after deleting one pentagonal slack row. It is independent of the unrestricted nine-direction P result. No partial reverse shard, timeout or SAT relaxation is counted as a completed source. Four N=31 shards split the 4,763 sources, each tested over all 12 cap strata."""
from pathlib import Path
from collections import Counter
from math import comb
import re,sys
h=Path(__file__).resolve().parent;P=h/'puncture10';O=Path('/tmp/ico_punc9')
def run():
 H={int(a):(int(b),int(c))for a,b,c,*v in (l.split()for l in(O/'pent9iso.dat').open())};C=Counter(H.values());assert C=={(6,31):4335,(6,32):2983,(6,33):494,(6,34):75,(7,31):428}and len(H)==8315
 for k in range(4):
  txt=(P/f'pent9_n31_{k}.log').read_text();assert 'PASS' in txt and 'open 0' in txt
 print('PASS all native N=31 physical source cap strata',4763*12)
 tot=cheap=hall=remaining=dr=real=0;completed=0;pending=set();allbad=set()
 for k in range(4):
  che=(P/f'p9large{k}.log').read_text();assert 'PASS'in che;full,part=map(int,re.search(r'Tested (\d+) survivors (\d+)',che).groups());ex=sum(comb(n-s,n-30)for j,(s,n)in H.items()if n>31 and j%4==k);assert full==ex;tot+=full;cheap+=part
  rt=(P/f'pent9root{k}.log').read_text();assert 'PASS' in rt;a,b,c=map(int,re.search(r'pullbacks (\d+).*?obstruction count (\d+) OPEN (\d+)',rt).groups());assert a==part==b+c
  R={tuple(map(int,l.split()[1:]))for l in rt.splitlines()if l.startswith('OPEN ')};assert len(R)==c;hall+=c
  rev=(P/f'pent9rev{k}.log').read_text();V={tuple(map(int,l.split()[1:]))for l in rev.splitlines()if l.startswith('OPEN ')};assert V<=R
  if 'PASS'in rev:
   n0,r0=map(int,re.search(r'dictionaries (\d+).*? open (\d+)',rev).groups());assert n0==c and r0==len(V);completed+=1
  else:pending|=R
  remaining+=len(V)
  fin=(P/f'pent9fin{k}.log').read_text();F={(int(q[1]),int(q[2])):q[-1]for l in fin.splitlines()if(q:=l.split())and q[0]=='DONE'};assert set(F)<=V;dr+=sum(v=='DRAT_VERIFIED'for v in F.values());real+=sum(v=='RELAXED'for v in F.values());pending|=V-{j for j,v in F.items()if v=='DRAT_VERIFIED'}
 assert tot==3950050 and cheap==3141577 and hall==34094
 print('SOURCE',len(H),'large native selections',tot,'first pass survivors',cheap,'rooted Hall survivors',hall,'fully completed reverse shards',completed,'reverse OPEN marked pairs actually seen',remaining,'full fresh DRATs',dr,'relaxations',real,'unresolved source dictionaries conservatively',len({j for j,m in pending}),'unresolved marked choices',len(pending))
 if completed==4 and not pending:print('PASS nine actual directions impossible for every pentagon-punctured rank10 model, other ten-direction shore class remains.')
if __name__=='__main__':run()
