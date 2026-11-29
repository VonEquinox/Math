"""Certify the actual covered incidence strata, keyed to every surviving raw chart+decoration rather than trusting the representative's own profile. With --deep reconstruct each slot bijection including all 2048 true subset ranks."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
from verify_nine_disjoint_rich import reports
import subprocess,tempfile,sys
h=Path(__file__).resolve().parent;tri=list(combinations(range(9),3));pairs=list(combinations(range(9),2))
def audit(name,deep=False):
 D=h/name;source=(D/'charts.dat').read_text().splitlines();P=[]
 for line in source:
  v=list(map(int,line.split()))[4:];assert len(v)==84;L={tuple(sorted(set(x for t,s in zip(tri,v) if not s and set(e)<=set(t) for x in t)))for e in pairs};L.discard(());ss=tuple(sorted(map(len,L),reverse=True));assert min(ss)>=3
  if name=='nine_star9':assert len(ss)>=3 and set.intersection(*(set(q)for q in L))
  else:assert len(ss)==2 and set.intersection(*(set(q)for q in L))
  P.append(ss)
 print(name,'signed representatives by line profile',Counter(P),flush=True)
 ids=defaultdict(set);raw=0;ref=(D/'reduced.dat').read_text().splitlines();R=(D/'survive.dat').read_text().splitlines();T=(D/'provenance.dat').read_text().splitlines();assert len(R)==len(T)
 for line,rr in zip(R,T):
  u,c,d=map(int,rr.split());a,b,z,pat,N,short,*C=line.split();assert int(a)==c and int(b)==d and int(short)==10 and int(z)==0;ids[P[c]].add(u);raw+=1
 assert set.union(*ids.values())==set(range(len(ref)))
 if name=='nine_star9':
  A,o=reports(D,'physical_?.log','nineD');assert A==set(range(20)) and not o and raw==206 and len(ref)==20;print('PASS three or more rich lines through one native direction: all 20/20 trace-plus-capacity target assignments excluded; 49,308,032 pre-quotient configurations.',flush=True)
 else:
  assert Counter(P)=={(4,4):307,(5,3):392,(5,4):19,(5,5):1};assert {k:len(v)for k,v in ids.items()}=={(4,4):46,(5,3):324,(5,4):7};assert raw==2501 and len(ref)==377
  for x in [44,54]:
   A,o=reports(D,f'physical{x}_?.log','nineD');want=ids[x//10,x%10];assert not o and A==want
  print('PASS exactly two rich lines: 46/46 of type 4+4 and 7/7 of type 5+4 excluded; no 5+5 at first pass. Only 5+3 remains, with 324 pregeometry dictionaries before physical exclusions.',flush=True)
 if deep:
  with tempfile.TemporaryDirectory()as td:
   f=Path(td)/'q.cpp';f.write_text((h/'nine_disjoint_iso_independent.cpp').read_text().replace('n==3606&&reps.size()==153',f'n=={raw}&&reps.size()=={len(ref)}'));e=Path(td)/'iso';subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,*[D/x for x in('rankcharts.dat','survive.dat','reduced.dat','provenance.dat')]],check=True)
if __name__=='__main__':
 for D in('nine_star9','nine_two_rich'):audit(D,'--deep'in sys.argv)
