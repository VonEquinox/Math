"""Frozen strong parts of h=1. --complete refuses to PASS if a single macro-family, torus budget or terminal certificate is missing."""
from pathlib import Path
from ast import literal_eval
from collections import Counter
import sys
p=Path(__file__).resolve().parent;must='--complete' in sys.argv
def lines(f):return f.read_text().splitlines() if f.exists()else []
def tail_family(base,pref,np):
 mit=lines(p/(pref+'-mitm.log'));hi=lines(p/(pref+'-upper.log'));olo=p/(pref+'-orient.in')
 if len(mit)!=np or not (p/(pref+'-upper.log')).exists()or not olo.exists():return None
 try:
  req={int(t[1]):int(t[-1])for i in mit if(t:=i.split())};checked={int(t[1]):int(t[3])for i in hi if(t:=i.split())};assert set(req)==set(range(np));assert {g:n for g,n in req.items()if n}==checked
 except (ValueError,AssertionError,IndexError):return None
 qo=sum(int(l.split()[5])for l in hi);co=sum(int(l.split()[7])for l in hi);assert sum(1 for l in olo.open())==co
 if co:
  low=lines(p/(pref+'-low.log'))
  if not low:return None
  t=low[-1].split();assert int(t[2])==co and int(t[-1])==0
 return (sum(req.values()),qo,co)
pure=tail_family('fixed-cut-one','fixed-cut-one',25);assert pure==(525151,22442,0);print('fixed cross cut plus 26 double rows',pure)
seen={};tab=[literal_eval(l)for l in lines(p/'cut-unit-families.txt')]
for j,(ids,n,m,vr,cap)in enumerate(tab):
 b=f'cut-unit-f{j}'
 if not n:assert m==0;seen[j]=(0,0,0);continue
 for suf in ('-fast','-pointed','-mini',''):
  v=tail_family(b,b+suf,m)
  if v is not None:seen[j]=v;break
print('ordinary-unit exception shapes: closed',len(seen),'of',len(tab),'remaining',sorted(set(range(len(tab)))-set(seen)),'true local sums',tuple(map(sum,zip(*seen.values()))))
qfixed=0;qh=0;hn=0;q4=0;cm=0;incomplete=[]
for f in sorted(p.glob('cut-mixed-*-*.in')):
 st=f.stem
 if len(st.split('-'))!=4 or not all(z.isdigit()for z in st.split('-')[2:]):continue
 t=lines(p/(st+'-ledger.log'));n=int(f.open().readline().split()[-1])
 if not t or not t[-1].startswith('DONE') or len(t)-1!=n:incomplete.append(st);continue
 nc=int(t[-1].split()[-1]);assert int(t[-1].split()[2])==n
 if nc:
  y=lines(p/(st+'-upper.log'));out=p/(st+'-orient.in')
  if not out.exists() or sum(int(l.split()[4])for l in y)!=nc:incomplete.append(st);continue
  n4=sum(int(l.split()[13])for l in y);q4+=n4;assert n4==sum(1 for l in out.open())
  if n4:incomplete.append(st);continue
  hn+=sum(int(l.split()[9])for l in y)
 qfixed+=n;qh+=nc;cm+=1
print('unique original-nonunit fixed-column budgets closed',cm,'of 65; closed labelled S4 orbits',qfixed,'of 453; lattice / mixed quartic / all quartic',qh,hn,q4,'pending',incomplete)
if must:assert len(tab)==len(seen)==20 and cm==65 and qfixed==453 and not incomplete;print('PASS no free pair-hole 27-cover can have actual multiplicity one on q.')
