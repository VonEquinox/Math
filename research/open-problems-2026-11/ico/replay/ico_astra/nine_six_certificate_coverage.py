"""Set-level coverage, never sum overlapping exclusions or count PARTIAL, LIMIT and RELAXED states. Live run prints current (nonfrozen) tally."""
from pathlib import Path
import json
from collections import Counter
h=Path(__file__).resolve().parent;D=h/'nine_intersect'
J=json.loads((D/'triangle_pencil_candidates.json').read_text());A=set(J['shape_all']);B={int(l)for l in(D/'closed_square2211_ids.dat').open()};assert len(A)==369 and len(B)==2046 and not(A&B)
assert 'all 36 strict' in(D/'triangle_independent.log').read_text();assert 'PASS all 306' in (D/'square2211_ind_geometry.log').read_text()
for k in range(4):assert 'PASS independent labelled eleven-role demand' in(D/f'square2211_indq{k}.log').read_text()
S2=set()
if (D/'closed_square42222_ids.dat').exists():
 assert 'PASS' in (D/'square42222_inda0.log').read_text() and 'PASS' in(D/'square42222_indaR1.log').read_text()and 'PASS' in(D/'square42222_ind_geom.log').read_text()
 S2=set(map(int,(D/'closed_square42222_ids.dat').read_text().split()));assert len(S2)==229 and not S2&(A|B)
S3=set()
if (D/'closed_square22split_ids.dat').exists():
 assert all('PASS' in (D/f'square22split_budgetR{k}.log').read_text() and 'PASS' in (D/f'square22split_ind{k}.log').read_text()for k in range(2)) and 'PASS' in (D/'square22split_ind_geom.log').read_text();S3=set(map(int,(D/'closed_square22split_ids.dat').read_text().split()));assert len(S3)==321 and not S3&(A|B|S2)
C=set();P=set();W=set();T=set();I=set()
for f in [*D.glob('six[PRT]_?.log'),*D.glob('sixInv_?.log')]:
 for l in f.open():
  t=l.split()
  if not t or not t[0].startswith('nineD_')or t[-1]!='NONE':continue
  j=int(t[0].split('_')[1]);C.add(j);(W if f.name.startswith('sixR')else T if f.name.startswith('sixT')else I if f.name.startswith('sixInv')else P).add(j)
N0={}
for f in (D/'signed11_needed.dat',):
 if f.exists():
  for l in f.open():
   i,m=map(int,l.split());N0.setdefault(i,set()).add(m)
pending={i:set(m)for i,m in N0.items()}
for f in [*D.glob('signedRun?.log'),*D.glob('signedLightRun?.log'),*D.glob('signedDeepRun?.log'),*D.glob('signedReverse?.log')]:
 for l in f.open():
  if not l.split() or l.split()[-1]!='NONE':continue
  _,i,m=l.split()[0].split('_');i,m=int(i),int(m)
  if i in pending and m in N0[i]:pending[i].discard(m)
ZS={i for i,p in pending.items()if not p}
FS={}
if (D/'forced_singles_needle.dat').exists():
 FS={tuple(map(int,x.split()))for x in (D/'forced_singles_needle.dat').open()}
NS=set()
for f in D.glob('singlesExact*.log'):
 for l in f.open():
  t=l.split()
  if not t or t[-1]!='NONE':continue
  _,i,m=t[0].split('_'); e=(int(i),int(m));assert e in FS
  NS.add(e[0])
C|=NS
R=set(range(3387))-(A|B|S2|S3|C|ZS);assert len((A|B|S2|S3|C|ZS|R))==3387;print('PASS fixed original 9 true projective directions / six native collinear triples / all-nonzero two pure doubles; 3387 exact dictionaries; disjoint structure families',len(A),len(B),len(S2),len(S3),'native primary NONE',len(P),'strict-all-label native node certificates NONE',len(W),'raised threshold NONE',len(T),'inverse source NONE',len(I),'forced singleton full-source NONE',len(NS),'all positive-signed subset cases closed',len(ZS),'collected distinct extra',len((C|ZS)-A-B-S2-S3),'all unique excluded',3387-len(R),'unresolved',len(R))
