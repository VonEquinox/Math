"""Deterministic selection; adjacent disjoint index ranges never read a later appended replacement proof."""
from pathlib import Path
import sys,hashlib,json
from collections import Counter
P=Path(__file__).resolve().parent;R=P.parent
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
rr=lambda f:[list(map(int,l.split()))for l in (R/f).read_text().splitlines()]
A=rr('p15global.in');N=rr('p15-necessary.in');U=rr('p14-hard-up.in');F=json.loads((R/'p15-shadow-select.json').read_text());I=rr('p15-shadow-rest.in')[8:];assert len(A)==276 and len(I)==8938
kl=lambda z:(*z[1:5],*z[-7:-4],z[-3])
def find(f,word,id,end):
 lines=[l for l in (R/f).read_text().splitlines()if (a:=l.split())[:2]==[word,str(id)]and a[-2:]==end];assert len(lines)>=1;return lines[0]
assert {q[0]for q in N}==set(map(int,F));assert {q[0]for q in A}==set(range(276))
profile=['profile\tpartition\tsource\tsource_row_sha256'];C=Counter()
for q in A:
 id=q[0];ix=str(id)
 if q[4]:cl='A-single-positive';src='all-positive-single-low.log';l='TOTAL 3103 4387 0 0 0 0';assert l in (R/src).read_text().splitlines()
 elif q[2] in(7,14)and q[3]in(0,5):cl='B-mixed';src='GLOBAL_BUDGET_EXCLUSIONS_ZH.md';l='';assert (R/src).exists()
 else:
  f=F[ix];a=f[0]
  if a=='fixed':cl='D-native';src=f[1];l=find(src,'QUERY',id,['SAT','0'])
  elif a=='free':
   cl='C-general';uid,src=f[1:];assert kl(q)==kl(next(t for t in U if t[0]==uid));l=find(src,'KEY',uid,['sat','0'])
  else:assert a=='not-yet';cl='E-real-shadow';src='p15-shadow-rest.in';l='';assert any(t[1]==id for t in I)
 C[cl]+=1;profile.append('\t'.join([ix,cl,src,digest(l)]))
assert list(map(C.get,['A-single-positive','B-mixed','C-general','D-native','E-real-shadow']))==[66,20,40,118,32]
ranges=[(0,2600,'p15-shadow-rest'),(2600,3000,'p15-shadow-gaplook'),(3000,4200,'p15-shadow-midlook'),(4200,6500,'p15-shadow-tailfast'),(6500,8790,'p15-shadow-taillook'),(8790,8938,'p15-last148')]
raw=['index\tgraph\tprofile\tmark1\tmark2\tnodes\tsource\tsource_row_sha256'];total=0
for a,b,fn in ranges:
 src=fn+'.log';D={};sn=0
 for s in (R/src).read_text().splitlines():
  v=s.split()
  if not v or not v[0].isdigit() or not a<=int(v[0])<b:continue
  i=int(v[0]);g,q,m=I[i][:3];u,w=I[i][3+m:5+m];assert i not in D and (g,q,u,w)==tuple(map(int,[v[2],v[4],v[6],v[7]]))and v[-2:]==['status','EXHAUSTED'];n=int(v[v.index('nodes')+1]);assert n>0;D[i]='\t'.join(map(str,[i,g,q,u,w,n,src,digest(s)]));sn+=n
 assert set(D)==set(range(a,b));raw.extend(D[i]for i in range(a,b));total+=sn
 print(a,b,src,sn)
for fn,ls in [('15-profile-registry.tsv',profile),('15-mark-registry.tsv',raw)]:
 ss='\n'.join(ls)+'\n'
 if '--write' in sys.argv:(P/fn).write_text(ss)
 assert (P/fn).read_text()==ss
 print(fn,len(ls)-1,'sha256',digest(ss))
print('PASS static partition',dict(C),'8938/8938 signed marked systems, nodes under the explicitly fixed selector:',total)
