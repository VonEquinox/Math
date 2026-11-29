"""Ledger audit for no cut triangle in an 18-plane seven-cover (no timeouts as negatives).
Not a new execution of the mathematical filters/LP. --replay-last independently
restarts the final six exact coupled-sheet cases (NO stored proof results read).
"""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,subprocess,tempfile,os
import numpy as np
P=Path(__file__).resolve().parent;os.chdir(P)
def key(p,n=None):
 s={};z=0
 for l in open(p):
  a=l.split(None,2);k=(int(a[0]),int(a[1]));assert k not in s,(p,k);s[k]=a[2];z+=1
 if n is not None:assert len(s)==n,(p,len(s),n)
 return s
def keys(p,n):return set(key(p,n))
def lg(f,term):a=Path(f).read_text();assert term in a and 'WITNESS' not in a,(f,term);return a
def dom(stage,F,T,n,m,phrase):
 a=keys(F,n);b=keys(T,m);assert b<=a;lg(stage,phrase);return b
def groups(f):return {int(l.split()[0]) for l in open(f)}
def tree(I,pp,with_n=0):
 a=key(I);q={};assert not [p for p in Path(pp).glob('s*.log') if 'WITNESS' in p.read_text()]
 for p in Path(pp).glob('s*.log'):
  for l in p.open():
   u=l.split()
   if 'opt' not in u:continue
   k=int(u[0]),int(u[2]);assert k not in q and u[u.index('yes')+1]=='0';q[k]=u[u.index('closed')+1]=='1'
 assert set(q)==set(a);o=keys(Path(pp)/'open.in',with_n);assert o=={k for k,v in q.items() if not v};return o
G={int(v[0]):int(v[1]) for l in open('six7.graphs') if(v:=l.split())};E=list(combinations(range(7),2));T=[sum(1<<E.index(z) for z in combinations(t,2)) for t in combinations(range(7),3)];qt={g for g,m in G.items() if any(m&t==t for t in T)};closed={int(l.split()[0]) for l in open('six7-feas0.log') if ' cert 1 'in l};assert len(G)==579 and len(qt)==474 and len(closed)==272
imp=key('all-tri7-group.in',204);assert {i for i,j in imp}==qt-closed
for (g,o),l in imp.items():
 a=list(map(int,l.split()));assert o==0 and a[:2]==[1,0] and a[3]==len(a)-4 and a[2]==18-G[g].bit_count();assert set(a[4:])==set(map(int,np.load(f'six7-col1/g{g}.npy')))
f=dom('all-tri7-f.log','all-tri7-group.in','all-tri7-f.in',204,199,'TOTAL 204 -> 199');marks={}
for l in open('all-tri7-split.log'):
 g,pi,b1,b2,c=map(int,l.split());assert g not in marks and G[g]&T[pi]==T[pi] and b1==b2;marks[g]=(b1,c)
assert set(marks)=={i for i,j in f};c=Counter(i for i,j in keys('all-tri7-split.in',59813));assert c==Counter({i:b for i,(_,b) in marks.items()});assert sum(a for a,b in marks.values())==69812
dom('all-tri7-split4.log','all-tri7-split.in','all-tri7-split4.in',59813,57152,'TOTAL 59813 -> 57152')
x=dom('all-tri7-flatmixed.log','all-tri7-split4.in','all-tri7-flatmixed.in',57152,50824,'TOTAL 57152 -> 50824')
covered=set();rep=set();ext=set()
for l in open('tri7-canonical.in.orbits'):
 g,j,n,go,*mem=map(int,l.split());assert j==min(mem) and len(set(mem))==n and len(mem)==n;v={(g,i) for i in mem};av=x&v;assert not(covered&av);covered|=av
 if go:assert av==v;rep.add((g,j))
 else:assert av!=v;ext|=av
assert x==covered and rep==keys('tri7-canonical.in',29712) and len(ext)==30
dom('tri7-canon1.log','tri7-canonical.in','tri7-canon1.in',29712,23781,'TOTAL 29712 -> 23781')
dom('tri7-canon2.log','tri7-canon1.in','tri7-canon2.in',23781,13973,'TOTAL 23781 -> 13973')
tree('tri7-canon2.in','tri7-mixed50',2065)
dom('tri7-m50-forced.log','tri7-mixed50/open.in','tri7-m50-forced.in',2065,1281,'TOTAL 2065 -> 1281')
dom('tri7-m50-join.log','tri7-m50-forced.in','tri7-m50-join.in',1281,172,'TOTAL 1281 -> 172')
last=tree('tri7-m50-join.in','tri7-mixed500',6);assert last=={(17,255),(17,950),(76,106),(76,177),(87,147),(174,147)}
dom('tri7-m500-join.log','tri7-mixed500/open.in','tri7-m500-join.in',6,0,'TOTAL 6 -> 0')
print('PASS ledger all 474/579 triangle roots split 270 previously closed + 204/307 exceptional; rigorously no untouched labeled template or unclosed/positive solver key. 69,812 -> 59,813 -> 57,152 -> 50,824 -> 29,712 -> 23,781 -> 13,973 -> 2,065 -> 1,281 -> 172 -> 6 -> 0.')
if '--replay-last'in sys.argv:
 with tempfile.TemporaryDirectory() as w:
  w=Path(w);subprocess.run(['c++','-O3','-std=c++17','sheet_elimination.cpp','-o',w/'ex'],check=True);z=subprocess.run([w/'ex','six7','tri7-mixed500/open.in',w/'open.in','all-tri7-split.log','120000','200','1000'],check=True,capture_output=True,text=True);assert 'TOTAL 6 -> 0' in z.stdout and not(w/'open.in').read_text();print(z.stdout.strip())
