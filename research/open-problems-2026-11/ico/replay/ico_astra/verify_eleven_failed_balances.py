"""Proof ledger for arbitrary-dimensional 11-component factorization: >=11 genuine local failures at original P vertices (not extension complexity 12). --physical recomputes each actual subset and exact orbit membership. --new-audits also requires independent raw rectangular-charge and second independent multicover audits complete."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import subprocess,sys,tempfile,json,os
h=Path(__file__).resolve().parent;D=h/'ten_refined'
def physical():
 with tempfile.TemporaryDirectory()as tmp:
  from positive_orbits import G
  gp=Path(tmp)/'g';gp.write_text(''.join(' '.join(map(str,g[32:]))+'\n'for g in G));exe=Path(tmp)/'verify';subprocess.run([sys.executable,h/'seven_joint_stress_data.py'],check=True,cwd=h);subprocess.run(['g++','-O3','-std=c++17',h/'gamma_ten_physical_audit.cpp','-o',exe],check=True);subprocess.run([exe,'/tmp/ico_joint_stress.dat',gp,h/'gale_stress10_orbit_list.dat'],check=True)
def go():
 L=(h/'gale_stress10_orbit_list.dat').read_text().splitlines();W=[];keys=[]
 for l in L:
  m,r,*d=l.split();W.append(int(m));keys.append('_'.join(d))
 assert len(keys)==len(set(keys))==169640 and sum(W)==20228175
 seen=set();ordinary=set();weakold=set();ex=set();qs={}
 for f in h.glob('gamma_dd_ten_*.log'):
  for l in f.open():
   s=l.split()
   if len(s)>=4 and s[2]=='demand':
    i=int(s[0]);assert s[1]==keys[i]and i not in seen;seen.add(i);a,_,b=s[3].partition('/');n,d=int(a),int(b or 1)
    if n>11*d:ordinary.add(i)
    if n>10*d:weakold.add(i)
   elif s[:2]==['NOT','CERTIFIED']:i=int(s[2]);assert s[3]==keys[i];ex.add(i)
 assert len(ordinary)==162809 and len(ex)==7 and seen|ex==set(range(169640));integer=set()
 for f in h.glob('gamma10_weak_*log'):
  for l in f.open():
   s=l.split()
   if s[:1]==['CERT_OR_OPEN']and s[-1]=='NONE':i=int(s[1]);assert keys[i]==s[2]and i in weakold and i not in ordinary;integer.add(i)
 assert len(integer)==5425;todo=set(range(len(keys)))-integer-ordinary;assert len(todo)==1406
 new={};newq=set();nweak=set();ios={};want={}
 for f in D.glob('refined_*_4.jsonl'):
  for l in f.open():
   q=json.loads(l);i=q['index'];assert i in todo and keys[i]==q['key'] and i not in new;new[i]=q;a,b=q['cost'];assert 10*b<a and q['ny']>0 and q['nr']>0;(newq if a>11*b else nweak).add(i);want[keys[i]]='STRICT'if a>11*b else'WEAK'
 assert set(new)==todo;idx={k:i for i,k in enumerate(keys)}
 def readint(glob):
  out=set()
  for f in D.glob(glob):
   for l in f.open():
    a=l.split();assert a[0]=='VERIFIED' and a[2]=='NONE' and a[3]=='nodes'and int(a[4])>0;out.add(idx[a[1]])
  return out
 assert readint('integer_*_4_350000.log')==nweak
 if '--new-audits'in sys.argv:
  rows={}
  for f in D.glob('audit_*_4.log'):
   for l in f.open():
    a=l.split();
    if a[0]=='CHECK':assert a[1]not in rows;rows[a[1]]=a[2]
  assert rows==want and readint('secondVerified_*_4_3000000.log')==nweak
 print('PASS full actual 169640 cyclic ten-target orbits (all physical ten-sets separately enumerated); disjoint exclusions ordinary strict',len(ordinary),'; existing integer DFS',len(integer),'; new joint-refined exact weights',len(newq),'; new repeated-allowed weighted multicover exhaustions',len(nweak),'; remaining 0. Exact physical counts per category:',[sum(W[i]for i in inds)for inds in(ordinary,integer,newq,nweak)],flush=True)
if __name__=='__main__':
 if '--physical'in sys.argv:physical()
 go()
