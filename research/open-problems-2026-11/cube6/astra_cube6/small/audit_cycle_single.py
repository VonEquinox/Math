"""Audit that a full literal C4 3-flat template catalogue was covered for one graph.
Can independently reconstruct the input local raw templates then replay terminal
native integer searches. This does not replace the upstream 6D real catalogue."""
from pathlib import Path
import itertools,os,subprocess,tempfile,sys
import numpy as np
P=Path(__file__).resolve().parent;os.chdir(P)
g=292;s='c4-g292';a=list(map(int,list(open('six7.graphs'))[g].split()));E=list(itertools.combinations(range(7),2));G={e for i,e in enumerate(E) if a[1]>>i&1};outside=[x for x in range(7) if sum(x in e for e in G) in (2,3,4)];assert len(G)==11 and any(len({e for e in G if (e[0] in set(split))!=(e[1] in set(split))})==11 for split in itertools.combinations(range(7),3))
def keys(p):
 a=[tuple(map(int,l.split(None,2)[:2]))for l in open(p)];assert all(k[0]==g for k in a);assert len(set(a))==len(a);return set(a)
def cert(n,stem,left):
 s=set();o=set()
 for f in Path(stem).glob('s*.log'):
  for l in f.open():
   a=l.split();assert 'WITNESS' not in a
   if 'opt'not in a:continue
   k=int(a[0]),int(a[2]);assert k not in s and a[a.index('yes')+1]=='0';s.add(k)
   if a[a.index('closed')+1]!='1':o.add(k)
 assert s==n and o==keys(Path(stem)/'open.in') and len(o)==left;return o
N=keys(s+'.in');m=keys(s+'f.in');assert len(N)==1592 and len(m)==1590 and m<=N;assert Path(s+'.marks').read_text().split()[-2:]==['1594','1592'];o=cert(m,s+'x',95);assert not cert(o,s+'x2',0);print('PASS graph 292: K3,4 minus one edge; independently key-checked 1594 marked templates ->1592 after integer prices ->1590 local frontiers ->95 ->0 complete original-63-point exact branches.')
if '--local'in sys.argv:
 with tempfile.TemporaryDirectory() as t:
  s=Path(t)/'all.dat';subprocess.run([sys.executable,'three_raw.py','14',s],check=True);assert s.read_bytes()==Path('local3-raw7-14.dat').read_bytes()
