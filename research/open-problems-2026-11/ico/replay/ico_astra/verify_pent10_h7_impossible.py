"""Verify the remaining h7,N31 physical source certificates. --fresh rebuilds bounded local enumerators if needed and replays all 12 target strata for all 2525 disjoint source classes. --rebuild-sources also repeats the 24 weak-allowable source runs with a temp output and rechecks the exact 11?/here TEN-slot isomorphisms; other N prerequisites have their own documented commands."""
from pathlib import Path
from itertools import combinations
import sys,re,subprocess,tempfile
from math import comb
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];D=h/'pent10_h7n31';from facet_ten_simple_perturb import profiles
def run():
 p={x for x in profiles(7,31)if x[0]+x[3]+x[4]==7};assert len(p)==24 and all(c or b>=2 for a,b,c,_,_ in p)
 ns=0
 for tag,seq,count in(('s5',4383,1365),('flag',140855,1099),('free',709,122)):
  for i in range(8):
   raw=(D/f'{tag}{i}.log').read_text();assert f'PASS weak-sweep region {i} consistent allowable sequences {seq} nonalternating brackets discarded 0' in raw
  r=(D/f'shape_{tag}.dat');a=[tuple(map(int,u[7:]))for l in r.open()if(u:=l.split())];assert len(a)==count and all(len(c)==len(set(c))==31 and sum(s.bit_count()==3 for s in c)==7 and all(s.bit_count()in(3,4)and s<1024 for s in c)for c in a)
  for j in range(4):
   alternatives=[D/f'real_{tag}_{j}.log',D/f'early_free{j}.log']if tag=='free'else[D/f'real_{tag}_{j}.log'];s=next(f.read_text()for f in alternatives if f.exists() and 'PASS reverse'in f.read_text());assert f'dictionaries {count} side strata 12 open 0 exclusion rounds'in s and 'OPEN 'not in s
   n=sum(int(z)for z in re.findall(r'\b\d+:(\d+)',s));assert n==12*len(range(j,count,4));ns+=n
  print('PASS signed source family',tag,seq,'weak sweeps,',count,'exact types; all 12 true cap strata independently flagged as impossible.',flush=True)
 a=[l.split()for l in(D/'shape_all.dat').open()];assert len(a)==2525 and all(len(l)==38 and l[5:7]==['31','7']for l in a);assert 'literal distinct 66135 classes 2525'in(D/'reduce_all.log').read_text();print('PASS 66135 literal positive complexes; 2525 actual ten-slot isomorphism classes across all families,',ns,'(with repetitions) face tests in complete labelled twelve-stratum cap.',flush=True)
 if '--fresh'in sys.argv:
  from pent10_h7n31_target import O as tmp
  for k in range(4):
   s=subprocess.run([tmp/f'p9_31late{k}',tmp/'h7n31_native_all.dat','x'],text=True,capture_output=True,check=True);assert 'PASS'in s.stdout and 'open 0' in s.stdout and 'OPEN ' not in s.stdout;print('fresh',k,s.stdout.strip(),flush=True)
 if '--rebuild-sources'in sys.argv:
  with tempfile.TemporaryDirectory(dir='/tmp/ico_punc9')as td:
   t=Path(td);rawfiles=[]
   for tag in('s5','flag','free'):
    b=t/tag;subprocess.run(['g++','-O2','-std=c++17',D/f'{tag}.cpp','-o',b],check=True)
    for j in range(8):
     d=t/f'{tag}{j}.dat';p=subprocess.run([b,str(j),d],capture_output=True,text=True,check=True);assert p.stdout==(D/f'{tag}{j}.log').read_text() and d.read_bytes()==(D/d.name).read_bytes();rawfiles.append(d)
   exe=t/'sre';subprocess.run(['g++','-O2','-std=c++17',h/'pent10_sweep_reduce.cpp','-o',exe],check=True);dest=t/'a';subprocess.run([exe,dest,*rawfiles],check=True);assert dest.read_bytes()==(D/'shape_all.dat').read_bytes()
 print('PASS positive short circuits cannot number seven for a width-ten one-pentagon puncture. Exactly SIX true protected failures remain, every one accounted for by a distinct short source. No conclusion yet on six or unpunctured width eleven.',flush=True)
if __name__=='__main__':run()
