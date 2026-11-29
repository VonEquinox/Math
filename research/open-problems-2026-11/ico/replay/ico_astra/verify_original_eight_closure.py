"""Rebuild from original 151,197-ID universe using the full collection of per-ID tests,
not subtraction of two headline counts; check terminal 529 individually and report alternate DFS separately."""
from collections import Counter
from pathlib import Path
import sys
h=Path(__file__).resolve().parent
def done(mask):
 A=set()
 for f in h.glob(mask):
  for l in f.read_text().splitlines(keepends=True):
   t=l.split()
   if l.endswith('\n') and t and t[0].startswith('eightr_') and t[-1]=='NONE':A.add(int(t[0].split('_')[1]))
 return A
def getids(p):return set(map(int,(h/p).read_text().split()))
def filtered(p):return {int(t[0])for l in(h/p).open()if(t:=l.split())and t[1]=='1'}
def main(deep):
 U=set(range(151197));last=getids('eight_0727_remaining.dat');assert len(last)==529;G=done('eight_geometry_focus0705_?.log');T=done('eight_twin_terminal_?.log');R=last-(G|T);print('Certified exact last-run result on the frozen 529: first run',len(G&last),'independent reverse circuit order',len(T&last),'union remaining',len(R),flush=True)
 if deep:
  from verify_eight_complete3_union import run
  A,R0=run();assert R0==U-A;print('Rebuilt pre-existing union directly from integer root data and native assignments, currently',len(R0),'undischarged.',flush=True)
  f='eight_axis_nearfull27.dat';assert 'PASS exact source-shore native contact budget independently' in(h/'eight_axis_nearfull27.log').read_text();A|=filtered(f)
  for name,log,m in [('eight_virtual_nearfull','eight_virtual_nearfull.log',40),('eight_virtual_18only5','eight_eighteen_five_transfer.log',39),('eight_virtual_real19','eight_physical19_virtual_check.log',0)]:
   X=filtered(name+'.dat')&filtered(name+'_alternate.dat');assert len(X)==m and 'two weak-order enumerations'in(h/log).read_text();A|=X
  for f,log,s in [('eight_18five_axis_ids.dat','eight_eighteen_five_transfer.log','signed/raw 4313 all representatives excluded 2'),('eight_shared_mark_fully_excluded_ids.dat','eight_shared_mark_cores.log','PASS independently certified all 428'),('eight_hall_merged_exclusions.dat','eight_independent_hall_kuhn.log','raw obstructed by exact Hall alone'),('eight_all_lex_twice_excluded.dat','eight_all_lex_augmented.log','row differences with fuller known geometry 0')]:assert s in(h/log).read_text();A|=getids(f)
  A|=getids('eight_real19_8axis.dat');A|=T
  print('Independent union ledger directly on each of 151,197 IDs, no old residual file trusted: union unique',len(A),'remaining',len(U-A),flush=True);assert R==U-A
 print('Eight-direction original P six-dimensional branch only. Remaining',len(R),'excluded',len(U)-len(R),'of',len(U),'terminal not declared merely because OPEN.',flush=True)
 if not R:print('PASS no unrestricted-by-symmetry 6D 11-vertex Q with 8 real projective directions cutting out original P. This does not settle XC, the six-dimensional polar shore, or original nine through eleven directions.',flush=True)
 return R
if __name__=='__main__':main('--full-ledger'in sys.argv)
