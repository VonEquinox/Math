"""Minimal verification entrance for the complete new nested-source capacity. '--deep' replays terminal DRATs on rebuilt fixed native row matrices. '--run-94' also recomputes all geometric source menus. Never uses a facet merely valid on the small auxiliary hull."""
import sys,subprocess
from pathlib import Path
from verify_original_nineteen_intermediate import verify
from original18_six_native_nested import data
from fractions import Fraction
h=Path(__file__).resolve().parent
def main():
 sys.argv.append('--both');verify()
 for i in [0,1]:
  B=data(i);assert len(B)==32-i and len(B[0])==18
  for suff in ['.log','_replay.log']:
   t=(h/('original18_six_nested_'+str(i)+suff)).read_text();assert 's VERIFIED'in t and 'PASS jointly certified eleven-label exclusion 1'in t
  if '--deep'in sys.argv:subprocess.run([sys.executable,h/'original18_six_native_nested.py',str(i),'--replay'],check=True)
 for s in ['0','1']:
  assert 'at 47 orbits'in(h/f'original18_five_second_menus_{s}.log').read_text()
 if '--run-94'in sys.argv:subprocess.run([sys.executable,h/'verify_original_nineteen_intermediate.py','--run-94','--both'],check=True)
 print('PASS nested width11 with 32 extendible original rows only (one variable row discarded for second model) and 94+94 complete real five-defect geometry. No <=18-point subset of a 4D intermediate may contain all P; in particular c<=s+11.',flush=True)
if __name__=='__main__':main()
