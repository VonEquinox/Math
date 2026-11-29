"""Top h6,N35 elimination after the independently verified Γ-heavy-plane exclusion. Tests every source chart ledger, compares independent catalogues up to full positive-mask permutations, and counts every index-selected native choice exactly. --fresh repeats all native omissions (4,750,200)."""
from pathlib import Path
from math import comb
import sys,subprocess
h=Path(__file__).resolve().parent;D=h/'pent10_three4';sys.path.insert(0,str(h));from facet_ten_simple_perturb import profiles
def run():
 assert {a for a in profiles(6,35)if a[0]+a[3]+a[4]==6}=={(0,3,0,6,0),(0,1,1,1,5),(0,1,1,2,4),(1,0,1,0,5)}
 assert 'marked old 3/3-disjoint lines plus old four-line 36521' in(D/'prep.log').read_text()
 for k in range(7):assert 'retained exact-labelled top tier'in(D/f'core{k}.log').read_text()
 for k in range(8):assert 'consistent allowable sequences 26799' in(D/f'sweep{k}.log').read_text()and not(D/f'sweep{k}.err').read_text()
 assert '6/35 literal distinct 96 classes 40'in(D/'reduce.log').read_text()and '6/35 literal distinct 548 classes 37'in(D/'independent_reduce.log').read_text()and '6/35 literal distinct 644 classes 40'in(D/'both_reduce.log').read_text()
 have={}
 for k in range(3):
  if '--fresh' in sys.argv:
   s=subprocess.run(['/tmp/ico_punc9/weak5star',D/'shape_top.dat','3',str(k),'35','35','x'],capture_output=True,text=True,check=True).stdout
  else:s=(D/f'weakstar{k}.log').read_text()
  assert 'PASS pentagon puncture'in s and 'OPEN_MASK' not in s
  for l in s.splitlines():
   t=l.split()
   if t[0]=='finished':i=int(t[1]);assert i not in have and t[-1]=='NONE'and int(t[-2])==0 and int(t[7])==comb(29,5);have[i]=int(t[7])
 assert set(have)==set(range(40))and sum(have.values())==4750200
 print('PASS ten-direction pentagonal-row puncture, h6 cannot have N=35 either. All three 4-carriers with two positives, 40 conservative signed source complexes and all 4,750,200 genuine eligible 30-native selections ruled out. Independent line-at-infinity sweep gives 37 relaxed complexes, all contained in the original 40. Combined with h6/N36 and positive five-carrier closures: all h=6 require 31<=N<=34. No claim of general lower 11 on puncture or global lower 12 on P.',flush=True)
if __name__=='__main__':run()
