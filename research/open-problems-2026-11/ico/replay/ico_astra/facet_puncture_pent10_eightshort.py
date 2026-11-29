"""The source-only sharp 10-distinct-direction geometric count and its 108 positive-support complexes do not depend on deleting a triangle vs pentagon; repeat the physical step on 12 TRUE pentagonal cap strata, not the triangular eight, without forcing eight protected native deficiencies. This is conditional on at least eight available positive short circuits, not on all 10-direction cases."""
from pathlib import Path
import sys,subprocess
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];O=Path('/tmp/ico_punc9');P=h/'puncture10'
from facet_puncture_pent9_n31 import targets5
def run():
 F=[t for v,t in targets5()];src=[]
 for l in (P/'facet10_reduced108.dat').open():
  from facet_puncture_n31_face import circuits
  a=list(map(int,l.split()));C=circuits(a);assert len(C)==31 and sum(x.bit_count()==3 for x in C)==8;src.append(C)
 assert len(src)==108
 dst=O/'pent10eight31.dat'
 with dst.open('w')as f:
  print(len(F),file=f)
  for t in F:print(len(t),*[sum(1<<v for v in u)for u in t],file=f)
  print(len(src),file=f)
  for i,t in enumerate(src):print(i,*t,file=f)
 for k in range(4):subprocess.run([O/f'p9_31late{k}',dst,'x'],check=True)
if __name__=='__main__':run()
