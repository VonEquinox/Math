from verify_polar_rankone_six import h,run
import tempfile,sys,subprocess,os
from pathlib import Path
def main():
 if '--full'in sys.argv:run([sys.executable,'verify_polar_four_trees.py','--joint'])
 run(['g++','-O3','-std=c++17','gamma_fooling.cpp','-o','/tmp/ico_gfool2']);run(['cc','-O2',h.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o','/tmp/ico_drattrim'])
 from concurrent.futures import ThreadPoolExecutor
 def part(i):return run([sys.executable,'polar_ranktwo_four_ordinary.py',i,4,'--replay'],text=True,capture_output=True).stdout
 with ThreadPoolExecutor(max_workers=4)as ex:o=list(ex.map(part,range(4)))
 expected=[(135,22),(150,50),(120,28),(90,61)]
 for i,(s,(phys,n))in enumerate(zip(o,expected)):
  ls=s.splitlines();print(ls[-1],flush=True);assert ls[-1]==f'FINAL REPLAY {i} 4 physical {phys} maximal geometries {n} all certificates {n}'and sum(w.startswith('INDEPENDENT REPLAY PASS')for w in ls)==n
 print('PASS 495 physical four-subsets, all 161 extremal actual signed-line support/magnitude cases, independent proof check. Total polar residual rank two implies at most THREE physically rank-two local blocks.',flush=True)
if __name__=='__main__':main()
