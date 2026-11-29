"""Cold reproduce the coarse necessary 5D multigraph catalogue and its one omission."""
from pathlib import Path
from itertools import permutations
import sys,subprocess
import numpy as np
from seven19_five_hull_guard import E,P,D

def main(work):
    W=Path(work);W.mkdir(exist_ok=True,parents=True)
    exe=W/'build-native-coarse'
    src=Path(__file__).with_name('five17_coarse_graph_atlas.cpp')
    subprocess.run(['c++','-std=c++17','-O2',src,'-o',exe],check=True)
    r=W/'tuple-catalogue.tsv'
    with r.open('w')as o:
        subprocess.run([exe],stdout=o,check=True)
    raw=np.loadtxt(r,dtype='i4')
    assert len(raw)==941629 and len(np.unique(raw[:,0]))==941629
    x=np.array([list(map(int,z.split()[2:]))for z in(D/'mg-7-17.txt').read_text().splitlines()],dtype='i4')
    M=np.array([[P[E.index(tuple(sorted((p[i],p[j]))))]for i,j in E]for p in permutations(range(6))],dtype='i4')
    inherited=np.unique((x@M.T).ravel())
    assert len(inherited)==941569 and not len(np.setdiff1d(inherited,raw[:,0]))
    d2={(0,3),(0,4),(0,5),(1,2)}
    d1=set((i,j) for i in (1,2) for j in (3,4,5))
    omitted=np.unique(np.array([2*int(e in d2)+int(e in d1)for e in E],dtype='i4')@M.T)
    assert len(omitted)==60 and np.array_equal(omitted,np.setdiff1d(raw[:,0],inherited))
    print('PASS 941629 complete coarse labels, 1951 inherited graph orbits, exactly the single hand-ruled-out 14-cut graph omitted',flush=True)

if __name__=='__main__':
    main(sys.argv[1])
