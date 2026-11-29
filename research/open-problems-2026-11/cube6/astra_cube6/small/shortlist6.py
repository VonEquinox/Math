from pathlib import Path
import sys,numpy as np
k,mode=map(int,sys.argv[1:3]);g=Path(f'six{k}-col{mode}')
ii=[(int(p.stem[1:]),np.load(p)) for p in g.glob('*.npy')];ii.sort(key=lambda a:len(a[1]));print(len(ii),sum(1 for i,v in ii if len(v)),max(len(v) for _,v in ii))
open(f'six{k}-lp{mode}.in','w').writelines(' '.join(map(str,[i,len(v)]+list(v)))+'\n' for i,v in ii)
