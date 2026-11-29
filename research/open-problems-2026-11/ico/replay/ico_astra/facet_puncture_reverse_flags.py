from facet_puncture_n31_face import *
import subprocess,tempfile,sys
from itertools import combinations,permutations
from collections import Counter
O=Path('/tmp/ico_punc543');q=[list(map(int,l.split()))for l in(D/'facet10_reduced108.dat').open()];k,step=map(int,sys.argv[1:])if len(sys.argv)>1 else(0,1)
with tempfile.TemporaryDirectory()as td:
 td=Path(td);p=td/'in';e=td/'check';T=list(targets());R=[str(len(T)),*[' '.join(map(str,[len(t),*(sum(1<<z for z in v)for v in t)]))for i,t in T],str(len(q[k::step]))]
 for i in range(k,len(q),step):R+=[' '.join(map(str,[i,*circuits(q[i])]))]
 p.write_text('\n'.join(R)+'\n');subprocess.run(['g++','-std=c++17','-O3',h/'facet_puncture_reverse_flags.cpp','-o',e],check=True);subprocess.run([e,p,'unused'],check=True)
