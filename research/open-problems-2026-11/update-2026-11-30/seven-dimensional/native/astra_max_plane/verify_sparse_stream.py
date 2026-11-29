"""Read-only replay of an all-orbit high-dimensional negative sparse-support certificate.
Compile two independent native coefficient generators, supplying e.g. /tmp/e-neg and /tmp/e-full as last args."""
import subprocess,sys,json
from pathlib import Path
from fractions import Fraction as F
from math import comb,lcm
Q=json.loads(Path(sys.argv[1]).read_text());N=Q['N'];h=Q['smin'];y=Q['weights'];D=[comb(N,t)for t in range(1,N//2+1)];L=lcm(*D);assert len(y)==len(D) and sum(map(abs,y))*L<2**127;Y=[v*(L//d)for v,d in zip(y,D)];H=sum(F(1,i)for i in range(1,N));assert len(sys.argv)>=3
for prog in sys.argv[2:]:
 a=subprocess.run([prog,str(N),str(h)],text=True,input=' '.join(map(str,Y)),stdout=subprocess.PIPE,check=True);ct,M=map(int,a.stdout.split());assert ct==Q['all_types']and F(M,L)==F(Q['maximum']);gap=F(sum(y)*L,M)-H;assert gap==F(Q['gap'])and gap>0;print('native dimension',N-1,'support≥',h,'verified',ct,'gap',gap,flush=True)
