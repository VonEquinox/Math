import json,sys,subprocess
from pathlib import Path
from math import lcm,comb
from fractions import Fraction as F
P=Path(__file__).parent
J=json.loads(Path(sys.argv[1]).read_text());N=J['N'];H=sum(F(1,i)for i in range(1,N));D=[comb(N,t)for t in range(1,N//2+1)];L=lcm(*D);y=J['weights'];W=[c*(L//d) for c,d in zip(y,D)];assert max(map(abs,W))*max(D)*N<2**127 or sum(map(abs,y))*L<2**127
s=subprocess.run([sys.argv[2] if len(sys.argv)>2 else '/tmp/sparsedual',str(N),str(J['smin'])],input=' '.join(map(str,W)),text=True,stdout=subprocess.PIPE,check=True);ct,M=map(int,s.stdout.split());gap=F(L*sum(y),M)-H;print('dimension',N-1,'all candidate types',ct,'exact gap',gap,flush=True)
if gap>0:
 J.update(dict(all_types=ct,maximum=str(F(M,L)),gap=str(gap)));(P/'certificate_examples'/f'sparseStream_N{N}_s{J["smin"]}_no.json').write_text(json.dumps(J,separators=(',',':'))+'\n')
