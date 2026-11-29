"""Independent k=4, m=10 lower check via a full optimal five-dimensional restriction, not harmonics. Uses this project's earlier complete enumerated 10-plane optimal 5D covers. CLI takes actual 6D maximum masks and original five-dimensional chart folder."""
from pathlib import Path
import sys,os,json
p=Path(__file__).resolve().parent;s=Path(sys.argv[2]).resolve();os.environ.update(CLIFTON_OUTPUT=str(s),CLIFTON6_CATALOG=str(Path(sys.argv[1]).resolve()))
src=(s/'lift5.py').read_text().split("if __name__=='__main__':")[0];old='d0=np.array([4]*31+[3]*32,dtype=np.int64)';assert old in src;src=src.replace('def solve(G):','def solve(G,q):').replace(old,'d0=np.full(63,4,dtype=np.int64);d0[q-1]=0')
exec(src);C=charts();assert len(C)==50;rows=[];n=0;total=0
for i,a in enumerate(C):
 G=groups(a)
 for j in range(5):
  q=(1<<5)|(1<<j);yes,nodes=solve(G,q);assert not yes,(i,j,yes);n+=1;total+=nodes;rows.append((i,j,nodes))
 print('pointed optimum',i,'5 compatible other short labels fully excluded',rows[-5:],flush=True)
assert n==250;print('PASS G(4)>=11 via all complete five-dimensional pointed optima and all possible off-section marked coordinates. cases',n,'integer nodes',total)
