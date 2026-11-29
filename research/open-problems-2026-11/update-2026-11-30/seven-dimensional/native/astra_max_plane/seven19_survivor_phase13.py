"""Construct a sparse, rigorously replayable complete incidence-price cover of the 13-true-cut face, except the explicit separate terminal profile trees. Cache for speed in discovery only; a fresh geometric price verifier recalculates all maxima."""
from seven19_survivor_assign import build
from pathlib import Path
import numpy as np,sys,json
P=Path(__file__).resolve().parent
def go(ty,dr):
 r=Path(dr);rows,t,m,u,L=build(ty,r);w=np.load(r/f'{ty}-T13-assignprice.npz')['w'];iv=np.zeros(65536,dtype=np.uint16);iv[rows]=np.arange(len(rows));ll=iv[L];n=len(L);tailp=P/f'certificate_examples/seven19_survivor_{ty}_T13_tail.json';tail=set(map(int,json.loads(tailp.read_text())['templates']));live=(1<<n)-1-sum(1<<i for i in tail);sets=[];print('computing exact geometric template price sets',len(w),n,'except',sorted(tail),flush=True)
 for i in range(len(w)):
  bits=np.packbits(t[i]>m[i,ll].sum(axis=1,dtype=np.int64),bitorder='little');sets.append(int.from_bytes(bits.tobytes(),'little'))
 cover=0
 for z in sets:cover|=z
 missing=live&~cover
 print('single capacity phase uncovered after joint tails',missing.bit_count(),flush=True)
 if missing:return
 yy=[];scopes=[]
 while live:
  i=max(range(len(sets)),key=lambda j:(live&sets[j]).bit_count());new=live&sets[i];assert new;raw=new.to_bytes((n+7)//8,'little');take=np.flatnonzero(np.unpackbits(np.frombuffer(raw,dtype=np.uint8),bitorder='little'));scopes.append(np.unique(L[take]).tolist());yy.append([[int(j),int(w[i,j])]for j in np.flatnonzero(w[i])]);live&=~sets[i]
 out=P/f'certificate_examples/seven19_survivor_{ty}_T13.json';out.write_text(json.dumps({'prices':yy,'scopes':scopes},separators=(',',':')));print('sparse exact capacity sets',len(yy),'disjoint terminal templates',len(tail),'full templates',n,flush=True)
if __name__=='__main__':go(*sys.argv[1:])
