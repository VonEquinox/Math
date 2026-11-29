"""Integer replay of every pooled ray used to remove three-nonunit six-cube
strata. Input before proposed prices is the integer-only 2128-cut box table.
Does not trust warm solver statuses or the lists it generated. Only explicitly
closed root certificates are excluded. Raw instance regenerated separately."""
from pathlib import Path
import numpy as np,json,collections
import sys
N=int(sys.argv[1]);lo=int(sys.argv[2]);hi=int(sys.argv[3]);fn=sys.argv[4];
P=Path(__file__).parent;s=json.loads((P/'sig6-7.json').read_text());T=np.array(s['types']);tx={tuple(t):i for i,t in enumerate(T)};nu=(T@np.array([10,2,1])<60);Q={int(e):np.array(q,dtype=np.int32) for e,q in s['options'].items() if q};F={}
for l in open(P/fn):
 g,n,*o=map(int,l.split());assert len(o)==n;F[g]=set(o)
D={};GE={}
for l in open(P/'six7.graphs'):
 g,m,e,_,n,*d=map(int,l.split());GE[g]=e;D[g]=np.array(d,np.int32)
closed={int(l.split()[0]) for l in open(P/'six7-feas0.log') if ' cert 1 ' in l}
m=np.fromfile(P/'nonedge.bin','<u8');A=np.stack([(m>>i)&1 for i in range(63)],axis=1).astype(np.int32);V=[s for s in range(1,128) if s.bit_count()<=3]
Tobs=np.stack([np.sum(A[:,[i for i,s in enumerate(V) if s.bit_count()==l]],axis=1) for l in (1,2,3)],axis=1);ct=np.array([tx.get(tuple(t),-1) for t in Tobs]);ex={}
for l in open(P/'warm7.ids.w'):
 g,*y=map(int,l.split());ex.setdefault(g,[]).append(y)
first=after=missing=0
for ln in (P/'boxes7.ids').open():
 g,na,nb,*before=map(int,ln.split());
 if g in closed or not before:continue
 opts=Q[GE[g]];b=np.array(before,int);w=51-opts[b]@(60-T@np.array([10,2,1]));b=b[(opts[b][:,nu].sum(axis=1)==N)&(w>=lo)&(w<=hi)];first+=len(b)
 if not len(b):continue
 pool=P/f'pool7-24/g{g}.json';ys=(json.loads(pool.read_text())['integer_duals'] if pool.exists() else [])+ex.get(g,[])
 Y=np.array(ys,dtype=np.int32)
 if Y.size:
  assert int(Y.min())>=0 and 63*int(Y.max())*18<2**31
  ids=np.load(P/f'six7-col1/g{g}.npy');ids=ids[ct[ids]>=0];order=np.argsort(ct[ids],kind='stable');ids=ids[order];gr,off=np.unique(ct[ids],return_index=True)
  y0=Y@D[g];W=np.zeros((len(T),len(Y)),np.int32);W[gr]=np.maximum.reduceat(A[ids]@Y.T,off,axis=0)
  b=b[(opts[b]@W>=y0).all(axis=1)]
 after+=len(b);un=set(b.tolist())-F.get(g,set());missing+=len(un)
 if un:print('BUG: missing graph',g,sorted(un),flush=True)
print('nonunit window',N,(lo,hi),'after fixed scalar boxes',first,'after all available replayed nonnegative integer directions',after,'not covered by original exhaustive family',missing);assert not missing
