"""When the primitive deficient normal has gamma=64, every hit lies in x6=0 (the reference label is 7). This fiber is an actual 6-cube: full-rank six-dimensional traces must really avoid the 3D matching diagonal; a deficient one also lies in a second nonzero F2 character zero-fiber. No offmatching cut can be triggered in this singleton case."""
from seven19_triple_loss_lift import *
import json,ctypes
def build():
 P=Path(__file__).resolve().parent;pts=np.array([(s>>np.arange(6))&1 for s in range(64)],dtype=np.int16);O=[]
 for l in (P.parent/'astra_cube6/small/classes.txt').read_text().splitlines():
  d,_,*a=map(int,l.split());aa=np.array(sorted(set(itertools.permutations(a))),dtype=np.int16)[:,:6];m=np.packbits((aa@pts.T)==d,axis=1,bitorder='little').copy().view('<u8').ravel();O.append(m)
 h=np.unique(np.concatenate(O));assert len(h)==223559
 b=np.uint64(sum(1<<s for s in range(1,64)if ((s^(s>>1))&21)==0));G=np.array([sum(1<<s for s in range(64)if not (s&q).bit_count()%2)for q in range(1,64)],dtype=np.uint64);return h,b,G
def scan(h,b,G,y,native):
 wt=np.r_[0,y[:63]];s0=np.arange(256,dtype=np.uint16);s=np.zeros((8,256),dtype='i')
 for i in range(8):
  for j in range(8):s[i]+=wt[8*i+j]*((s0>>j)&1)
 def lam(v):
  m=v.copy().view('u1').reshape(-1,8);return sum(s[i,m[:,i]]for i in range(8))
 m=np.maximum(native,lam(h[(h&b)==0]).max());Z=h[(h&b)!=0]&~b;v=lam(Z);Z=Z[v>m]
 B=np.full(63,m,dtype=int)
 for j,g in enumerate(G):
  if len(Z):B[j]=max(B[j],lam(Z&g).max())
 return B
def run(ty,dr):
 dr=Path(dr);R=atlas(dr/f'{ty}.bin');L=np.array(templates());K=ctypes.CDLL(str(dr/'price.so'));bst=np.empty(65536,dtype='i');ix=bst.copy();I=ctypes.c_void_p;K.price.argtypes=[I,ctypes.c_int,I,I,I];p=lambda a:a.ctypes.data_as(I);Q=json.loads((dr/f'{ty}-virtual/all.json').read_text());ys=np.array(Q['y'],dtype='i');q=json.loads((dr/f'{ty}-rankfiber-res.json').read_text());ids=q['ids'];a=build();h,b,g=a;print('native sixcube',len(h),'full rows avoid diagonal',np.count_nonzero((h&b)==0),flush=True);f=np.array(q['m']);basis=[];q0=[];new=[];Zb=[]
 e=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];s0=np.arange(1,128,dtype='i');d=np.r_[7-sum((s0>>i^s0>>j)&1 for i,j in e),[3]*5]
 for j,y in enumerate(ys):
  K.price(p(R),len(R),p(y),p(bst),p(ix));n0=int(bst[0]);target=d@y-bst[L].astype('int64').sum(axis=1)+n0;b0=Q['m'][j][0];caps=f[ids.index(j)]if j in ids else np.full(127,b0)
  rb=min(b0,caps[63]);q2=np.minimum(rb,scan(h,b,g,y,n0));q0.append(n0);basis.append(target);Zb.append(np.r_[caps[:63],caps[64:],q2]);new.append(q2.tolist())
 Z=np.array(basis)[:,:,None]-np.array(Zb)[:,None,:];print('six-slice native final',int((Z.max(axis=0).min(axis=1)>0).sum()),'exceptions',[(int(i),(np.where(v<=0)[0]+1).tolist())for i,v in enumerate(Z.max(axis=0))if min(v)<=0],flush=True)
 if Z.max(axis=0).min()<=0:return
 B=(Z>0).reshape(len(ys),-1);unknown=np.ones(B.shape[1],dtype=bool);sel=[]
 while unknown.any():
  j=int(np.argmax(B@unknown.astype(int)));assert (B[j]&unknown).any();sel.append(j);unknown&=~B[j]
 pth=Path(__file__).resolve().parent/f'certificate_examples/seven19_triple_loss_{ty}_rank6.json';pth.write_text(json.dumps([[[i,int(ys[j,i])]for i in np.flatnonzero(ys[j]).tolist()]for j in sel],separators=(',',':')));print('good',len(sel),'margin',int(Z[sel].max(axis=0).min()),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
