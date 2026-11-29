from orient_dual import *
def cut():
 H,C=candidates();P=json.loads((here/'orient_dual_proof.json').read_text());z=next(i for i,(h,t)in enumerate(H)if h==P['fixed'][0]);K=[q for q,w in P['weights']];old=np.array([w for q,w in P['weights']],dtype=np.int64)
 D=np.array([len(q)for q in K])-hits(C[z][0],K);ids=[i for i in range(len(H))if i!=z];Gs=[np.array([hits(r,K)for r in C[i]],dtype=np.int64) for i in ids];mass=np.array([H[i][1]for i in ids]);X=np.concatenate(Gs)
 def F(w):return D@w-sum(H[i][1]*max(y@w)for i,y in zip(ids,Gs))
 rng=np.random.default_rng(11);best=old.copy();bg=F(best);print('start',np.count_nonzero(best),bg,flush=True)
 for sh in range(35):
  w=old.copy()
  if sh:w=np.rint(w/np.exp(rng.uniform(2,6))).astype(np.int64)
  if F(w)<=0:continue
  # Select next dropped term that best preserves positivity, occasionally use a smaller random subset for another local optimum.
  v=[y@w for y in Gs];Q=int(D@w);cur=Q-int(sum(t*max(y)for t,y in zip(mass,v))); 
  while True:
   nz=np.flatnonzero(w);pick=rng.choice(nz,size=min(len(nz),[1500,60,40,25][sh%4]),replace=False)
   scores=Q-D[pick]*w[pick]-sum(t*(p[:,None]-Y[:,pick]*w[pick]).max(axis=0)for t,p,Y in zip(mass,v,Gs))
   h=np.argmax(scores)
   if scores[h]<=0:
    if len(pick)<len(nz):
     pick=nz;scores=Q-D[pick]*w[pick]-sum(t*(p[:,None]-Y[:,pick]*w[pick]).max(axis=0)for t,p,Y in zip(mass,v,Gs));h=np.argmax(scores)
    if scores[h]<=0:break
   j=pick[h];Q-=D[j]*w[j]
   for p,Y in zip(v,Gs):p-=Y[:,j]*w[j]
   w[j]=0
  if np.count_nonzero(w)<np.count_nonzero(best):
   best=w.copy();o=P.copy();o['weights']=[[q,int(w0)]for q,w0 in zip(K,best)if w0];o['other_caps']=[int(max(Y@best))for Y in Gs];o['demand']=int(D@best);o['capacity']=int(mass@o['other_caps']);(here/'orient_dual_compact.json').write_text(json.dumps(o)+'\n');print('compact',np.count_nonzero(best),o['demand'],o['capacity'],flush=True)
if __name__=='__main__':cut()
