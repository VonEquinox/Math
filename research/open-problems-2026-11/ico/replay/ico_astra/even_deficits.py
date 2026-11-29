"""Unrestricted number of labels that must omit some opposite-axis group; positive integer certificate from orbit weighted loads."""
from even_refined_weights import *
def study():
 rr=np.load(RFILE)['reps'];ct=np.load(RFILE)['counts'].astype(np.int64);D=np.load(RFILE)['sizes'];eta=(9,34,2,0,0,0,0,0,0,0);lv=ct@eta;dem=sum(D*eta);sf=np.array([full(int(a),road)for a,b,w in rr]);sv=np.array([full(int(b),vc)for a,b,w in rr]);P=np.array(E,dtype=np.int64);x=json.loads((here/'even_refined_dual0.json').read_text());edge=[];eidx={e:i for i,e in enumerate(E)}
 for ps,w in x['terms']:
  v=list({tuple(sorted(eidx[g[i],g[32+j]]for i,j in ps))for g in G});edge.append((np.array(v,dtype=np.int32),w))
 lf=[]
 for a,b,c in rr:
  hit=((a>>P[:,0])&(b>>P[:,1])&1).astype(np.bool_);lf.append(sum(w*np.any(hit[h],axis=1).sum()for h,w in edge))
 lf=np.array(lf);d0=780
 for u in range(2):
  for v in range(2):
   ok=(sf==u)&(sv==v)
   if np.any(ok):print('row-complete, col-complete',u,v,'orbits',sum(ok),'max loads of two duals',int(max(lf[ok])),int(max(lv[ok])),flush=True)
 for l,f,du in [(lf,sf,d0),(lv,sv,dem)]:
  ma=max(l[f]);mb=max(l[~f]);print('simple count incomplete >=',(du-11*ma+mb-ma-1)//(mb-ma),'capacities',int(ma),int(mb),flush=True)
 return rr,ct,sf,sv,lf,lv
if __name__=='__main__':study()
