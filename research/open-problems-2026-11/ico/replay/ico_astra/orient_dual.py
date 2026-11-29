"""Exact conditioned-orbit certificate for an unrestricted collection of labels with one prescribed integer histogram, when its orientation average alone is blind."""
from near_symmetric_support import *
from reflection_search import G
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,hstack,vstack
import numpy as np
from collections import Counter
def candidates():
 H=json.loads((here/'orbit_hist_feasible.json').read_text());rr=np.load(here/'rectangle_orbit_counts.npz')['reps'];cs=[]
 for i,t in H:
  a,b,sz=map(int,rr[i]);r=sorted({(action(g,a),action(h,b))for g,h in Gtab});assert len(r)==sz;cs.append(r)
 return H,cs
def build():
 desc=[(e,)for e in E];pairs=[((0,3),(1,6)),((0,4),(24,20)),((0,3),(2,2)),((1,4),(24,12)),((0,3),(6,2)),((0,3),(1,27)),((0,3),(6,6)),((0,3),(2,24)),((0,3),(16,15)),((0,3),(8,10)),((0,3),(16,21)),((0,4),(8,20)),((0,1),(9,6)),((0,4),(24,12)),((0,3),(6,20)),((0,1),(24,2)),((0,4),(1,6))]
 for (i,j),(a,b)in pairs:
  assert sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0
  desc+=sorted({tuple(sorted(((g[i],g[32+j]),(g[a],g[32+b]))))for g in G})
 return list(dict.fromkeys(desc))
def hits(R,K):
 a,b=R;return [any((a>>i)&(b>>j)&1 for i,j in c)for c in K]
def run():
 H,C=candidates();K=build();X=[np.asarray([hits(v,K)for v in r],dtype=np.int16)for r in C];d=np.asarray([len(c)for c in K]);print('K',len(K),'hist',H,flush=True)
 for z,(hid,t)in enumerate(H):
  if t!=1:continue
  D=d-X[z][0];ids=[i for i in range(len(H))if i!=z];G0=[X[i]for i in ids];mass=np.array([H[i][1]for i in ids]);F=np.vstack(G0);tix=np.repeat(np.arange(len(ids)),[len(g)for g in G0]);B=csr_matrix((-np.ones(len(tix)),(np.arange(len(tix)),tix)),shape=(len(tix),len(ids)));A=vstack([hstack([csr_matrix(F),B]),csr_matrix(np.r_[np.zeros(len(d)),mass][None,:])]);res=linprog(np.r_[-D,np.zeros(len(ids))],A_ub=A,b_ub=np.r_[np.zeros(len(tix)),1.],bounds=(0,None),method='highs');assert res.success;w=np.rint(np.maximum(res.x[:len(d)],0)*100000).astype(np.int64);caps=[int(max(foo@w))for foo in G0];total=int(D@w);rhs=int(mass@caps);nz=np.flatnonzero(w);print('fixed histogram type',hid,'max fractional',round(-res.fun,7),'exact demand/capacity',total,rhs,'terms',len(nz),flush=True)
  if total>rhs:
   out=dict(histogram=H,fixed=[hid,C[z][0]],other_types=[H[i]for i in ids],other_caps=caps,demand=total,capacity=rhs,weights=[[K[int(i)],int(w[i])]for i in nz]);(here/'orient_dual_proof.json').write_text(json.dumps(out)+'\n');return
if __name__=='__main__':run()
