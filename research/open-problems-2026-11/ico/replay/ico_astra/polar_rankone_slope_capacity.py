"""Joint common-slope support and per-column capacities, all final comparisons integer. Reductions deliberately use only per-face LP UPPER bounds, not equality of support. Optional relaxed baseline tests when the true per-column exact table is not yet available."""
import numpy as np,json,sys,time
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,csc_matrix,hstack,vstack,eye
from polar_dd_audit import S,here
from refined_cnf import O
from positive_orbits import G
from polar_grid_data import F,fs
from gale_full_vertex_space import ref
from residual_screen import div
def run(D,itmax=100):
 key='_'.join(map(str,D));Y0=json.loads((here/'polar_value_table_full.json').read_text());M=json.loads((here/f'polar_rankone_mod_{key}_p5r3.json').read_text());E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O];m=len(E);n=32
 X=json.loads((here/'polar_value_exact_full.json').read_text());src={};todo=set(E);w=X['w'];t=0
 while todo:
  i,j=min(todo);o={(g[32+i],g[j])for g in G};todo-=o
  for e in o:src[e]=w[t]
  t+=1
 assert t==len(w);W=np.array([src[e]for e in E],dtype=np.int64);cells=np.asarray(E,np.int32);dm=np.array(Y0['demand'],dtype=np.int64);exact=(here/f'polar_value_table_slopew0_{key}.json').exists();rawcap={}
 if exact:
  x=json.loads((here/f'polar_value_table_slopew0_{key}.json').read_text());assert x['demand']==Y0['demand'];rawcap={r:(c,dict(z))for r,c,z in x['rectangles']}
 F0=[(r,c,dict(z))for r,c,z in Y0['rectangles']];ff=[];Foff=[tuple(r)for r in M['faces']];m0=len(F0)
 for r,c in Foff:
  if exact:
   cm,z=rawcap[r];assert not(c&~cm);q={j:v for j,v in z.items()if c>>j&1}
  else:
   q={}
   for i,j in E:
    if r>>i&c>>j&1:q[j]=q.get(j,0)+src[i,j]
  ff.append((r,c,q))
 allF=F0+ff;rr=[];cc=[];vl=[];gmat=np.zeros((len(allF),n),dtype=np.int64)
 for k,(r,c,z)in enumerate(allF):
  e=np.where((np.right_shift(np.uint64(r),cells[:,0].astype(np.uint64))&np.right_shift(np.uint64(c),cells[:,1].astype(np.uint64))&1)!=0)[0];rr.extend([k]*len(e));cc.extend(e.tolist())
  for j,v in z.items():gmat[k,j]=v
 am=csr_matrix((np.ones(len(rr),dtype=np.int8),(rr,cc)),shape=(len(allF),m));Gmat=hstack([am,csr_matrix(gmat/10**6)],format='csr');size=np.r_[np.ones(m),dm/10**6];nn=m+n;vals=F[fs[D[0]]][1];points=[tuple(div(x,F[fs[j]][1])for x in F[fs[j]][0])for j in D];from construct_ico import diff
 t=len(ref([diff(p,points[0])for p in points[1:]])[0]);assert t in (2,3);smin=t+2
 # Only actual symmetries of D; modular family lists may overapproximate. We can safely test every one rather than relying on their covariance.
 P=M['maximal'];qsize=len(P);un=set(range(qsize));weak=[];proof=[];core=set(P[0]).intersection(*map(set,P[1:]))
 pri=sorted(un,key=lambda k:-len(P[k]));big=np.zeros((2,nn+2));big[0,-2:]=[smin,11-smin];big[1,-2:]=[6,5]
 sidep=np.zeros((m0,2));sidep[:,0]=-1
 def solve(z):
  ii=np.r_[np.arange(m0),m0+np.array(z,dtype=np.int32)];sideo=np.zeros((len(z),2));sideo[:,1]=-1
  A=vstack([hstack([Gmat[ii],csr_matrix(np.vstack([sidep,sideo]))]),csr_matrix(big)],format='csc');b=np.r_[np.zeros(len(ii)),np.ones(2)]
  r=linprog(np.r_[-size,0.,0.],A_ub=A,b_ub=b,bounds=(0,None),method='highs');assert r.success,r.message
  v=np.rint(r.x[:-2]*10**8).astype(np.int64);non=v[:m];lambda0=v[m:];charged=10**6*(am@non)+(gmat@lambda0);total=10**6*int(sum(non))+int(dm@lambda0);mp=int(max(charged[:m0]));co=charged[m0:];lim=lambda g:max(smin*mp+(11-smin)*g,6*mp+5*g);return -r.fun,v,total,mp,co,lim
 obj,v,tot,mp,co,lim=solve(sorted(core));print('D',D,'combining original support and',('golden-certified'if exact else 'coarse binary') ,'value columns, smin',smin,'of 6; shared core',len(core),'maximal residual direction families',qsize,'best numerical core admission ratio',obj,flush=True)
 if tot<=lim(max(co[list(core)])):print('WEAK all directions contain a fractional common core; no strict result implied',flush=True);return
 for it in range(itmax):
  if not un:break
  if it:
   k=next(k for k in pri if k in un);obj,v,tot,mp,co,lim=solve(P[k])
  else:k=-1
  ids=[]
  for i in un:
   c=int(max(co[P[i]]));b=lim(c)
   if tot>b:ids.append(i)
  if k in un and k not in ids:weak.append(k);un.remove(k)
  un.difference_update(ids);proof.append({'w':v.tolist(),'excluded':ids});print('it',it,'k',k,'numerical lower',obj,'new exact discharged slope supersets',len(ids),'weak',len(weak),'unknown',len(un),flush=True)
  if (it+1)%8==0 or not un:(here/f'polar_rankone_modcaps_{key}.json').write_text(json.dumps({'D':D,'exacttable':exact,'proofs':proof,'weak':weak,'unknown':sorted(un)},separators=(',',':'))+'\n')
 print('cumulative exact excluded modular-slope supersets',qsize-len(un)-len(weak),'/',qsize,'without ordinary branch-and-bound',flush=True)
if __name__=='__main__':run(tuple(map(int,sys.argv[1:5])),int(sys.argv[5])if len(sys.argv)>5 else 100)
