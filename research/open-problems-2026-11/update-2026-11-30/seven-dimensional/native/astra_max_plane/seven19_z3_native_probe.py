"""Independent constructive/UNSAT-probe using native libz3 finite-domain pseudo-Boolean constraints. Raw SAT solutions are rechecked on original points; UNSAT is a pointer to future independently replayable proof, not by itself counted as a closed published graph."""
import ctypes as c, json,sys,time,re
from pathlib import Path
import numpy as np
from seven19_bulk_orbit_prices import get
class SMT:
 def __init__(self):
  self.lib=L=c.CDLL('/lib/x86_64-linux-gnu/libz3.so.4')
  for nm,args,t in [('Z3_mk_config',[],c.c_void_p),('Z3_mk_context',[c.c_void_p],c.c_void_p),('Z3_eval_smtlib2_string',[c.c_void_p,c.c_char_p],c.c_char_p)]:
   f=getattr(L,nm);f.argtypes=args;f.restype=t
  self.ctx=L.Z3_mk_context(L.Z3_mk_config())
 def call(self,s):return self.lib.Z3_eval_smtlib2_string(self.ctx,s.encode()).decode()
def eval_(j,orig,sec,variant):
 J=get(j);k=json.loads((Path(j).parent/'ids').read_text()).index(orig);e,pr=J['profiles'][k];o=[np.asarray(J['options'][str(i)],dtype=np.int16)for i,n in pr];W=np.concatenate(o);q=np.array([n for i,n in pr]);G=np.concatenate([np.full(len(v),i,dtype=int)for i,v in enumerate(o)]);D=np.array(J['target']);P=len(J['layers']);A=np.c_[W,-W[:,:P]].T;d=np.r_[D,-D[:P]-np.array(e)[J['layers']]];U=q[G].copy();inds=[np.where(G==i)[0]for i in range(len(q))]
 assert P==127 and J['point_groups']==[[i]for i in range(1,128)]
 for it in range(4):
  M=np.stack([A[:,ix[U[ix]>0]].max(axis=1)for ix in inds],axis=1);budget=M@q-d;assert min(budget)>=0;H=U.copy()
  for vv,row,room in zip(M,A,budget):
   z=vv[G]-row;U=np.minimum(U,np.where(z>0,room//np.maximum(1,z),100))
  if np.array_equal(H,U):break
 ok=U>0;A=A[:,ok];G=G[ok];U=U[ok];ii=[np.where(G==g)[0]for g in range(len(q))];m=len(U);serial=0;vs=[];out=[f'(set-option :timeout {int(sec*1000)})','(set-option :sat.threads 1)',f'(set-option :sat.random_seed {variant+7})','(set-logic QF_FD)']
 for cap in U:
  ql=[]
  for a in range(cap):
   name='a'+str(serial);serial+=1;out.append(f'(declare-const {name} Bool)')
   if a:out.append(f'(assert (=> {name} {ql[-1]}))')
   ql.append(name)
  vs.append(ql)
 def pb(terms,req,equal=False):
  if not terms:assert req==0;return
  co,nn=zip(*terms)
  if all(x==1 for x in co):
   if equal:out.append(f'(assert ((_ at-most {req}) {" ".join(nn)}))')
   if req>0:out.append(f'(assert ((_ at-least {req}) {" ".join(nn)}))')
  else:out.append(f'(assert ((_ {"pbeq"if equal else "pbge"} {req} {" ".join(map(str,co))}) {" ".join(nn)}))')
 for g,ids in enumerate(ii):pb([(1,l)for a in ids for l in vs[a]],int(q[g]),True)
 Z={}
 for col,r in zip(A,d):
  mn=np.array([col[ind].min()for ind in ii]);r=int(r-mn@q);coef=col-mn[G]
  if r<=0:continue
  z=np.gcd.reduce(coef);r=(r+z-1)//z;coef=np.minimum(coef//z,r);ky=coef.astype(np.int16).tobytes();Z[ky]=max(r,Z.get(ky,0))
 for ky,r in Z.items():
  co=np.frombuffer(ky,dtype=np.int16);pb([(int(co[a]),l)for a in np.flatnonzero(co)for l in vs[a]],int(r))
 ctx=SMT();stmt='\n'.join(out);print('native origin',orig,'typed orientations',m,'unary vars',serial,'PB',len(Z),'bytes',len(stmt),flush=True);t=time.monotonic();z=ctx.call(stmt+'\n(check-sat)');print('Z3',orig,z.strip(),'elapsed',round(time.monotonic()-t,2),flush=True)
 if z.strip()=='sat':
  raw=ctx.call('(get-value ('+' '.join(l for a in vs for l in a)+'))');res={l:b=='true'for l,b in re.findall(r'\((a\d+) (true|false)\)',raw)};v=np.array([sum(res[n]for n in h)for h in vs]);assert np.min(A@v-d)>=0 and all(v[y].sum()==q[g]for g,y in enumerate(ii));X=W[ok,:P].T@v+7-D[:P];assert min(X)>=7;print('REAL hitting array',X.tolist(),flush=True);p=Path(j).parent/f'native-actual-{orig}.json';p.write_text(json.dumps(dict(ids=np.flatnonzero(v).tolist(),values=v[v!=0].tolist(),hits=X.tolist())))
if __name__=='__main__':eval_(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])if len(sys.argv)>4 else 0)
