"""Exact original (not section-only) integer feasibility for ONE four-dimensional template and ONE complete seven-dimensional Walsh profile, retaining the shared type/role transportation. A YES necessarily gives all 127 original hits; a NO price tree is separately replayed with integer maxima. Nothing numerical is counted as NO."""
from seven19_survivor_conflicts import dt
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
from pathlib import Path
import numpy as np,json,sys,time,os
def loadpair(ty,r,t):
 r=Path(r);L=np.load(r/'T13.npy');A=np.memmap(r/f'{ty}16.bin',mode='r',dtype=dt);F,cnt=np.unique(L[t],return_counts=True);ids=np.where(np.isin(A['base'],F))[0];R=A[ids];G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];p=np.arange(1,128,dtype='i');D=np.r_[7-sum((p>>i^p>>j)&1 for i,j in G),[3]*5,[4]*10];bits=np.unpackbits(R['mask'].copy().view('u1').reshape(-1,16),axis=1,bitorder='little')[:,1:];lay=np.array([min(s.bit_count(),8-s.bit_count())-1 for s in range(1,128)]);H=np.column_stack([bits[:,lay==j].sum(axis=1)for j in range(4)]);tab={tuple(map(int,l.split()[:4])):i for i,l in enumerate((r.parent/'base/walsh-q').read_text().splitlines())};ss=np.array([tab[tuple(h)]for h in H]);XX=np.c_[bits,(R['flag'][:,None]>>np.arange(15))&1].astype(np.int8);pr=[[(int(z.split(':')[0]),int(z.split(':')[1]))for z in l.split('|')[1].split()]for l in(r.parent/'p5').read_text().splitlines()];return F,cnt,ids,R,D,ss,XX,pr
def work(ty,dr,sec=2.0):
 r=Path(dr);src=r/f'{ty}-T13-contingency';out=r/f'{ty}-T13-pairtrees';out.mkdir(exist_ok=True);tot={}
 for f in sorted(src.glob('*.json')):
  z=json.loads(f.read_text());t=z['template'];F,cnt,ids,R,D,ss,XX,pr=loadpair(ty,dr,t)
  for p in z['remaining']:
   dst=out/f'{t}-{p}.json'
   if dst.exists()and json.loads(dst.read_text())['st']=='NO':continue
   P,Q=zip(*pr[p]);Z=np.array([ss==h for h in P],dtype=np.int8).T;ok=Z.sum(axis=1)>0;X=np.c_[XX,Z,-Z];M={str(int(h)):X[ok&(R['base']==h)]for h in F};J=dict(options=M,target=np.r_[D,Q,-np.array(Q)].tolist(),profiles=[([],list(zip(F.tolist(),cnt.tolist())))],layers=[]);v=solve(J,0,time.monotonic()+float(sec));st=v['st']
   if st=='NO':test(J,0,v['tree'])
   if st=='yes':
    rr=np.concatenate([ids[ok&(R['base']==h)]for h in F]);v['rows']=[int(rr[k])for k,n in v['wit']for j in range(n)]
   dst.write_text(json.dumps(v,separators=(',',':')));tot[st]=tot.get(st,0)+1;print('verified pair',ty,t,p,'rows',sum(map(len,M.values())),st,v.get('nodes'),flush=True)
 print('batch',tot,flush=True)
if __name__=='__main__':work(*sys.argv[1:])
