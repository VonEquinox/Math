"""Uniform invariant weight certificates after fixing the *union* of missing axes across all labels; geometric normalization does not impose symmetry."""
from even_size import *
from itertools import combinations
def perm_axes(P,side):
 pos={i:k for k,(i,j)in enumerate(P) for i in (i,j)};per=sorted({tuple(pos[g[side*32+i]]for i,j in P)for g in G});return per
def all_masks(P,side):
 U=(1<<len(P));per=perm_axes(P,side);rep=[None]*U
 for m in range(U):
  if rep[m]is not None:continue
  I=[i for i in range(len(P))if m>>i&1];r={sum(1<<p[i]for i in I)for p in per};assert m==min(r)
  for k in r:rep[k]=m
 return rep
def start(side,maxsize=3):
 rr=np.load(RFILE)['reps'];Z=np.load('/tmp/ico_mid_all.npy');PP,II,ss,V,mem=prepare();D=np.r_[np.load(RFILE)['sizes'],2*ss];P=[road,vc][side];reps=all_masks(P,side);rc=np.array([reps[sum(1<<u for u,(i,j)in enumerate(P)if not(a>>i&1 or a>>j&1))]for a in (int(q[side])for q in rr)],dtype=int);out=[]
 for m in range(1,maxsize+1):
  opts=[u for u,x in enumerate(reps)if u==x and int(u).bit_count()==m];cnt=0;mins=100.;openlist=[]
  for idx,T in enumerate(opts):
   legal={0};h=T
   while h:legal.add(reps[h]);h=(h-1)&T
   sel=np.flatnonzero(np.isin(rc,tuple(legal)));C=Z[sel];res=linprog(-D,A_ub=C,b_ub=np.ones(len(C)),bounds=(0,None),method='highs');assert res.success;val=-res.fun;mins=min(mins,val)
   if val<=11+.00001:openlist.append(T);continue
   w=res.x
   for scale in (10,100,1000,10000,1000000):
    v=np.floor(w*scale+.5).astype(np.int64);nz=np.flatnonzero(v)
    if not len(nz):continue
    bd=int((C[:,nz]@v[nz]).max());dem=int(D@v)
    if dem>11*bd:break
   assert dem>11*bd;cnt+=1
   terms=[([E[x]for x in mem[i-10][0]]if i>=10 else[orbs[i][2][0]],int(v[i]))for i in nz]
   out.append(dict(side=side,T=T,m=m,demand=dem,maxload=bd,terms=terms))
  print('side',side,'common exception size',m,'geometric orbits',len(opts),'excluded',cnt,'remaining',openlist,'weakest LP',mins,flush=True);(here/f'even_common_duals{side}.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':start(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 3)
