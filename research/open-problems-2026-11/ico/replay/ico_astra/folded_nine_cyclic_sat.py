"""All nine labelled candidate factors with one common REAL rank-at-most-two planar quotient, encoded without fixing an unsupported permutation of a chosen chart. Positive minimal circuits are precisely zero singletons / opposite tied pairs / alternating triples in one total pre-order of unoriented slopes. Combined with exact physical data, true support private entries and optional joint half-capacity. Solver timeout is always OPEN."""
from folded_nine_oracle import h,ca,DATA
from refined_cnf import load,O,encode,sign,mul,sub
from itertools import combinations,permutations
from pathlib import Path
import tempfile,subprocess,hashlib,sys,gzip,json
def go(si,whole,half,secs,rep=False):
 B=load(True);B=B if not si else list(zip(*B));m,n=len(B),len(B[0]);d=DATA[si];E=d['extreme'];ff=d['surface'];P=[(i,j)for i in range(m)for j in range(n)if B[i][j]!=O]
 C=[[b for b,(x,y)in enumerate(P[:a])if B[x][j]==O or B[i][y]==O]for a,(i,j)in enumerate(P)];st=str(len(C))+'\n'+'\n'.join(' '.join(map(str,[i,len(l),*l]))for i,l in enumerate(C))
 out=subprocess.run(['/tmp/ico_gfool2','10','7500000'],input=st,capture_output=True,text=True,check=True).stdout.split();anc=[P[int(x)]for x in out[3:]];assert all(B[i][y]==O or B[x][j]==O for(i,j),(x,y)in combinations(anc,2));tag=f'folded_universal_cyclic_{si}_{whole}_{half}'
 with tempfile.TemporaryDirectory(prefix='fold9arr')as tx:
  p=Path(tx);base=p/'b';v0=encode(B,9,base,anc,True,False,True);s=base.read_bytes().split(b'\n',1);nv,nc=map(int,s[0].split()[2:]);D={};F=[];L=range(9)
  def v(*k):
   if k not in D:D[k]=nv+len(D)+1
   return D[k]
  def cl(*a):F.append(a)
  def iffand(a,*z):
   for x in z:cl(-a,x)
   cl(a,*(-i for i in z))
  def iffor(a,*z):
   for x in z:cl(a,-x)
   cl(-a,*z)
  z=[v('zero',i)for i in L];g=[v('sign',i)for i in L];u={(i,j):v('lt',i,j)for i in L for j in L if i!=j}
  for i,j in combinations(L,2):cl(-u[i,j],-u[j,i])
  for i,j,k in permutations(L,3):
   cl(-u[i,j],-u[j,k],u[i,k]);cl(u[i,j],u[j,k],-u[i,k]) # transitivity and negative transitivity
  for i in L:
   cl(*[-z[j]for j in range(i)],z[i],g[i]);
   for j in L:
    if i==j:continue
    cl(-z[i],z[j],u[i,j]);cl(-z[i],-z[j],-u[i,j]);cl(*[-z[k]for k in range(i)],z[i],z[j],-u[j,i])
  ALL=[w for n0 in(1,2,3)for w in combinations(L,n0)];P0={}
  for w in ALL:
   a=v('pos',w);P0[w]=a
   if len(w)==1:iffand(a,z[w[0]]);continue
   case=[]
   if len(w)==2:
    i,j=w
    for s0 in(-1,1):
     t=v('twosign',w,s0);iffand(t,-z[i],-z[j],-u[i,j],-u[j,i],s0*g[i],-s0*g[j]);case.append(t)
   else:
    for i,j,k in permutations(w):
     for s0 in(-1,1):
      t=v('threesign',i,j,k,s0);iffand(t,-z[i],-z[j],-z[k],u[i,j],u[j,k],s0*g[i],-s0*g[j],s0*g[k]);case.append(t)
   iffor(a,*case)
  for j in E:
   us=[]
   for w in ALL:
    e=v('rep',j,w);us.append(e);cl(-e,P0[w])
    for k in L:cl(-e,v0['b',j,k]if k in w else -v0['b',j,k])
   cl(*us)
  for j in set(range(n))-set(E):
   for w in combinations(L,5):cl(*[-v0['b',j,k]for k in w]) # dimension-one true face -> at most 4 raw labels, NOT a forced extreme circuit
  if whole:
   for w in ALL:
    a=P0[w];t=[v('rawface',w,i)for i in range(m)]
    for i,q in enumerate(t):iffand(q,*[-v0['a',i,k]for k in w])
    ch=[v('rawloc',w,b)for b in ff];cl(-a,*ch)
    for b,x in zip(ff,ch):
     for i,r in enumerate(t):cl(-x,r if b>>i&1 else-r)
  else:
   # Only in the sparse-only relaxation: one may enlarge row supports for fixed true sparse columns. Private facts that survive enlargement remain necessary. No fixed/full raw-vertex membership imposed in this mode.
   for k in L:
    for i in range(m):cl(v0['a',i,k],*[v0['b',j,k]for j in range(n)if B[i][j]==O])
  if half:
   for i,j in P:
    for k in L:cl(-v0['t',i,j,k],v('hi',i,j,k));cl(-v('hi',i,j,k),v('mid',i,j,k))
    for k in L:
     for q in L:
      if k!=q:cl(-v('hi',i,j,k),-v('mid',i,j,q))
   for (i,j),(x,y)in combinations(P,2):
    if i==x or j==y or B[i][y]==O or B[x][j]==O:continue
    a=mul(B[i][j],B[x][y]);b=mul(B[i][y],B[x][j]);t=sign(sub((2*a[0],2*a[1]),b))
    if t<0 or sign(sub(a,b))>0:continue
    htag='hi'if t else'mid'
    for k in L:
     for i0,j0 in ((i,y),(x,j)):cl(-v0['t',i,j,k],-v0['t',x,y,k],v(htag,i0,j0,k))
  T=(f'p cnf {nv+len(D)} {nc+len(F)}\n').encode()+s[1]+''.join(' '.join(map(str,l))+' 0\n'for l in F).encode();sha=hashlib.sha256(T).hexdigest();print('universal labelled cyclic true small shore',si,'whole',whole,'half',half,'anchors',len(anc),'vars clauses sha',nv+len(D),nc+len(F),sha,flush=True);cf=p/'f';pf=p/'proof';cf.write_bytes(T);target=h/(tag+'.gz')
  if rep:assert json.loads((h/(tag+'.json')).read_text())['sha']==sha;pf.write_bytes(gzip.decompress(target.read_bytes()));code=20
  else:
   res=subprocess.run([ca,'-q','-t',str(secs),'-w',str(p/'sol'),cf,pf],capture_output=True);code=res.returncode
  print('universal cyclic result',code,flush=True)
  if code==20:
   res=subprocess.run(['/tmp/ico_drattrim',cf,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in res
   if not rep:target.write_bytes(gzip.compress(pf.read_bytes(),2));(h/(tag+'.json')).write_text(json.dumps(dict(sha=sha,anc=anc))+'\n')
   print('PASS full nine-label small-shore exclusion',si,whole,half,flush=True)
  elif code==10:
   a=(p/'sol').read_text();(h/(tag+'.sol')).write_text(a);z0={int(i)for l in a.splitlines()if l.startswith('v ')for i in l[2:].split()if int(i)>0};print('RELAXED true circuit supports only (not a numeric realization)',[[k for k in L if v0['b',j,k]in z0]for j in range(n)],flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:5]),rep='--replay'in sys.argv)
