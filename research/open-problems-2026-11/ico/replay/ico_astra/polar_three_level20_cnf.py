"""Uniform all-real certificates on the unique genuine three-level balanced20 slope ray. A retained canonical endpoint has positive affine height A+uB; a missing degree-one endpoint forces the native target S_j itself to lie in the actual section. The 20 resulting columns at the maximal omitted pair are required simultaneously. Use real quadratic sign tests for determinants and joint half capacities, uniformly on the whole open interval, not a sampled approximation."""
from polar_three_level20_uniform import *
from refined_cnf import encode
from folded_nine_oracle import ca
U=(1,0)
from itertools import combinations
from pathlib import Path
import subprocess,tempfile,gzip,hashlib,sys
def main(mode,secs=180,rep=False):
 mother=mode.endswith('_mother');domain_tag=mode;mode=mode.removesuffix('_mother');V,E,mx,t0=affine();assert mx==[40];r=40;I=[j for j,p in enumerate(E)if any(r>>a&1 for a in p)];assert len(I)==2;columns=[p for i,p in enumerate(V)if not r>>i&1]+[(tuple(x[j]for x in S),(O,)*30)for j in I];assert len(columns)==20
 # Maps [lo,hi] to w>=0 via u=(lo+hi*w)/(1+w); on finite intervals all columns are multiplied by 1+w. 'point0' uses u=0. 'all' uses u=w. Transforms all entries uniformly without restricting possible factorizations.
 ival={'all':(0,None),'point0':(0,0),'early':(0,1),'late':(1,None),'near':(0,Q(1,4)),'mid':(Q(1,4),1),'far':(1,4),'tail':(4,None)};lo,hi=ival[mode];mat=[[None]*20 for _ in range(30)]
 for j,(A,B)in enumerate(columns):
  for i,(a,b)in enumerate(zip(A,B)):
   e=add(a,mul((lo,Q(0)),b));f=O if mode=='point0'else b if hi is None else add(a,mul((hi,Q(0)),b));mat[i][j]=(e,f)
 if mother:
  from polar_three_level20_mother import use
  mat=use(mat,V,mode)
 m,n=len(mat),20;P=[(i,j)for i in range(m)for j in range(n)if mat[i][j]!=(O,O)];B=[[U if mat[i][j]!=(O,O)else O for j in range(n)]for i in range(m)]
 con=[[q for q,(x,y)in enumerate(P[:t])if B[i][y]==O or B[x][j]==O]for t,(i,j)in enumerate(P)];fin=str(len(P))+'\n'+'\n'.join(' '.join(map(str,[i,len(c),*c]))for i,c in enumerate(con));ans=subprocess.run(['/tmp/ico_gfool2','12','7500000'],input=fin,capture_output=True,text=True,check=True).stdout.split();anchor=[P[int(v)]for v in ans[3:]];assert all(B[i][y]==O or B[x][j]==O for(i,j),(x,y)in combinations(anchor,2))
 def gram(c,d):return (mul(c[0],d[0]),add(mul(c[1],d[0]),mul(c[0],d[1])),mul(c[1],d[1]))
 def cert(x):
  a,b,c=x;A,B,C=map(sign,x)
  if C<0 or A<0:return -1
  if C==0:
   if B<0:return -1
   return 1 if A or B else 0
  if B>=0:return 1
  q=sign(sub(mul((4,0),mul(a,c)),mul(b,b)));return q
 with tempfile.TemporaryDirectory(prefix='p20triple')as dd:
  tx=Path(dd);ba=tx/'b';base=encode(B,11,ba,anchor,True,True,False);s=ba.read_bytes().split(b'\n',1);nv,nc=map(int,s[0].split()[2:]);extra={};F=[];k=range(11)
  def v(tag,i,j,l):
   z=(tag,i,j,l)
   if z not in extra:extra[z]=nv+len(extra)+1
   return extra[z]
  def cl(*q):F.append(q)
  for i,j in P:
   for l in k:
    cl(-base['t',i,j,l],v('hi',i,j,l));cl(-v('hi',i,j,l),v('mid',i,j,l))
    for t in k:
     if t!=l:cl(-v('hi',i,j,l),-v('mid',i,j,t))
  direct=over=hal=0
  for (i,j),(x,y)in combinations(P,2):
   if i==x or j==y or B[i][y]==O or B[x][j]==O:continue
   p=gram(mat[i][j],mat[x][y]);q=gram(mat[i][y],mat[x][j]);n0=cert(tuple(sub(a,b)for a,b in zip(p,q)))
   if n0==1:
    direct+=1
    for l in k:cl(-base['t',i,j,l],-base['t',x,y,l])
    continue
   n2=cert(tuple(sub(add(a,a),b)for a,b in zip(p,q)))
   if n2<0:continue
   over+=n2==1;hal+=n2==0;tag='hi'if n2 else'mid'
   for l in k:
    for a,b in ((i,y),(x,j)):cl(-base['t',i,j,l],-base['t',x,y,l],v(tag,a,b,l))
  cnf=(f'p cnf {nv+len(extra)} {nc+len(F)}\n').encode()+s[1]+''.join(' '.join(map(str,t))+' 0\n'for t in F).encode();sha=hashlib.sha256(cnf).hexdigest();f=tx/'c';p=tx/'d';f.write_bytes(cnf);tp=h/f'polar_20_three_uniform_{domain_tag}';j=tp.with_suffix('.json');g=tp.with_suffix('.gz');print('ALL-REAL three-level domain',mode,'native targets',I,'anchors',anchor,'necessary direct/strict-half/weak-half values',direct,over,hal,'sha',sha,flush=True)
  if rep:assert json.loads(j.read_text())['sha']==sha;p.write_bytes(gzip.decompress(g.read_bytes()));code=20
  else:code=subprocess.run([ca,'-q','-t',str(secs),f,p],capture_output=True).returncode
  print('physical fixed endpoint matrix uniform',mode,'solver',code,flush=True)
  if code==20:
   o=subprocess.run(['/tmp/ico_drattrim',f,p],check=True,capture_output=True,text=True).stdout;assert 's VERIFIED'in o
   if not rep:g.write_bytes(gzip.compress(p.read_bytes(),2));j.write_text(json.dumps(dict(mode=mode,sha=sha))+'\n')
   print('PASS DRAT of true continuous three-level endpoint domain',mode,flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),'--replay'in sys.argv)
