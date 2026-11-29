"""Joint sixth-unit posterior lower quotas for exact fixed native cutoff matrices. A private diagonal pair in label l forces each cross share >=rho; threshold t/6 conditional inclusions share a per-cell, all-eleven-label integer budget six. Strict>half and weak>=half are kept separately. No inference from an optional rectangle cell."""
from polar_cutgraph_budget import target,h,ca
from refined_cnf import O,sign,sub,mul,combinations,encode
from fractions import Fraction as Q
from pathlib import Path
import subprocess,tempfile,gzip,json,sys,hashlib
def wr(k,r,secs=300,rep=False):
 B=target(k,r);tag=h/f'polar_b20_sixth_{k}_{r}';jc=h/'polar_cut_endpoint_drat'/f'{k}_{r}.json';A=json.loads(jc.read_text())['anc'];P=[(i,j)for i,row in enumerate(B)for j,v in enumerate(row)if v!=O];L=6;K=range(11)
 with tempfile.TemporaryDirectory(prefix='sixunit')as tmp:
  t=Path(tmp);z=t/'z';p=t/'p';cf=t/'c';body=t/'b';d=encode(B,11,z,A,True,True,False);inp=z.open('rb');ni,nc=map(int,inp.readline().split()[2:]);xy={};n1=ni;ct=0;out=body.open('wb')
  def lit(*key):
   nonlocal n1
   if key not in xy:n1+=1;xy[key]=n1
   return xy[key]
  def cl(*a):
   nonlocal ct
   out.write((' '.join(map(str,a))+' 0\n').encode());ct+=1
  for i,j in P:
   for a in K:
    vl=[0]+[lit('v',i,j,a,b)for b in range(1,L+1)];high=lit('h',i,j,a);cl(-d['t',i,j,a],vl[6]);cl(-d['t',i,j,a],high);cl(-high,vl[3])
    for g in K:
     if a!=g:cl(-high,-lit('v',i,j,g,3))
    for b in range(1,L):
     cl(-vl[b+1],vl[b])
    if a==0:continue
    now=[0]+[lit('u',i,j,a,b)for b in range(1,L+1)]
    pre=[0]+[lit('u'if a>1 else'v',i,j,a-1,b)for b in range(1,L+1)]
    for b in range(1,L+1):
     cl(-pre[b],now[b]);cl(-vl[b],now[b])
     for c in range(1,L+2-b):
      if b+c<=L:cl(-pre[b],-vl[c],now[b+c])
      else:cl(-pre[b],-vl[c])
  hist={}
  for(i,j),(a,b)in combinations(P,2):
   if i==a or j==b or B[i][b]==O or B[a][j]==O:continue
   x=mul(B[i][j],B[a][b]);y=mul(B[i][b],B[a][j]);q=sign(sub(x,y))
   if q>0:continue
   ss=[sign(sub((6*x[0],6*x[1]),(g*y[0],g*y[1])))for g in range(1,7)];w=sum(z>=0 for z in ss)
   if not w:continue
   half=ss[2]>0;hist[w,half]=hist.get((w,half),0)+1
   for l in K:
    t0=-d['t',i,j,l];t1=-d['t',a,b,l]
    for u,v in((i,b),(a,j)):
     cl(t0,t1,lit('v',u,v,l,w))
     if half:cl(t0,t1,lit('h',u,v,l))
  out.close()
  import shutil
  with cf.open('wb')as f:
   f.write(f'p cnf {n1} {nc+ct}\n'.encode());shutil.copyfileobj(inp,f)
   with body.open('rb')as g:shutil.copyfileobj(g,f)
  inp.close();sha=hashlib.sha256(cf.read_bytes()).hexdigest();print('native joint-sixth matrix',k,r,'hist',hist,'vars/clauses',n1,nc+ct,'sha',sha,flush=True);ff=h/(tag.name+'.gz');jf=h/(tag.name+'.json')
  if rep:assert json.loads(jf.read_text())['sha']==sha;p.write_bytes(gzip.decompress(ff.read_bytes()));co=20
  else:co=subprocess.run([ca,'-q','-t',str(secs),cf,p],capture_output=True).returncode
  print('native solver exact status',co,flush=True)
  if co==20:
   aa=subprocess.run(['/tmp/ico_drattrim',cf,p],check=True,text=True,capture_output=True).stdout;assert 's VERIFIED'in aa
   if not rep:ff.write_bytes(gzip.compress(p.read_bytes(),2));jf.write_text(json.dumps(dict(sha=sha,k=k,r=r))+'\n')
   print('PASS native joint-sixth capacity contradiction independently DRAT checked.',flush=True)
if __name__=='__main__':wr(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),'--replay'in sys.argv)
