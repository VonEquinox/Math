"""Full-face, surplus-independent native incidence oracle: all raw positive circuits must project somewhere in P with EXACT face pattern empty, one face, one of the 60 adjacent facet-pairs, or one of the 30 four-face stars. Every actual physical vertex is hit. An UNSAT DRAT rules out that whole signed support dictionary for any number of surplus circuits. A stored relaxed model is NOT a factorization."""
from verify_eight_medial30 import h,ca
from refined_cnf import load,O
from itertools import combinations
from pathlib import Path
import subprocess,sys,gzip,tempfile,json,hashlib,os
S=load(False);faces=[sum(1<<j for j,x in enumerate(row)if x==O)for row in S];stars=[tuple(f for f,v in enumerate(faces)if v>>j&1)for j in range(30)];NON=[]
for f,g in combinations(range(32),2):
 m=faces[f]&faces[g];z=m.bit_count();assert z in(0,1,2);NON.append((f,g,z,(m&-m).bit_length()-1))
def cnf(C,ns=11,anchor=True):
 D={};N=len(C);L=[]
 def v(*k):
  if k not in D:D[k]=len(D)+1
  return D[k]
 def cl(*w):L.append(tuple(w))
 for s,A in enumerate(C):
  for f in range(32):
   a=v('in',s,f);u=[v('allows',f,k)for k in range(ns)if A>>k&1];assert u
   for i in u:cl(-a,i)
   cl(a,*(-i for i in u))
  # If image lies simultaneously in two touching same-type facets, its complete true face is the unique corresponding vertex; no raw circuit is exempt from this after choosing 30 representatives.
  for f,g,z,p in NON:
   a,b=v('in',s,f),v('in',s,g)
   if z==0:cl(-a,-b)
   elif z==1:cl(-a,-b,v('p',s,p))
  for j,fs in enumerate(stars):
   a=v('p',s,j)
   for f in range(32):cl(-a,v('in',s,f)if f in fs else-v('in',s,f))
  for k,j in combinations(range(30),2):cl(-v('p',s,k),-v('p',s,j))
  if anchor and s<=N-30:
   a=v('hit',s);tv=[v('p',s,j)for j in range(30)]
   for b in tv:cl(-b,a)
   cl(-a,*tv);cl(*(v('hit',i)for i in range(s)),-a,v('p',s,0))
 for j in range(30):cl(*(v('p',s,j)for s in range(N)))
 hdr=f'p cnf {len(D)} {len(L)}\n';return D,(hdr+''.join(' '.join(map(str,w))+' 0\n'for w in L)).encode()
def cgen():
 for l in(h/'eight_reduced_30.dat').open():
  a=l.split();yield int(a[0]),tuple(map(int,a[6:]))
def test(i,C,sec):
 _,b=cnf(C);md=hashlib.sha256(b).hexdigest();d=h/'eight_full_fiber_drats';d.mkdir(exist_ok=True);cert=d/f'{i}.gz';mf=d/f'{i}.json';
 with tempfile.TemporaryDirectory(prefix='ico_fibar')as tmp:
  p=Path(tmp);f=p/'c';t=p/'proof';f.write_bytes(b)
  if cert.exists():assert json.loads(mf.read_text())['sha']==md;t.write_bytes(gzip.decompress(cert.read_bytes()));code=20
  else:code=subprocess.run([ca,'-q','-t',str(sec),f,t],capture_output=True).returncode
  if code==20:
   r=subprocess.run(['/tmp/ico_drattrim',f,t],capture_output=True,text=True,check=True);assert 's VERIFIED'in r.stdout
   if not cert.exists():cert.write_bytes(gzip.compress(t.read_bytes(),2));mf.write_text(json.dumps({'sha':md,'circuits':len(C),'bytes':cert.stat().st_size})+'\n')
   print('FULL_NATIVE_FIBER',i,len(C),'DRAT PASS',flush=True)
  else:print('FULL_NATIVE_FIBER',i,len(C),'relaxed model'if code==10 else'OPEN',flush=True)
if __name__=='__main__':
 m,sh,mod,n,sec=map(int,sys.argv[1:]);z=0
 for i,C in cgen():
  if len(C)!=m or i%mod!=sh:continue
  test(i,C,sec);z+=1
  if z==n:break
