"""Independent root-to-weight replay for putative width ten after deleting one original vertex column. Creates no large CNFs. Uses reverse transition rank-DD over Q(phi), enumeration of all proper Gamma faces via intersection closure, and integer charges on the actual punctured cells."""
from puncture_three_short_cone import S,A,B,I,H,ix,X,J,D,reps
from deleted_ten_half import catalog
from refined_cnf import O,mul,sub,sign
from functools import lru_cache,reduce
from operator import or_
import numpy as np,subprocess,json,time,sys
from pathlib import Path
@lru_cache(None)
def filters():
 K=[(a,b)for a,b in catalog()if b%2==0];assert len(K)==484;return tuple(tuple(sorted({u[i]for u in K}))for i in (0,1))
def rect(d):
 q=[H[t]for t in range(len(H))if not any(t in I[j]for j in d)];assert len(q)==14;raw=list(map(int,subprocess.run(['/tmp/ico_polar_rankdd'],input=' '.join(map(str,[len(q),*sum((list(a)for a in q),[])]))+'\n',text=True,capture_output=True,check=True).stdout.split()));nr,mx,ps,*r=raw;assert nr==len(set(r))==len(r);r=[u for u in r if not u&1];n=len(r);all0=(1<<n)-1;face=[sum(1<<k for k,y in enumerate(r)if not y&b)for b in B];G={all0}
 for f in face:G|={e&f for e in G}
 Y=set();aa,bb=filters()
 for u in G-{0}:
  c=sum(1<<j for j,v in enumerate(face)if v&u==u)
  if not c or any(not c&t for t in aa):continue
  v=reduce(or_,(r[k]for k in range(n)if u>>k&1),0)
  if any(not v&t for t in bb):continue
  Y.add((v,c))
 return sorted(Y),n
def audit(d,j,orb):
 f=D/('gamma3minors_'+'_'.join(map(str,d))+'.json');a=json.loads(f.read_text());Y,n=rect(d);assert a['nr']==n and a['ny']==len(Y);rm,cm=zip(*Y);rm=np.array(rm,dtype=np.uint64);cm=np.array(cm,dtype=np.uint64);charge=np.zeros(len(Y),dtype=np.int64);de=0;cache={}
 def ov(e):
  if e not in cache:i,k=ix[e];cache[e]=((rm>>i)&(cm>>k)&1).astype(bool)
  return cache[e]
 for e,w in a['w1']:assert type(w)is int and w>0;charge[ov(e)]+=w;de+=w
 for e,f,w in a['w2']:
  i,k=ix[e];r,c=ix[f];assert type(w)is int and w>0 and sign(sub(mul(S[i][k],S[r][c]),mul(S[i][c],S[r][k])))>0;charge[ov(e)|ov(f)]+=w;de+=2*w
 mx=int(charge.max());assert [de,mx]==a['cost']and de>10*mx,(d,de,mx);return 'PASS independent actual cone and all 484 rank-ten restrictions, mask '+str(j)+' orbit '+str(orb)+' exact demand '+str(de)+' > 10*'+str(mx)
def run(k,mod):
 done=set();dest=D/f'shortIndependent{k}.log';
 with dest.open('w')as f:
  for i,(d,z)in enumerate(reps()):
   if i%mod!=k:continue
   p=D/('gamma3minors_'+'_'.join(map(str,d))+'.json');
   while not p.exists():time.sleep(1)
   print(audit(d,i,z),flush=True,file=f)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
