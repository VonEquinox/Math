"""Ordinary true-role set-cover contradiction with proof logging. Allowed rectangles may be enlarged, but the polar and original true forbidden columns are removed. Equal rectangle copies need not be selected twice for the ordinary (not private-refined) coverage test."""
from ten_seven_role_quota import E,h
from polar_cutgraph_budget import ca
from pathlib import Path
import tempfile,gzip,hashlib,subprocess,json
def cnf(G,M,reverse=False):
 c=[];n=0;labels=[]
 def new():
  nonlocal n;n+=1;return n
 for g,m in zip(G,M):
  V=[new()for p in g];labels.append(V)
  if len(V)<=m:continue
  prev=()
  for v in (V[::-1]if reverse else V):
   a=[new()for k in range(m)];c.append((-v,a[0]))
   for i,q in enumerate(prev):
    c.append((-q,a[i]));c.append((-q,-v,a[i+1])if i+1<m else(-q,-v))
   prev=a
 for i,j in E:c.append(tuple(v for g,V in zip(G,labels)for(r,b),v in zip(g,V)if r>>i&b>>j&1))
 return f'p cnf {n} {len(c)}\n'+''.join(' '.join(map(str,v))+' 0\n'for v in c),labels
def run(G,M,fd,tag,secs=60,rep=False):
 fd.mkdir(exist_ok=True);f=fd/(tag+'.gz');mf=fd/(tag+'.json');cf,V=cnf(G,M);st=hashlib.sha256(cf.encode()).hexdigest()
 with tempfile.TemporaryDirectory(prefix='rolemodel')as td:
  td=Path(td);cn=td/'c';pf=td/'p';cn.write_text(cf)
  if rep:
   assert json.loads(mf.read_text())['sha']==st;pf.write_bytes(gzip.decompress(f.read_bytes()));z=20
  else:r=subprocess.run([ca,'-q','-t',str(secs),cn,pf],capture_output=True,text=True);z=r.returncode
  if z==20:
   ss=subprocess.run(['/tmp/ico_drattrim',cn,pf],check=True,capture_output=True,text=True).stdout;assert 's VERIFIED'in ss
   if not rep:f.write_bytes(gzip.compress(pf.read_bytes(),3));mf.write_text(json.dumps(dict(sha=st))+'\n')
  print('typed true rectangle cover',tag,'status',z,'check',('s VERIFIED'if z==20 else'OPEN'),flush=True);return z
