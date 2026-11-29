"""Five remaining seven-role rational-cover relaxations; fresh real Γ menus, exact at-most constraints on distinct allowed labelled rectangles, native positive-cell exhaustion, independently checked DRAT if UNSAT."""
from nine_five_overlapping_roles import *
from polar_cutgraph_budget import ca
import subprocess,tempfile,gzip,hashlib
def solve(f,rep=False):
 k=f.stem;a=list(map(int,k.split('_')));D=tuple(a[:4]);P=tuple(zip(a[4:-1:2],a[5:-1:2]));s=a[-1];G=allmenus(D,P,s);M=[1,1,1,1,1,2,4];F=[];nn=0;groups=[]
 def new():
  nonlocal nn;nn+=1;return nn
 for g,m in zip(G,M):
  X=[new()for r,c in g];groups.append(X)
  if len(X)<=m:continue
  was=None
  for i,v in enumerate(X):
   now=[new()for t in range(m)]
   F.append((-v,now[0]))
   if was:
    for t,w in enumerate(was):
     F.append((-w,now[t]));F.append((-w,-v,now[t+1]) if t+1<m else(-w,-v))
   was=now
 for i,j in E:F.append(tuple(v for g,X in zip(G,groups)for (r,c),v in zip(g,X)if r>>i&c>>j&1))
 with tempfile.TemporaryDirectory(prefix='icoov')as t:
  path=Path(t);cn=path/'c';pf=path/'p';st=f'p cnf {nn} {len(F)}\n'+''.join(' '.join(map(str,c))+' 0\n'for c in F);cn.write_text(st);sha=hashlib.sha256(st.encode()).hexdigest();fd=h/'nine_five_overlap_drat';fd.mkdir(exist_ok=True);ff=fd/(k+'.gz');mf=fd/(k+'.json')
  if rep:assert json.loads(mf.read_text())['sha']==sha;pf.write_bytes(gzip.decompress(ff.read_bytes()));z=20
  else:z=subprocess.run([ca,'-q','-t','120',cn,pf],capture_output=True).returncode
  if z==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in rr
   if not rep:ff.write_bytes(gzip.compress(pf.read_bytes(),2));mf.write_text(json.dumps(dict(sha=sha))+'\n')
  print('native role-integer',k,'actual status',z,'vars and clauses',nn,len(F),'independent DRAT'if z==20 else'open',flush=True);return z
if __name__=='__main__':
 fs=[f for f in sorted((h/'nine_five_overlap_quota').glob('*.json'))if json.loads(f.read_text())['status']=='open'];assert len(fs)==5
 for f in fs:solve(f,'--replay'in sys.argv)
