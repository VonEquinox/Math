"""Posterior-mass cross quotas for an unrestricted target matrix, adding only necessary two-label anti-overdraw. For any two positive private same-label diagonal cells (i,j),(a,b), normalized true share in each cross is >= rho=Mij Mab/(Mib Maj). Distinct labels cannot each own >1/2 of one cross; if one is >=1/2 and the other >1/2 then also impossible. Enlarge true support rectangles only for finding cells remaining private. The over-half implication uses actual fixed private numeric values, not positivity of an enlarged optional cell."""
from polar_cutgraph_budget import target,h,ca
from polar_b17_last_intrinsic import get
from refined_cnf import O,sign,sub,mul,combinations,encode
from pathlib import Path
import subprocess,tempfile,gzip,json,sys,hashlib
def run(mode,cap=900,replay=False,k=3,rm=1,tag=None):
 B=target(k,rm)if mode==0 else get(17);P=[(i,j)for i,r in enumerate(B)for j,v in enumerate(r)if v!=O];T=h/'polar_cut_endpoint_drat';anc=json.loads((T/f'{k}_{rm}.json').read_text())['anc']if mode==0 else[(0,0)] # compute intrinsic anchor from actual target if unknown
 if mode:
  c=[[b for b,(k,l)in enumerate(P[:a])if B[i][l]==O or B[k][j]==O]for a,(i,j)in enumerate(P)];st=str(len(c))+'\n'+'\n'.join(' '.join(map(str,[a,len(q),*q]))for a,q in enumerate(c));z=subprocess.run(['/tmp/ico_gfool2','12','8000000'],input=st,text=True,capture_output=True,check=True).stdout.split();anc=[P[int(s)]for s in z[3:]]
 assert all(B[i][b]==O or B[a][j]==O for(i,j),(a,b)in combinations(anc,2))
 with tempfile.TemporaryDirectory(prefix='ico_b17_jq')as tmp:
  td=Path(tmp);old=td/'base';cs=td/'cn';pf=td/'prf';M=encode(B,11,old,anc,True,True,False);r=old.read_bytes().split(b'\n',1);base=r[1];ni,nc=map(int,r[0].split()[2:]);N={};E=[]
  def v(*k):
   if k not in N:N[k]=ni+len(N)+1
   return N[k]
  for i,j in P:
   for a in range(11):
    # A single true private cell already incurs full quota in this label. Any > or >= halves on other labels cannot coexist with it.
    E.append((-M['t',i,j,a],v('high',i,j,a)));E.append((-v('high',i,j,a),v('half',i,j,a)))
   for a in range(11):
    for b in range(11):
     if a!=b:E.append((-v('high',i,j,a),-v('half',i,j,b)))
  count=[0,0]
  for (i,j),(a,b)in combinations(P,2):
   if i==a or b==j or B[i][b]==O or B[a][j]==O:continue
   x=mul(B[i][j],B[a][b]);y=mul(B[i][b],B[a][j]);q=sign(sub((2*x[0],2*x[1]),y))
   if q<0 or sign(sub(x,y))>0:continue
   quota_tag='high'if q>0 else'half';count[q>0]+=1
   for k in range(11):E.append((-M['t',i,j,k],-M['t',a,b,k],v(quota_tag,i,b,k)));E.append((-M['t',i,j,k],-M['t',a,b,k],v(quota_tag,a,j,k)))
  ss=f'p cnf {ni+len(N)} {nc+len(E)}\n'.encode()+base+''.join(' '.join(map(str,c))+' 0\n'for c in E).encode();cs.write_bytes(ss);sha=hashlib.sha256(ss).hexdigest();print('joint half marginal exact physical/intrinsic',mode,'exact equal/strictly greater half pairs',count,'total clauses',nc+len(E),'sha',sha,flush=True);tag=tag or f'polar_b17_last_joint_{mode}';ff=h/f'{tag}.drat.gz';mf=h/f'{tag}.json'
  if replay:assert mf.exists()and json.loads(mf.read_text())['sha']==sha;pf.write_bytes(gzip.decompress(ff.read_bytes()));code=20
  else:code=subprocess.run([ca,'-q','-t',str(cap),cs,pf],capture_output=True).returncode
  print('solver/archived code',code,flush=True)
  if code==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cs,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in rr
   if not replay:ff.write_bytes(gzip.compress(pf.read_bytes(),3));mf.write_text(json.dumps({'sha':sha,'rel':count,'n':ni+len(N),'cl':nc+len(E),'A':anc})+'\n')
   print(rr[rr.index('c detected empty'):].strip(),flush=True);print('PASS jointly certified eleven-label exclusion',mode,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 and sys.argv[2].isdigit()else 900,'--replay'in sys.argv)
