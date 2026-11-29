"""All three unknown replacement columns included symbolically. Let z_a=m+b_a+u_a m, u_a>=0. For a 2x2 minor involving different columns, each parameter belongs to only one column; its determinant is multi-affine in nonnegative parameters. Positive constant and nonnegative other coefficients guarantee a strict private-pair impossibility uniformly. Extra facet support patterns present in all orthant strata are also actual valid inequalities; their numerical values are UNSPECIFIED, never filled in for a quantitative cut."""
from polar_b17_truncated import *
from polar_balanced_cut_graph import sub
from polar_w16_targets import ca
from refined_cnf import encode as oldencode
from inspect import getsource
import gzip,hashlib
def matrix():
 _,_,_,X,B,F,_,R=inputd();d=json.loads((h/'polar_cutgraph_3.json').read_text());J=[j for j,e in enumerate(d['edges'])if 0 in e];bs=[next(i for i in d['edges'][j]if i!=0)for j in J];assert len(bs)==3
 U=[];E=[];one=(1,0)
 for row in B:
  m=row[0];s=[add(m,row[b])for b in bs];U.append(row[1:]+s+s);E.append([O]*14+[m]*3+[O]*3)
 base={sum(1<<j for j,v in enumerate(row)if v!=O)for row in U};Z=json.loads((h/'polar_b17_truncated_masks.json').read_text())['S'];common=set.intersection(*map(set,Z));extras=sorted(common-base)
 Bm=len(E);assert Bm==31
 for a in extras:U.append([one if a>>j&1 else O for j in range(20)]);E.append([O]*20)
 def gu(i,j,k,l,fac=1):
  if i>=Bm or k>=Bm:return False
  def d(a,b,c,e):
   v=mul(a,b);return sign(sub((fac*v[0],fac*v[1]),mul(c,e)))
  if d(U[i][j],U[k][l],U[k][j],U[i][l])<=0:return False
  return d(E[i][j],U[k][l],E[k][j],U[i][l])>=0 and d(U[i][j],E[k][l],U[k][j],E[i][l])>=0 and d(E[i][j],E[k][l],E[k][j],E[i][l])>=0
 return U,gu,len(extras)
def main():
 U,gu,ex=matrix();K=11;P=[(i,j)for i,r in enumerate(U)for j,x in enumerate(r)if x!=O];ed=[[z for z,(a,b)in enumerate(P[:p])if U[i][b]==O or U[a][j]==O]for p,(i,j)in enumerate(P)];st=str(len(P))+'\n'+'\n'.join(' '.join(map(str,[i,len(q),*q]))for i,q in enumerate(ed));r=subprocess.run(['/tmp/ico_gfool2','12','10000000'],input=st,text=True,capture_output=True,check=True).stdout.split();A=[P[int(x)]for x in r[3:]];assert all(U[i][b]==O or U[a][j]==O for(i,j),(a,b)in combinations(A,2));gs=dict(oldencode.__globals__,_gu=gu);s=getsource(oldencode);old='if sign(sub(mul(S[i][j],S[h][g]),mul(S[i][g],S[h][j])))<=0:continue';assert s.count(old)==1;s=s.replace(old,'if not _gu(i,j,h,g):continue');exec(s,gs);encode=gs['encode'];print('dimension',len(U),20,'positive',len(P),'exact-unknown extra-row patterns',ex,'ordinary anchor',len(A),A,flush=True)
 with tempfile.TemporaryDirectory(prefix='ico_p17moving')as tx:
  t=Path(tx);cn=t/'c';pf=t/'p';encode(U,11,cn,A,True,True,False);sh=hashlib.sha256(cn.read_bytes()).hexdigest();fn=h/'polar_b17_moving_all.gz'
  if '--replay'in sys.argv:pf.write_bytes(gzip.decompress(fn.read_bytes()));code=20
  else:code=subprocess.run([ca,'-q','-t','650',cn,pf],capture_output=True).returncode
  print('symbolic moving vertex solver status',code,sh,flush=True)
  if code==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cn,pf],text=True,capture_output=True,check=True).stdout;assert 's VERIFIED'in rr
   if '--replay'not in sys.argv:fn.write_bytes(gzip.compress(pf.read_bytes(),3))
   print(rr[rr.index('c detected empty'):].strip(),flush=True);print('PASS last degree-three-truncation 17-point case ruled out for every genuine theta>=1 simultaneously; no discretization or unvalidated sampling.',flush=True)
if __name__=='__main__':main()
