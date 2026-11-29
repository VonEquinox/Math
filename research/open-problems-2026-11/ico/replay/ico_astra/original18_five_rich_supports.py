"""All support-exact five-failure height chambers: closed rich-star sets in the relevant full height space. Necessary signed double-cover quota (13 off-source slots for 25 contacts). Preserve complete original height coordinates for a subsequent actual endpoint calculation."""
from three_source_nearbalanced import *
from polar_threelevel_pencils import div,mul,sign,sub,neg,sumq
from original_balanced_real import ker,ref
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess,sys
def make(D,A,I,P,d,exe):
 R=basis(A,P,D);n=len(R[0]);p=251;x=118;Y=[j for j in range(30)if j not in D];MR=modmat(R,p,x);ds=[str(len(Y)),str(n),str(p)]
 for j in Y:ds.extend([str(j),*(str(a)for k in I[j]for a in MR[k])])
 pr=subprocess.run([exe],input=' '.join(ds),text=True,capture_output=True,check=True);Z={int(v[0]):int(v[1])for l in pr.stdout.splitlines()if(v:=l.split())};resid=[[sumq(mul(A[j][i],R[i][k])for i in range(32))for k in range(4,n)]for j in D];assert all(any(x!=O for x in a)for a in resid)
 G=[]
 for J,r in Z.items():
  fs=sorted({k for j in Y if J>>j&1 for k in I[j]});X=[R[k]for k in fs];pv,rr=ref(X)
  if len(pv)!=r:print('RETAIN NEED refine rank',D,J,len(pv),r,flush=True);return False
  K=[v[4:]for v in ker(X)];assert len(ref(K)[0])==len(K)
  if any(all(sumq(mul(x,y)for x,y in zip(f,a))==O for a in K)for f in resid):continue
  H=ker(K);G.append((J,[[[str(a),str(b)]for a,b in row]for row in H]))
 nm='_'.join(map(str,D));(d/(nm+'_masks.json')).write_text(json.dumps(G,separators=(',',':'))+'\n');print('five real failure rich menus',D,'dim',n-4,'all >=4-char0 closure ranks exactly matching',len(Z),'merely necessary genuine masks',len(G),pr.stderr.strip(),flush=True);return True
def main():
 A,I,P=data();ds=json.loads((h/'original18_five_defect_supports.json').read_text());d=h/'original18_five_unconditional';d.mkdir(exist_ok=True);ii,nn=map(int,sys.argv[1:3])
 with TemporaryDirectory()as dd:
  e=Path(dd)/'e';subprocess.run(['g++','-O3','-std=c++17',h/'native_marked_star_flats.cpp','-o',e],check=True)
  for x,size,k in ds[ii::nn]:make(tuple(x),A,I,P,d,e)
if __name__=='__main__':main()
