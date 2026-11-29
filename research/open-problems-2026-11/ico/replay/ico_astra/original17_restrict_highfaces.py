"""Every genuine 17-height, four-defect cover needs a true single height serving at least four distinct NON-defect native points: a direct native costs a label, each other point needs two signs. With only 13 slots cap three cannot meet demand. Hence its real slope belongs to the span of one high-contact face. They are reconstructed from complete true Γ_D rays using the opposite Galois lattice."""
from original_four_double_endpoints import *
from verify_ten_seven_all_roles import alt
from collections import Counter
import subprocess
def make():
 D=(0,1,2,3);X,I=setup(D);A0=[A[i]for i in range(30)if i not in D];out=list(map(int,subprocess.run(['/tmp/ico_gdd_coords'],input=' '.join(map(str,[len(A0),*(v for r in reversed(A0)for v in r)])),check=True,text=True,capture_output=True).stdout.split()));N=out[0];assert len(out)==3+33*N;phiQ={};idx=ref(list(zip(*X)))[0];dm=sum(1<<a for a in D)
 for t in range(N):
  mask,*v=out[3+33*t:36+33*t];q=[(Fr(n),Fr(0))for n in v];ids,rv=ref([X[i]+[q[i]]for i in idx]);assert ids==list(range(9));w=[r[-1]for r in rv];assert all(sumq(mul(x,y)for x,y in zip(row,w))==vv for row,vv in zip(X,q));phiQ[mask]=tuple(w[4:])
 Z=set();ct=Counter();classes={}
 for r,C in sorted(alt(D)):
  if (C&~dm).bit_count()<4:continue
  R=[x for m,x in phiQ.items()if m&~r==0];H=ker(R);# face whose entire span forces one of the four designated balances identically zero cannot help
  ts=[tuple(sumq(mul((Fr(a),Fr(0)),x)for a,x in zip(A[k],xx))for xx in list(zip(*X))[4:])for k in D]
  if any(all(sumq(mul(x,y)for x,y in zip(t,g))==O for g in R)for t in ts):continue
  hs=tuple(sorted(tuple(ints(v))for v in H));Z.add(hs);ct[(5-len(hs),(C&~dm).bit_count())]+=1;classes.setdefault(hs,[]).append((r,C))
 print('PASS all genuine >=4-target sharing faces via inverse ray/vertex closure, projected rank and number of users',ct,'distinct containing subspaces by dimension',Counter(5-len(t)for t in Z),flush=True)
 f=h/'original17_true_highface_spans.dat';K=[str(len(Z))]
 for z in sorted(Z):
  K.append(str(len(z)));K.extend(' '.join(map(str,v))for v in z)
 f.write_text('\n'.join(K)+'\n');out=[]
 for z,vv in classes.items():
  for R,C in vv:out.append(dict(mask=C&~dm,h=z))
 (h/'original17_true_highface_masks.json').write_text(json.dumps(out,separators=(',',':'))+'\n');return Z
if __name__=='__main__':make()
