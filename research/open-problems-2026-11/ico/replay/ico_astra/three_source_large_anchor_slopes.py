"""Any three rows covering 28 native targets have one true row covering >=10. Exact all possible slope subspaces from the single-source modular coflat closure, verifying every large flat has exactly same rank over Q(phi). This avoids assignment branching in 3^28; each member is then treated as a finite slope or projective pencil."""
from three_source_nearbalanced import *
from polar_threelevel_pencils import div,mul,sign,sub,neg,sumq
from original_balanced_real import ker,ref
def go(D):
 A,I,P=data();R=basis(A,P,D);n=len(R[0]);Z,ms,cc=probe(R,I,D);G={};H=Counter();allcase=0
 for J,B in Z.items():
  if J.bit_count()<(30-len(D)+2)//3:continue
  f=sorted({f for j in range(30)if J>>j&1 for f in I[j]});X=[R[i]for i in f];rk=len(ref(X)[0]);assert rk==len(B),(J,rk,len(B))
  V=ker(X);d=[sumq(mul(v[k+4],sumq(mul(A[D[0]][i],R[i][4+k])for i in range(32)))for k in range(n-4))for v in V];allcase+=1;H[J.bit_count(),rk,not any(z!=O for z in d)]+=1
  if all(z==O for z in d):continue
  K=[v[4:]for v in V];p,s=ref(K);key=tuple(tuple(a)for a in s[:len(p)]);G[key]=G.get(key,[])+[J]
 print('PASS every large modular extent characteristic-zero rank agrees; true big row closes to it even through specialization. True unbalanced common slope subspaces',Counter(map(len,G)),'height classes',H,flush=True)
 f=h/('three_source_biganchor_'+'_'.join(map(str,D))+'.json');f.write_text(json.dumps([([[[str(a),str(b)]for a,b in r]for r in K],v)for K,v in G.items()],separators=(',',':'))+'\n');return G
if __name__=='__main__':go(tuple(map(int,sys.argv[1:])))
