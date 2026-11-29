"""Other-prime 241 rich row classification and true 32-facet endpoint equality. Independently specialize to pencil walls, since the endpoint partition can only coarsen at a nonzero limit."""
from three_source_pencil_endpoints import *
from three_source_nearbalanced import probe,modmat
from original_balanced_real import ker
from fractions import Fraction as Q
def test(D,exe):
 A,I,P=data();R=basis(A,P,D);S=prep(30)[0];n=len(R[0]);p=241;phi=next(i for i in range(p)if(i*i-i-1)%p==0);Z,ms,cc=probe(R,I,D,p,phi);G=set()
 for J,B in Z.items():
  if J.bit_count()<(30-len(D)+2)//3:continue
  f=sorted({f for j in range(30)if J>>j&1 for f in I[j]});X=[R[i]for i in f];rk=len(ref(X)[0]);assert rk==len(B);V=ker(X);d=[sumq(mul(v[k+4],sumq(mul(A[D[0]][i],R[i][4+k])for i in range(32)))for k in range(n-4))for v in V]
  if all(z==O for z in d):continue
  k,t=ref([v[4:]for v in V]);assert len(k)==len(V);G.add(tuple(tuple(a)for a in t[:len(k)]))
 old=json.loads((h/('three_source_biganchor_'+'_'.join(map(str,D))+'.json')).read_text());known={tuple(tuple((Q(a),Q(b))for a,b in r)for r in K)for K,m in old};assert G==known
 import inspect
 ns={};s=inspect.getsource(evaluate).replace('def evaluate(D,exe):','def direct(D,exe):').replace("ds=[str(len(Y))]","ds=[*(en(S[f][j])for j in range(30)for f in range(32)),str(len(Y))]");exec(s,evaluate.__globals__,ns);return ns['direct'](D,exe)
def go():
 ds=[(0,1)]+[tuple(x[0])for x in json.loads((h/'three_source_omit3_catalog.json').read_text())if x[2]>7];src=(h/'three_source_pencil_endpoints.cpp').read_text();a=src.index('void state(');b=src.index('int main()',a)
 st="""K PS[30][32];void state(const vector<Col>&C,K t,bool inf,map<pair<int,int>,long long>&total){set<array<K,32>>L[2];for(int it=0;it<C.size();it++){int j=Y[it];K v[32];fill(v,v+32,O);K low,high;bool first=true;for(auto&r:C[it].rows){K w=inf?r.b:r.a+t*r.b;if(first||sg(w-low)<0)low=w;if(first||sg(w-high)>0)high=w;for(U m=r.mask;m;m&=m-1)v[__builtin_ctz(m)]=w;first=false;}array<K,32>a,b;for(int f=0;f<32;f++){a[f]=PS[j][f]*(v[f]-low);b[f]=PS[j][f]*(high-v[f]);assert(sg(a[f])>=0&&sg(b[f])>=0);}L[0].insert(a);L[1].insert(b);}int x=L[0].size(),y=L[1].size();if(x>y)swap(x,y);++total[{x,y}];}
"""
 src=(src[:a]+st+src[b:]).replace('int main(){int n;','int main(){for(auto&c:PS)for(auto&v:c)v=input();int n;').replace('state(C,E.front()-I,false,tot);state(C,E.back()+I,false,tot);','').replace('state(C,m,false,tot);','')
 with tempfile.TemporaryDirectory()as tmp:
  m=Path(tmp);cpp=m/'v.cpp';exe=m/'v';cpp.write_text(src);subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',cpp,'-o',exe],check=True);best={27:27,28:28}
  import re
  for D in ds:
   r=test(D,exe).splitlines()[-1];pairs=[tuple(map(int,m))for m in re.findall(r'(\d+),(\d+)\*',r)];k=30-len(D);best[k]=min([best[k]]+[b for a,b in pairs if a<=3])
  assert best=={27:21,28:28},best;print('PASS independent two-prime true big-star slope catalogue and 32-vector real endpoint coincidences on every pencil wall; exact three-row 27/28-contact column thresholds',best,flush=True)
if __name__=='__main__':go()
