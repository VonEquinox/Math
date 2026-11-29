"""Independent narrow-shore Pareto via intersection of two distinct rich 3-flats: when the generic rich-block coverage bound is strict, reduce all remaining cases to RP1, without any convex-hull-plane classification. Verify literal equality of endpoints in the original 32-dimensional slack vectors."""
from nearfull_rich_overlap_pencils import *
from three_source_one_triple_setup import en
import re,ast,subprocess,tempfile
def compile_direct(tmp):
 src=(h/'three_source_pencil_endpoints.cpp').read_text();a=src.index('void state(');b=src.index('int main()',a)
 tree=ast.parse((h/'verify_three_source_nearfull_independent.py').read_text());st=next(n.value.value for n in ast.walk(tree)if isinstance(n,ast.Assign)and isinstance(n.targets[0],ast.Name)and n.targets[0].id=='st')
 src=(src[:a]+st+src[b:]).replace('int main(){int n;','int main(){for(auto&c:PS)for(auto&v:c)v=input();int n;').replace('state(C,E.front()-I,false,tot);state(C,E.back()+I,false,tot);','').replace('state(C,m,false,tot);','')
 cpp=tmp/'k.cpp';exe=tmp/'k';cpp.write_text(src);subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',cpp,'-o',exe],check=True);return exe
def contact(D,K,exe):
 A,I,P=data();R=basis(A,P,D);S=prep(30)[0];Y=[j for j in range(30)if j not in D];ds=[*(en(S[f][j])for j in range(30)for f in range(32)),str(len(Y))]
 for j in Y:
  mark=I[j];frows=[i for i in range(32)if i not in mark];G=[]
  for k in range(4,8):
   pv,rr=ref([P[i]+[R[i][k]]for i in mark]);assert len(pv)==3 and 4 not in pv;v=[O]*4
   for i,a in enumerate(pv):v[a]=rr[i][4]
   r=[sub(R[i][k],sumq(mul(x,y)for x,y in zip(v,P[i])))for i in range(32)];assert all(r[i]==O for i in mark);G.append([div(r[i],S[i][j])for i in frows])
  ds.extend([str(j),str(sum(1<<i for i in mark)),*(en(g[i])for i in range(len(frows))for g in G)])
 ds.append(str(len(K)));[ds.extend([str(len(B)),*(en(z)for r in B for z in r)])for B in K]
 p=subprocess.run([exe],input=' '.join(ds),text=True,capture_output=True);assert p.returncode==0,(p.stderr,p.stdout);l=p.stdout.strip().splitlines()[-1];print(l,flush=True);return {tuple(map(int,v))for v in re.findall(r'(\d+),(\d+)\*',l)}
def go(D,k,p):
 G,Ps,upper=run(D,k,p);assert upper<30-len(D)
 with tempfile.TemporaryDirectory()as d:
  exe=compile_direct(Path(d));all0=contact(D,Ps,exe)
 X=sorted((a,b)for a,b in all0 if a<=p and not any((a,b)!=(c,d)and c<=a and d<=b for c,d in all0));print('PASS',D,'all true narrow-shore Pareto after star-count generic obstruction, intersected two independent rich planes, and original full32-dimensional endpoint values at all walls',X,flush=True);return X
if __name__=='__main__':
 if len(sys.argv)>1:go(tuple(map(int,sys.argv[3:])),int(sys.argv[1]),int(sys.argv[2]))
 else:go((0,1),4,7)
