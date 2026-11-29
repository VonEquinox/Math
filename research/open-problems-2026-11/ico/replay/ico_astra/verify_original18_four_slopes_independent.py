"""Real endpoints computed via actual unnormalized 32-dimensional differences from the golden physical matrix on the separate-two-shore F241 high-contact locus. Include interiors of every real pencil. Lone 2D projective parameter flat independently subdivided by ALL rate equalities without requiring an identification of support planes."""
from original18_four_real_slopes import *
from original_four_double_endpoints import SS
from original_balanced_real import sub,mul,sumq,div
import ast,inspect
def comp(t,dim):
 s=(h/'three_source_pencil_endpoints.cpp').read_text();a=s.index('void state(');b=s.index('int main()',a);tree=ast.parse((h/'verify_three_source_nearfull_independent.py').read_text());st=next(n.value.value for n in ast.walk(tree)if isinstance(n,ast.Assign)and isinstance(n.targets[0],ast.Name)and n.targets[0].id=='st')
 st=st.replace('K PS[30][32];','K PS[30][32];int FLAT=0,OPEN=0;').replace('++total[{x,y}];','++total[{x,y}];if(x+y<=14)cout<<"REAL "<<FLAT<<" "<<OPEN<<" "<<inf<<" "<<t.a<<" "<<t.b<<" "<<t.c<<" "<<x<<" "<<y<<endl;')
 s=s[:a]+st+s[b:];s=s.replace('int main(){int n;','int main(){for(auto&c:PS)for(auto&v:c)v=input();int n;').replace('int d;cin>>d;','FLAT=c;OPEN=0;int d;cin>>d;').replace('if(E.empty())state(C,O,false,tot);else{state(C,E.front()-I,false,tot);state(C,E.back()+I,false,tot);','if(E.empty()){OPEN=1;state(C,O,false,tot);OPEN=0;}else{OPEN=1;state(C,E.front()-I,false,tot);state(C,E.back()+I,false,tot);OPEN=0;').replace('state(C,m,false,tot);','OPEN=1;state(C,m,false,tot);OPEN=0;').replace('H[30][32][4]','H[30][32]['+str(dim)+']').replace('V[2][4]','V[2]['+str(dim)+']').replace('u<4','u<'+str(dim)).replace('k<4','k<'+str(dim));cpp=t/f'z{dim}.cpp';e=t/f'z{dim}';cpp.write_text(s);subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',cpp,'-o',e],check=True);return e
def main():
 fs=sorted((h/'original18_four_independent').glob('*_flats.json'));assert len(fs)==19
 with TemporaryDirectory()as d:
  t=Path(d);Ex={k:comp(t,k)for k in [4,5]};pl=t/'all';cs=t/'all.cpp';cs.write_text((h/'nearfull_grid_extremal_planes.cpp').read_text().replace('if(!nd||inc[i][l])','if(true)'));subprocess.run(['g++','-O3','-std=c++20','-I',h,'-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',cs,'-o',pl],check=True)
  raw=inspect.getsource(one);raw=raw.replace('C=[];ds=[str(N)]',"C=[];ds=[*(en(SS[f][j])for j in range(30)for f in range(32)),str(N)];basis_file=home/'basis.json'if D!=(0,1,2,3)else h/'original_double_0_1_2_3_basis.json';BAS={j:[[[Fr(a),Fr(b)]for a,b in v]for v in r]for j,r in json.loads(basis_file.read_text())}").replace('*(en((Fr(a),Fr(b)))for i in sorted(T)for a,b in T[i])','*(en(div(tuple(v[i]),SS[i][j]))for i in sorted(T)for v in BAS[j])');ns={};exec(raw,dict(one.__globals__,SS=SS),ns);any0=[]
  for f in fs:
   ns['one'](f,Ex,pl);g=f.with_name(f.name.replace('_flats.json','_real.json'));a=json.loads(g.read_text());z=json.loads((h/'original18_fourdef'/g.name).read_text());assert a==z or not a and not z,(f,a,z)
   if a:any0.append((g.name,a))
  assert len(any0)==1 and len(any0[0][1])==1 and not any0[0][1][0]['open'];print('PASS separate side quotas at a second prime, independently actual 32-facet column equalities and all open projective pencils, only genuine real height',any0,flush=True)
if __name__=='__main__':main()
