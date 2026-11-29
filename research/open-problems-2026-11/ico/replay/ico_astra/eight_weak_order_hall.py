"""For each intersection of physical projective planes, its angular weak order may depend on unknown coordinates. Require existence of AT LEAST one order compatible with all original positive circuits, their projected fiber faces, and true eleven-source joint/Hall capacity. Impossible angular order does not select a representative, and only exclusion of all orders of one compulsory intersection eliminates a raw record."""
from pathlib import Path
from tempfile import TemporaryDirectory
import inspect,subprocess,sys
import verify_eight_virtual_18only5 as v
h=Path(__file__).resolve().parent
def proper(s,alt):
 a=s.replace('vector<int>shorts;','vector<int>shorts,full;').replace('vector<int>H;for(int i=0,u;i<N;i++){f>>u;','vector<int>H,F;for(int i=0,u;i<N;i++){f>>u;F.push_back(u);').replace('id,z,m,move(H)}','id,z,m,move(H),move(F)}')
 # Reconstruct contracted atoms separately from the formula giving numbers. Side is not required to measure matching. Check the full supporting face in each original simplex.
 mat='''vector<int>C;for(int i=0;i<r.z;i++)C.push_back(1<<i);
 for(int i=r.z;i<11;i++)for(int j=r.z;j<i;j++)if(!t[i][j]){bool op=true;for(int k=0;k<11;k++)op&=t[i][k]==-t[j][k];if(op)C.push_back((1<<i)|(1<<j));}
 for(int i=r.z;i<11;i++)for(int j=r.z;j<i;j++)for(int k=r.z;k<j;k++)if(t[i][j]&&t[j][k]&&t[k][i]&&t[i][j]!=t[i][k]&&t[j][i]!=t[j][k]&&t[k][i]!=t[k][j])C.push_back((1<<i)|(1<<j)|(1<<k));assert((int)C.size()==cap&&cap<64);
 bool ok=true;vector<pair<int,int>>E;for(int m:r.full){int i0=-1,i1=-1,n=0;for(int i=0;i<cap;i++)if((C[i]&m)==C[i]){if(n++==0)i0=i;else i1=i;}if(n==1&&C[i0]==m)E.emplace_back(i0,i0);else if(n==2&&(C[i0]|C[i1])==m)E.emplace_back(i0,i1);else{ok=false;break;}}if(!ok)continue;
 '''
 if not alt:
  mat+='''int par[64],vc[64]{},ec[64]{};iota(par,par+64,0);auto get=[&](int v){while(v!=par[v])v=par[v]=par[par[v]];return v;};for(auto[i,j]:E)par[get(i)]=get(j);for(int i=0;i<cap;i++)vc[get(i)]++;for(auto[i,j]:E)ec[get(i)]++;int mx=0;for(int i=0;i<cap;i++)mx+=min(ec[i],vc[i]);if(mx<19)continue;'''
 else:
  mat+='''vector<int>M(cap,-1);auto aug=[&](auto&&f,int i,unsigned long long&V)->bool{for(int j:{E[i].first,E[i].second})if(!(V>>j&1)){V|=1ull<<j;if(M[j]<0||f(f,M[j],V)){M[j]=i;return true;}}return false;};int mx=0;for(int i=E.size()-1;i>=0;i--){unsigned long long seen=0;mx+=aug(aug,i,seen);if(mx==19)break;}if(mx<19)continue;'''
 a=a.replace('some=true;break;',mat+'some=true;break;');return a
def run(alt):
 src=(h/'eight_virtual_real19.cpp').read_text()
 if alt:
  code=inspect.getsource(v.run);a=code.index(" s=");b=code.index(' with tempfile.TemporaryDirectory',a);extra=code[a:b].replace(" s=(h/'eight_virtual_18only5.cpp').read_text().replace"," s=base.replace");scope=dict(v.__dict__,base=src);exec('\n'.join(x[1:]if x.startswith(' ')else x for x in extra.splitlines()),scope);src=scope['s']
 src=proper(src,alt)
 with TemporaryDirectory()as td:
  t=Path(td);f=t/'a.cpp';e=t/'a';f.write_text(src);subprocess.run(['g++','-std=c++17','-O3',f,'-o',e],check=True);subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_0715_remaining.dat',h/f'eight_weak_hall_{alt}.dat'],check=True)
if __name__=='__main__':run(int(sys.argv[1]))
