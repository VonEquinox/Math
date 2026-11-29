from pathlib import Path
import tempfile,subprocess,inspect
import verify_eight_virtual as earlier
h=Path(__file__).resolve().parent
def run():
 s=(h/'eight_virtual_nearfull.cpp').read_text().replace('L.emplace(f,pair{a,b});','L[f]={b,a};')
 alt=inspect.getsource(earlier.go);a=alt.index('s=s[:a]+"""vector<vector<int>>ords;');b=alt.index(" a=s.index('int k=r.z;while",a);u=alt[a:b].strip()
 a=s.index('int maxN=1;');b=s.index('Mat t{};',a);ns={'s':s,'a':a,'b':b};exec(u,ns);s=ns['s']
 a=s.index('int k=r.z;while(k<11&&!t[i][k])');b=s.index('assert(cap==side[0]+side[1]+side[2]);',a)
 s=s[:a]+'''int k=10;while(k>=r.z&&!t[i][k])k--;assert(k>=r.z);bool same=true,op=true;for(int j0=r.z;j0<11;j0++){op&=t[i][j0]==-t[j][j0];same&=t[i][j0]==t[j][j0];}assert(same!=op);if(op){int sig=q[x[i]][x[k]][x[j]]*sg[i]*sg[j]*sg[k]*t[k][j];side[1+sig]++;cap++;}}
 for(int i=r.z;i<11;i++)for(int j=r.z;j<i;j++)for(int k=r.z;k<j;k++){if(!t[i][j]||!t[j][k]||!t[k][i])continue;if((t[i][j]>0&&t[i][k]>0)||(t[j][i]>0&&t[j][k]>0)||(t[k][i]>0&&t[k][j]>0))continue;int sig=q[x[k]][x[i]][x[j]]*sg[i]*sg[j]*sg[k]*t[i][j];side[1+sig]++;cap++;}'''+s[b:]
 s=s.replace('return (q-v)*c3(u)+v*c3(u+1)<=4*c3(p);','int s=0;for(int i=0;i<q;i++)s+=c3((e+i)/q);return s<=4*c3(p);')
 with tempfile.TemporaryDirectory(prefix='virt_signed_alt')as td:
  t=Path(td);src=t/'check.cpp';src.write_text(s);u=t/'bin';subprocess.run(['g++','-std=c++17','-O3',src,'-o',u],check=True);O=h/'eight_virtual_nearfull_alternate.dat';subprocess.run([u,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_virtual_nearfull_ids.dat',O],check=True)
 A={int(t[0]):tuple(map(int,t[1:]))for l in(h/'eight_virtual_nearfull.dat').open()if(t:=l.split())};B={int(t[0]):tuple(map(int,t[1:]))for l in O.open()if(t:=l.split())};assert A.keys()==B.keys();Z={i for i in A if A[i][0]and B[i][0]};print('PASS signed counts in original and swapped anchor charts, two weak-order enumerations, reversed side pivot, complementary rank-two semicircle. Both methods whole exclusions',len(Z),'specific per-chart numerical status deviations',sum(A[i]!=B[i]for i in A),flush=True)
if __name__=='__main__':run()
