"""Second independent cutoff including true physical shore counts. The signed side of each projected atom is recovered from an actual augmented 3x4 cofactor dependency with the extra lexicographic axis. Fill by 0,1,2 independent raw vectors when the atom has 3,2,1 slots; test all possible fillers until the cofactors of the atom and virtual axis are nonzero and consistent."""
import inspect
from verify_eight_nested_hall_kuhn import *
import verify_eight_nested_hall_kuhn as v
from certified_shared_mark_cores import cap
def gen2():
 s=v.gen();a=s.index('struct Verdict');pairs=[[min(cap(i,j),24 if i+j<=13 else 25 if i+j<=14 else 30,25 if (i<=3 and j<=12 or i==4 and j<=11 or i<8 and j<8) else 30)for j in range(48)]for i in range(48)]
 s=s[:a]+'const int LIM[48][48]={'+','.join('{'+','.join(map(str,r))+'}'for r in pairs)+'};'+s[a:]
 a=s.index(' vector<vector<int>>adj');s=s[:a]+'''
 auto tg=[&](int x,int y,int z){if(x==11)return t[y][z];if(y==11)return t[z][x];if(z==11)return t[x][y];if(g[x]<0||g[y]<0||g[z]<0)return 0;return q[g[x]][g[y]][g[z]]*sg[x]*sg[y]*sg[z];};
 int shores[3]{};for(int mask:atoms){if(find(orig.begin(),orig.end(),mask)!=orig.end()){shores[1]++;continue;}vector<int>cc;for(int i=0;i<11;i++)if(mask>>i&1)cc.push_back(i);int n0=cc.size();cc.push_back(11);int sign0=0;bool ok=false;
 for(int x=0;x<11&&!ok;x++)for(int y=0;y<11&&!ok;y++){auto A=cc;if(n0<=2)A.push_back(x);if(n0==1)A.push_back(y);if(set<int>(A.begin(),A.end()).size()!=4)continue;int cf[4];for(int u=0;u<4;u++){int f[3],n=0;for(int b=0;b<4;b++)if(b!=u)f[n++]=A[b];cf[u]=(u%2?-1:1)*tg(f[0],f[1],f[2]);}if(!cf[0]||!cf[n0])continue;bool same=true;for(int j=1;j<n0;j++)same&=cf[j]==cf[0];if(!same)continue;sign0=-cf[0]*cf[n0];assert(abs(sign0)==1);ok=true;}assert(ok);shores[1+sign0]++;}
 int p=shores[0],q0=shores[2],z2=shores[1];if(p>q0)swap(p,q0);assert(q0<48);if(atoms.size()<19||LIM[p][q0]<30-z2){rk=0;break;}
'''+s[a:];return s
def run2():
 a=inspect.getsource(v.run).replace("f.write_text(gen())","f.write_text(gen2())").replace('eight_independent_hall_kuhn.dat','eight_all_lex_augmented.dat').replace('eight_hall_merged_exclusions.dat','eight_all_lex_twice_excluded.dat').replace('raw obstructed by exact Hall alone','raw obstructed by augmented height-side/cap/Hall test').replace('unconsidered geometry','geometry');n={};exec(a,dict(v.__dict__,gen2=gen2),n);n['run']()
if __name__=='__main__':run2()
