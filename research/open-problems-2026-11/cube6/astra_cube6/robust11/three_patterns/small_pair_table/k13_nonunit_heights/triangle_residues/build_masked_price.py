from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-rare-prices.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_rare_primitive.py',base.with_suffix('')],check=True)
s=base.read_text();pat='namespace HHall{';assert s.count(pat)==1;s=s.replace(pat,pat+'''
long long nest=0,nestReject=0;bool checkprice(int next,int c,int D,int eo,std::array<int,7>const&a,int O){nest++;int F[130],G[130],M[130];int z=1;F[0]=G[0]=M[0]=0;for(auto [A,n]:unions[next]){int sm=0;for(unsigned x=A;x;x&=x-1)sm+=a[__builtin_ctz(x)];F[z]=n-sm;G[z]=F[z]-__builtin_popcount(A&O);M[z]=A;z++;}int val=D;for(int i=0;i<z;i++)for(int j=0;j<z;j++)if((M[i]&M[j])==M[j]){val=std::max(val,D+F[i]+G[j]);if(val>c){nestReject++;return false;}}if(!b&&c==1&&!val){nestReject++;return false;}return true;}
'''.replace('long long nest=','extern std::vector<std::pair<unsigned,int>> unions[24];\\nlong long nest=').replace('\\n','\n'))
pat='std::array<int,7> cap{};bool ok=true;for(int i=0;i<7;i++){int v=baseM'
assert pat in s;s=s.replace(pat,'std::array<int,7> cap{},freea{};int oddMask=0;bool ok=true;for(int i=0;i<7;i++){int v=baseM').replace('neg+=std::max(0,-v);odd+=v>0&&(v&1);','neg+=std::max(0,-v);odd+=v>0&&(v&1);freea[i]=std::max(0,v)/2;if(v>0&&(v&1))oddMask|=1<<i;')
pat='if(ok){passed++;return true;}}return false;}';assert s.count(pat)==1;s=s.replace(pat,'if(ok&&checkprice(next,c,neg,e,freea,oddMask)){passed++;return true;}}return false;}').replace('W=raw;SharpMark::tests=','W=raw;HHall::nest=HHall::nestReject=0;SharpMark::tests=').replace('<<" sharp-raw "<<','<<" masked-price "<<HHall::nest<<" masked-cut "<<HHall::nestReject<<" sharp-raw "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
