from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else dst.with_name(dst.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_owner_first.py',src.with_suffix('')],check=True)
s=(p/'owner_first.hpp').read_text();s=s.replace('I7 oi{},ui{},wi{},opr{}','I7 oi{},ui{},wi{},opr{},extra{}')
s=s.replace('2*oi[i]-c0-wi[i]','2*oi[i]-c0-wi[i]-extra[i]');a=s.index('void start(std::');s=s[:a]+r'''
void rare(int ty,int lo,int n,C3 v,vector<int>const&G){if(got)return;if(!n){if(ty==0)rare(2,0,cnt[2],v,G);else pick41(0,b,v,G);return;}for(int j=lo;j<(int)fam[ty].size()&&!got;j++){int r=fam[ty][j];bool ok=true;for(int g:G)if(act[g][r]<r){ok=false;break;}if(!ok)continue;vector<int>H;for(int g:G)if(act[g][r]==r)H.push_back(g);rows.push_back(r);for(int i=0;i<7;i++)extra[i]+=ud[r][i];rare(ty,j,n-1,PJoint::plus(v,PJoint::row[r]),H);for(int i=0;i<7;i++)extra[i]-=ud[r][i];rows.pop_back();}}
'''+s[a:];s=s.replace('assert(cnt[0]==0&&cnt[2]==0);','extra={};').replace('rows.clear();pick41(0,b,PJoint::price,G);','rows.clear();rare(0,0,cnt[0],PJoint::price,G);')
t=src.read_text().replace('#include "'+str(p/'owner_first.hpp')+'"',s);f=dst.with_suffix('.cpp');f.write_text(t);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(dst)],check=True)
