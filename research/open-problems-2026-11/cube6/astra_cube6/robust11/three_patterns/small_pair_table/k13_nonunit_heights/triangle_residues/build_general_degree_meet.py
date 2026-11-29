from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else dst.with_name(dst.stem+'-base.cpp')
if len(sys.argv)<=2:subprocess.run([sys.executable,'-B',p/'build_degree_meet.py',src.with_suffix('')],check=True)
h=(p/'D_degree_intersection.hpp').read_text().replace('int r3[35][7];','I7 extraU{};vector<int>exrows;int r3[35][7];')
h=h.replace('Tight41::test(rrD,E,X)','Tight41::test(rrD,E,exrows)').replace('for(auto ls:{&E,(vector<int>const*)&rrD})','for(auto ls:{&E,(vector<int>const*)&rrD,(vector<int>const*)&exrows})')
h=h.replace('int zz=C+wi[i]-3*ei[i]-3*ni[i]+4*u;','int zz=C+wi[i]+extraU[i]-3*ei[i]-3*ni[i]+4*u;')
k=h.index('void run(){if(PortJoin');h=h[:k]+r'''void rare(int ty,int n,int lo,PortJoin::Corpus&E,int C){if(got)return;if(!n){if(ty==0)rare(2,cnt[2],0,E,C);else ends(0,2*b,cnt[3],E,C);return;}for(int v=lo;v<(int)fam[ty].size()&&!got;v++){int r=fam[ty][v];for(int i=0;i<7;i++)extraU[i]+=Quota::U[r][i];exrows.push_back(r);rare(ty,n-1,v,E,C);exrows.pop_back();for(int i=0;i<7;i++)extraU[i]-=Quota::U[r][i];}}
'''+h[k:]
h=h.replace('&&cnt[0]==0&&cnt[2]==0','').replace('ends(0,2*b,cnt[3],E,13*k-8*z-3*cnt[5]+2*b+cnt[3]-4*cnt[4]);','extraU={};exrows.clear();rare(0,cnt[0],0,E,13*k-8*z-3*cnt[5]+2*b+cnt[3]-4*cnt[4]);')
h=h.replace('if(!cnt[0]&&!cnt[2]&&cnt[3]<=8&&cnt[4]<=8&&b<=4)','if(cnt[0]+cnt[2]<=4&&cnt[3]<=8&&cnt[4]<=8&&b<=7)')
s=src.read_text().replace('#include "'+str(p/'D_degree_intersection.hpp')+'"',h);f=dst.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O1','-g0','-mpopcnt',str(f),'-o',str(dst)],check=True)
