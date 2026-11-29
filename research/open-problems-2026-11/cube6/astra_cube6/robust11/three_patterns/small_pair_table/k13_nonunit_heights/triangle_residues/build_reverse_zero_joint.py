from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dest=Path(sys.argv[1]);base=dest.parent/(dest.stem+'-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_reverse_zero.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text().replace('namespace ZeroY{','namespace ZeroY{') # actual include below
g=s.index('namespace ZeroY {');s=s[:g]+''.join('#include "'+str(p/f)+'"\n'for f in ['pair_residue.hpp','quotient_lut.hpp','quota_closure.hpp'])+s[g:]
s=s.replace('if(!remain)exact();return;','if(!remain){static const vector<int>emp;if(PJoint::test(hrows,emp,emp))exact();}return;').replace('ni[i]=u/3;self(self,i+1,remain-o);','ni[i]=u/3;PJoint::actualdeg[i]=o;self(self,i+1,remain-o);')
s=s.replace('int k;','int k;');s=s.replace('void prep(){ZeroY::setbase();','void prep(){ZeroY::setbase();PJoint::prep();PJoint::starprep();QBridge::prep();')
s=s.replace('do{for(int t=0;t<35;t++){int m=0;for(int i:tc[t])m|=1<<perm[i];','do{I7 inv;for(int i=0;i<7;i++)inv[perm[i]]=i;for(int t=0;t<35;t++){int m=0;for(int i:tc[t])m|=1<<inv[i];')
s=s.replace('void high(int j,int last){if(got)return;', '''int remd[40],reme[40],remc[40];I7 DtHold;
void high(int j,int last,vector<int>const&G,int q1,int q2){if(got)return;int cap=P+b+(h-k+60)%3;if(!QL::test(q1,cap+2*remd[j]+reme[j],remc[j])||!QL::test(q2,cap+reme[j],remc[j]+remd[j]))return;''')
s=s.replace('int r=V[a];ZeroY::hrows.push_back(r);','int r=V[a];bool ok=true;for(int g:G)if(act[g][r]<r){ok=false;break;}if(!ok)continue;vector<int>H;for(int g:G)if(act[g][r]==r)H.push_back(g);ZeroY::hrows.push_back(r);')
s=s.replace('high(j+1,a);','high(j+1,a,H,QL::mov(q1,21+r),QL::mov(q2,ty==3?QBridge::oppos[r]:21+r));')
s=s.replace('void owners(int ty,int j,int n){','void owners(int ty,int j,int n,vector<int>const&G){').replace('owners(3,0,cnt[3]);','owners(3,0,cnt[3],G);')
s=s.replace('high(0,0);av.resize(old);','''int q=QL::key(PJoint::price),q2=q;remd[av.size()]=reme[av.size()]=remc[av.size()]=0;for(int f=(int)av.size()-1;f>=0;f--){auto[ty,t]=av[f];remd[f]=remd[f+1]+(ty==3);reme[f]=reme[f+1]+(ty==4);remc[f]=remc[f+1]+(ty==2);if(ty==3)q2=QL::mov(q2,483+t);}high(0,0,G,q,q2);av.resize(old);''')
s=s.replace('if(rem[t]){rem[t]--;av.push_back({ty,t});owners(ty,t,n-1);','if(rem[t]){bool ok=true;for(int g:G)if(map35[g][t]<t){ok=false;break;}if(!ok)continue;vector<int>H;for(int g:G)if(map35[g][t]==t)H.push_back(g);rem[t]--;av.push_back({ty,t});owners(ty,t,n-1,H);')
s=s.replace('lifts++;rem=combined;owners(4,0,cnt[4]);','lifts++;rem=combined;owners(4,0,cnt[4],G);')
s=s.replace('frames++;combined=a;','frames++;PJoint::initPrice(a,k);{int cc=QL::key(PJoint::price),cap=P+b+(h-k+60)%3;if(!QL::test(cc,cap+2*cnt[3]+cnt[4],cnt[2]))continue;}combined=a;')
s=s.replace('setup();ReverseZero::run();','setup();PJoint::memo.clear();PJoint::visits=PJoint::pass=0;ReverseZero::run();')
s=s.replace('<<" degree-sets "<<ZeroY::ttset','<<" paired-low "<<PJoint::pass<<" degree-sets "<<ZeroY::ttset')
f=dest.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(dest)],check=True)
