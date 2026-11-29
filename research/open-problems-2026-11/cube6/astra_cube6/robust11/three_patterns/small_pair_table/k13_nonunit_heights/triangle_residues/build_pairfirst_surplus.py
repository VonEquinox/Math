from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);base=dst.parent/(dst.stem+'-zero-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_pairfirst_full.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();a=p.parent/'native_layers/atoms_parity.cpp';core=a.read_text()
# sig is a physical singleton demand; only replacements in lower full/orientation routines, not layer T/P calculations.
assert 'odeg[i]=d[i]-k+ones[i]+b' in core and 'D[i]-k+ones[i]+b' in core
core=core.replace('d[i]-k+ones[i]+b','d[i]-sig[i]+ones[i]+b').replace('D[i]-k+ones[i]+b','D[i]-sig[i]+ones[i]+b').replace('sc==7*k','sc>=7*k');s=s.replace('#include "'+str(a)+'"',core)
a=p/'zero_triangle.hpp';core=a.read_text().replace('3*Y+baseU[i]','3*Y+baseU[i]-2*(sig[i]-k)').replace('if(kinds[j]!=7)','if(kinds[j]<7)').replace('hrows.clear();baseU={};hp={};','hrows.clear();baseU={};hp={};sig.fill(k);for(int j=0;j<pick.size();j++)if(kinds[j]==9)sig[pick[j]]++;');s=s.replace('#include "'+str(a)+'"',core)
s=s.replace('V C[462],ec[21];','V C[462],ec[21],ec2[21],sc9[7];').replace('vector<vector<int>> eperm;','vector<vector<int>> eperm,vperm;')
s=s.replace('int gi=0;I7 p','for(int e=0;e<21;e++)ec2[e].y=ec[e].x;for(int t=0;t<35;t++)for(int i:tc[t])sc9[i].y|=U64(1)<<t;int gi=0;I7 p')
s=s.replace('eperm.push_back(x);gi++;','eperm.push_back(x);vperm.emplace_back(pi.begin(),pi.end());gi++;');
s=s.replace('t==7?21:fam[t].size()','t==9?7:t>=7?21:fam[t].size()').replace('t==7?j:fam[t][j]','t>=7?j:fam[t][j]').replace('t==7?ec[j]:C[r]','t==9?sc9[j]:t==8?ec2[j]:t==7?ec[j]:C[r]').replace('t==7?eperm[g][r]:act[g][r]','t==9?vperm[g][r]:t>=7?eperm[g][r]:act[g][r]')
s=s.replace('int co[8]{}','int co[10]{}').replace('co[7]=P+(h-k+60)%3;','int del=(h-k+60)%3;co[7]=P+(del==1);co[8]=(del==2);co[9]=-7*k;for(int r=0;r<7;r++)co[9]+=cnt[r]*accumulate(rr[fam[r][0]].S.begin(),rr[fam[r][0]].S.end(),0);assert(co[9]>=0);').replace('{0,1,2,3,4,7}', '{0,1,2,3,4,7,8,9}').replace('a==7?21:fam[a].size(),nb=b==7?21:fam[b].size()','a==9?7:a>=7?21:fam[a].size(),nb=b==9?7:b>=7?21:fam[b].size()')
assert 'vperm[g][r]' in s and 'co[8]=(del==2)' in s and '-2*(sig[i]-k)' in s and 'hrows.clear();baseU={};hp={};sig.fill(k);' in s
out=dst.with_suffix('.cpp');out.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(out),'-o',str(dst)],check=True)
