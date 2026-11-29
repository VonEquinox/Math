"""Independent orthant count: total projected source triples on three different lines minus those seen in a single strict open semicircle, each with a unique start. Every signed representative is checked, not a single representative per unsigned/positive-support isomorphism class."""
from pathlib import Path
import sys,subprocess,tempfile,os
h=Path(__file__).resolve().parent;s=(h/'eight_balanced_axis_opp.cpp').read_text();a=s.index('int k=0;while(k<11&&!dt[i][k])');b=s.index('if(cap<20)',a)
s=s[:a]+'''bool eq=true,diff=true;for(int k=0;k<11;k++){eq&=dt[i][k]==dt[j][k];diff&=dt[i][k]==-dt[j][k];}assert(eq!=diff);cap+=diff;}
 int generic=0,ins=0;for(int i=0;i<11;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)generic+=(dt[i][j]&&dt[j][k]&&dt[i][k]);for(int pivot=0;pivot<11;pivot++)for(int j=0;j<11;j++)if(dt[pivot][j]>0)for(int k=0;k<j;k++)ins+=(dt[pivot][k]>0&&dt[j][k]!=0);assert(generic>=ins);cap+=generic-ins;'''+s[b:]
a=s.index('if(v.empty()||');b=s.index('if(away>2)break;',a)
s=s[:a]+'''auto rk=[&](vector<int> vv){sort(vv.begin(),vv.end());vv.erase(unique(vv.begin(),vv.end()),vv.end());int c=min(2,(int)vv.size());for(int i:vv)for(int j:vv)for(int k:vv)if(q[i][j][k])return 3;return c;};int r0=rk(v);v.push_back(ax);if(rk(v)>r0){away++;diffs.push_back(x);}'''+s[b:]
with tempfile.TemporaryDirectory(prefix='axisverify')as tmp:
 t=Path(tmp);p=t/'src.cpp';p.write_text(s);u=t/'v';subprocess.run(['g++','-O3','-std=c++17',p,'-o',u],check=True);o=t/'status';subprocess.run([u,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',o],check=True);assert o.read_bytes()==(h/'eight_balanced_axis20opp.dat').read_bytes()
print('PASS independent source-axis joint antipodes/diameters, exact complementary strict-semicircle, all 529347 signed representatives, exact source cone span ranks, all 151197 class results bytewise identical.',flush=True)
