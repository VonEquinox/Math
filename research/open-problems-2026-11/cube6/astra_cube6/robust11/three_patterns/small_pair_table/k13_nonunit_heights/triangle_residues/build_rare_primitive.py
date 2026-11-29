from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);base=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-negd-raw.cpp')
if not base.is_file():subprocess.run([sys.executable,'-B',p/'build_negative_quota.py',base.with_suffix('')],check=True)
s=base.read_text();H=(p/'high_native_hall.hpp').read_text().replace('neg=0,capTot=0;','neg=0,capTot=0,odd=0;').replace('neg+=std::max(0,-v);','neg+=std::max(0,-v);odd+=v>0&&(v&1);').replace('neg>c||capTot<e','neg>c||neg+odd>b+2*c||(b==0&&c==1&&neg==0&&odd==0)||capTot<e')
s=s.replace('#include "'+str(p/'high_native_hall.hpp')+'"',H)
z='HHall::prepare();if(Fixm::active()';assert z in s
s=s.replace(z,'HHall::prepare();if(!HHall::pass(0))return;if(Fixm::active()')
z='if(!rem){if(!possible(false))return;untyped++;';M=(p/'mark_cap_range.hpp').read_text();assert z in M
M=M.replace(z,'if(!rem){if(!possible(false)||!SharpMark::can())return;untyped++;')
M='''namespace SharpMark{long long tests=0,keep=0;bool can(){if(!Fixm::active())return true;tests++;int sum=0;I7 r{},uu{};for(int i=0;i<7;i++){int a=C0+aa[i]+tdeg[i];r[i]=(a%5+5)%5;if(r[i]>P)return false;sum+=r[i];uu[i]=(r[i]-a)/5;}if(sum!=2*P)return false;for(int e=0;e<21;e++){int x=edgeP[e][0],y=edgeP[e][1];if(r[x]+r[y]>P)continue;int d=0,o=0,tot=0;for(int i=0;i<7;i++){int v=uu[i]-(i==x||i==y?(k-h)/5:0);tot+=v;d+=std::max(0,-v);o+=(v>0&&(v&1));}if(tot!=b+2*cnt[4]||d>cnt[2]||d+o>b+2*cnt[2]||(b==0&&cnt[2]==1&&d==0&&o==0))continue;keep++;return true;}return false;}}\n'''+M
s=s.replace('#include "'+str(p/'mark_cap_range.hpp')+'"',M).replace('W=raw;NegD::tested=','W=raw;SharpMark::tests=SharpMark::keep=0;NegD::tested=').replace('<<" NegD "<<','<<" sharp-raw "<<SharpMark::tests<<" sharp-kept "<<SharpMark::keep<<" NegD "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-mpopcnt','-O1','-g0','--param','ggc-min-expand=8','--param','ggc-min-heapsize=4096',str(f),'-o',str(out)],check=True)
