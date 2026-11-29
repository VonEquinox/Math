from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);base=dst.parent/(dst.stem+'-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_reverse_zero.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();a=s.index('namespace ZeroY {');s=s[:a]+'#include "'+str(p/'pair_residue.hpp')+'"\n'+s[a:];a=s.index('void high(int j,int last)');s=s[:a]+'#include "'+str(p/'colored_port_dictionary.hpp')+'"\n'+s[a:];s=s.replace('physical++;ZeroY::unknown41();return;','physical++;PortDict::get();return;');s=s.replace('for(auto tt:{0,2})for(int a=0;a<cnt[tt];a++)av.push_back({tt,-1});','');s=s.replace('void prep(){ZeroY::setbase();','void prep(){PJoint::prep();PJoint::starprep();ZeroY::setbase();').replace('void run(){int w=T+','void run(){PortDict::build();PortDict::scans=PortDict::found=0;int w=T+').replace('frames++;combined=a;','frames++;PJoint::initPrice(a,k);combined=a;').replace('<<" degree-sets "<<ZeroY::ttset','<<" exact-C3-vectors "<<PortDict::table.size()<<" priced-systems "<<PortDict::found<<" degree-sets "<<ZeroY::ttset')
out=dst.with_suffix('.cpp');out.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(out),'-o',str(dst)],check=True)
