from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;d=Path(sys.argv[1]);base=d.parent/(d.stem+'-pre')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_reverse_zero_joint.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();a=s.index('int remd[40]');s=s[:a]+(p/'quota_future.hpp').read_text()+'\n'+s[a:];s=s.replace('if(got)return;int cap=P+b+','if(got||!future(j))return;int cap=P+b+')
# Break symmetry for duplicate owners only after all concurrent changes are safely undone; sort working schedule, then restore E,D list order on return.
s=s.replace('int q=QL::key(PJoint::price),q2=q;','auto savedAv=av;std::stable_sort(av.begin(),av.end(),[](auto x,auto y){const int map[]={3,5,1,0,4,6,7};return std::make_pair(map[x.first],x.second)<std::make_pair(map[y.first],y.second);});suffixQ();int q=QL::key(PJoint::price),q2=q;').replace('high(0,0,G,q,q2);av.resize(old);','high(0,0,G,q,q2);av=savedAv;av.resize(old);')
s=s.replace('frames=lifts=partitions=physical=ZeroY::ttset','quotaNodes=quotaPass=0;frames=lifts=partitions=physical=ZeroY::ttset').replace('<<" paired-low "<<PJoint::pass','<<" owner-quota "<<quotaPass<<"/"<<quotaNodes<<" paired-low "<<PJoint::pass');f=d.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O3','-mpopcnt',str(f),'-o',str(d)],check=True)
