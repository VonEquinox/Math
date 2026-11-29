from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent;dst=Path(sys.argv[1]);base=dst.parent/(dst.stem+'-paired-base')
if len(sys.argv)>2:src=Path(sys.argv[2])
else:subprocess.run([sys.executable,'-B',p/'build_paired.py',base],check=True);src=base.with_suffix('.cpp')
s=src.read_text();assert 'PJoint::starprep();readSeeds' in s and 'PJoint::initPrice(W0,k)' in s
scope={'s':s,'p':p};exec((p/'quota_add.h').read_text(),scope);s=scope['s'].replace('PJoint::starprep();readSeeds','PJoint::starprep();QBridge::prep();readSeeds')
assert 'owners(0,w,root,q0)'in s and 'QL::remainE' in s and 'QBridge::prep();readSeeds'in s
out=dst.with_suffix('.cpp');out.write_text(s);subprocess.run(['g++','-std=c++17','-O2','-mpopcnt','-fno-rtti','-fno-exceptions','--param','ggc-min-expand=15','--param','ggc-min-heapsize=2048',str(out),'-o',str(dst)],check=True)
