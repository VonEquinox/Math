from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;s=Path('/tmp/euler-tri-joint.cpp').read_text()
a=s.index('void orientZ(');b=s.index('vector<pair<int,int>> atom;',a);s=s[:a]+'long long semivalid=0,parpass=0;\n'+s[b:]
a=s.index('void orientAll(');b=s.index('void preAtoms()',a);s=s[:a]+s[b:];s=s.replace('preSwap();','')
s=s.replace('#include <random>','').replace('mt19937_64 rng(012345671);','U64 rng_state=12345671;auto rng=[&](){rng_state^=rng_state<<13;rng_state^=rng_state>>7;rng_state^=rng_state<<17;return rng_state;};')
f=Path('/tmp/euler-tri-joint-lean.cpp');f.write_text(s)
subprocess.run(['g++','-std=c++17','-O1','-fno-rtti','-fno-exceptions','--param','ggc-min-expand=6','--param','ggc-min-heapsize=2048',str(f),'-o','/tmp/euler-tri-joint'],check=True)
