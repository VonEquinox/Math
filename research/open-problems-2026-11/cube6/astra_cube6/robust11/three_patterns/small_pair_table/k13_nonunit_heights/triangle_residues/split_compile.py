from pathlib import Path
import subprocess,sys,os
p=Path(__file__).resolve().parent;f=Path('/tmp/euler-tri-joint-lean.cpp')
if not f.exists():raise SystemExit('run the source generator lean_joint.py first')
s=f.read_text();a=s.index('#include "'+str(p/'orientation_xor.hpp')+'"');b=s.index('I35 W0{}',a)
s0=s[:a];inc='#include "'+str(p/'joint_interface.hpp')+'"\n'
M=[s0,inc+'#include "'+str(p/'orientation_xor.hpp')+'"\n',inc+s[b:]]
for i,z in enumerate(M):
 f=Path(f'/tmp/euler-tri-joint-{i}.cc');f.write_text(z);subprocess.run(['g++','-std=c++17','-O2','-fno-exceptions','-fno-rtti','--param','ggc-min-expand=15','--param','ggc-min-heapsize=3072','-c',str(f),'-o',str(f.with_suffix('.o'))],check=True)
subprocess.run(['g++']+[f'/tmp/euler-tri-joint-{i}.o'for i in range(3)]+['-o','/tmp/euler-tri-joint'],check=True)
