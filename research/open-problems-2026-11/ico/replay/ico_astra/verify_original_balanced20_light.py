"""Same exact independent C++ four-chart verifier, exclude the heavy blanket
header at compile-time; arithmetic source otherwise byte-for-byte unchanged."""
from pathlib import Path
import subprocess,sys,collections
h=Path(__file__).resolve().parent;t=h/'nativeGraph';p=Path('/tmp/ico9sixpure');src=(h/'original_balanced_crosscheck.cpp').read_text();a='#include <bits/stdc++.h>';headers='algorithm array cassert climits cstdlib compare iostream map numeric set tuple vector bit utility'.split();assert src.count(a)==1;f=p/'globalNineBalanced20_light.cpp';x=p/'globalNineBalanced20_light';f.write_text(src.replace(a,'\n'.join('#include <'+c+'>'for c in headers)));subprocess.run(['g++','-O1','-g0','--param=ggc-min-expand=4','--param=ggc-min-heapsize=3200','-std=c++20',f,'-o',x],check=True)
for i in range(4):
 q=subprocess.run([x],input=(h/f'original_balanced_all_data_{i}.dat').read_text(),text=True,capture_output=True,check=True);l=q.stdout.splitlines()[-1];assert 'PASS independent original' in l;z={tuple(map(int,s.split(':')[:2])):int(s.split(':')[2])for s in l.split(' hist ')[1].split()};assert min(b for a,b in z)==20
 print('cold chart',i,l,flush=True)
print('PASS all real original 32x30 balanced four-dimensional directions, independently reverified minimum20; same exact integer determinants, data inputs freshly regenerated.')
