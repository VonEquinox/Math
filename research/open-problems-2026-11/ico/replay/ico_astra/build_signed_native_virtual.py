from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent
for n in(10,9):
 f=h/'ten_nine'/f'fixedStatusNative{n}.cpp';s=f.read_text();assert s.count('bool rec(M used,M pending)')==1;s=s.replace('bool rec(M used,M pending)',(h/'native_signed_virtual.hpp').read_text()+'\nbool rec(M used,M pending)');s=s.replace('sfcPrep();int anc=','sfcPrep();svPrep();int anc=');s=s.replace('if(!sfcCheck(used,pending))return false;','if(!svCheck(used,pending)||!sfcCheck(used,pending))return false;');s=s.replace('<<"scalar-kernel-fails "', '<<"signed-virtual-fail "<<svRej<<" signed-virtual-trim "<<svTrim<<" scalar-kernel-fails "');dest=h/'ten_nine'/f'signVirtualNative{n}.cpp';dest.write_text(s);subprocess.run(['g++','-O0','--param','ggc-min-expand=3','--param','ggc-min-heapsize=8192','-std=c++17','-I',str(h),dest,'-o',f'/tmp/ico9sixpure/signVirtualNative{n}'],check=True);print('built',n,flush=True)
