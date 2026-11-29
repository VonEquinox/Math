from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);src=Path(sys.argv[2])if len(sys.argv)>2 else Path('/tmp/euler-walsh-splitrare.cpp')
if not src.exists():subprocess.run([sys.executable,'-B',p/'build_split_rare.py',src.with_suffix('')],check=True)
s=src.read_text();u='ViewR getRare(Sig sg)';assert s.count(u)==1;s=s.replace(u,'ViewR getRareSlow(Sig sg)');k='void accept(Two const&r)';assert s.count(k)==1;s=s.replace(k,(p/'rare_direct_address.hpp').read_text()+'\n'+k)
s=s.replace('W=raw;PhyWalsh::splitQueries=','W=raw;PhyWalsh::SparseBank::probes=PhyWalsh::SparseBank::rows=0;PhyWalsh::splitQueries=').replace('<<" split-rare-queries "<<','<<" direct-address-queries "<<PhyWalsh::SparseBank::probes<<" address-genuine-upper "<<PhyWalsh::SparseBank::rows<<" split-rare-queries "<<')
f=out.with_suffix('.cpp');f.write_text(s);subprocess.run(['g++','-std=c++17','-O0','-g0','-mpopcnt','-fno-var-tracking','--param','ggc-min-expand=6','--param','ggc-min-heapsize=2048',str(f),'-o',str(out)],check=True)
