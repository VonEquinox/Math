from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent
for n in(9,10):
 p=Path('/tmp/ico9sixpure/robustNative.cpp')if n==9 else h/'ten_eight/robustNative10.cpp';s=p.read_text();s=s.replace('bool rec(M used,M pending)',(h/'actual_native_contraction.hpp').read_text()+'\nbool rec(M used,M pending)');s=s.replace('int nt;cin>>nt;','sfcStart();int nt;cin>>nt;');s=s.replace('assert(mustNative);int anc=','assert(mustNative);sfcPrep();int anc=')
 s=s.replace('if(sz(uni)<sz(pending))return false;',"""if(!sfcCheck(used,pending))return false;best=1000;uni=0;for(M tt=pending;tt;tt&=tt-1){int v=__builtin_ctzll(tt);uni|=domAll[v];if(sz(domAll[v])<=best){best=sz(domAll[v]);d=domAll[v];target=v;}}if(sz(uni)<sz(pending))return false;""").replace('<<"fiber-empty "','<<"scalar-kernel-fails "<<sfcFails<<" scalar-centre-domain-trim "<<sfcTrim<<" fiber-empty "')
 dest=h/'ten_nine'/f'fixedStatusNative{n}.cpp';dest.write_text(s);subprocess.run(['g++','-O2','-std=c++17','-I',str(h),dest,'-o',Path('/tmp/ico9sixpure')/f'fixedStatusNative{n}'],check=True);print('built',n,flush=True)
