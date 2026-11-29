"""Strengthen the sparse Fourier leaf by native odd support packing and previously certified singleton/triple margins.
--nomargin removes BOTH optional margins. Must not use the packing with more than eleven cuts.
"""
import argparse,sys
from pathlib import Path
p=Path(__file__).resolve().parent
a=argparse.ArgumentParser();a.add_argument('out',type=Path);a.add_argument('--nomargin',action='store_true');x=a.parse_args()
s=(p/'sparse_narrow.cpp').read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,a;s=s.replace(a,b)
rep('struct Row{int id,c,w,s,p,t;U H;array<int,42>F;};','struct Row{int id,c,w,s,p,t;U H;array<int,42>F;U odd=0;};array<int,42>usedOdd{};')
rep('assert(Ed>=4&&Ed<=12);','assert(Ed>=4&&Ed<=11);')
rep('if(r.w==60||r.w==48||r.w==46||r.w==45)R.push_back(r);','if(r.w==60||r.w==48||r.w==46||r.w==45){for(int i=0;i<42;i++)if(!(r.H&~sg[i]))r.odd|=1ULL<<i;assert(r.odd);R.push_back(r);}')
rep('auto&r=R[j];for(int t=0;t<42;t++)sf[t]+=r.F[t];selector.push_back(j);','auto&r=R[j];bool ok=true;for(U g=r.odd;g;g&=g-1)if(usedOdd[__builtin_ctzll(g)]>=2)ok=false;if(!ok)continue;for(U g=r.odd;g;g&=g-1)++usedOdd[__builtin_ctzll(g)];for(int t=0;t<42;t++)sf[t]+=r.F[t];selector.push_back(j);')
rep('selector.pop_back();for(int t=0;t<42;t++)sf[t]-=r.F[t];','selector.pop_back();for(U g=r.odd;g;g&=g-1)--usedOdd[__builtin_ctzll(g)];for(int t=0;t<42;t++)sf[t]-=r.F[t];')
rep('mn[i]=max(-h,cei(-e-a,24));','mn[i]=max({-h,ceil(-1.0)*0+cei(-e-a,24),usedOdd[i]-2});'.replace('ceil(-1.0)*0+',''))
rep('if(2*Ed+3*(h-z)+a>=70&&10*Ed+9*(h-z)+6*z+b>=210&&20*Ed+12*(h-z)+18*z+t>=350)','if(2*Ed+3*(h-z)+a>=70&&10*Ed+9*(h-z)+6*z+b>=210&&20*Ed+12*(h-z)+18*z+t>=350'+(''if x.nomargin else '&&2*Ed+3*(h-z)+a<=70+(nb==0)&&20*Ed+12*(h-z)+18*z+t>=355')+')')
x.out.write_text(s)
