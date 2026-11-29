"""Look for two arbitrary external unit rows added to a 30-row submultiset; exact conditional packing for any completed target."""
from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;out=Path(sys.argv[1]);subprocess.run([sys.executable,'-B',p/'extend_realpack.py',out],check=True);s=out.read_text()
def sub(a,b):
 global s
 assert s.count(a)==1;s=s.replace(a,b)
sub('int Q=3,K=18;U OUT=0;', 'int Q=3,K=19;U EXTRA=0,OUT=0;')
sub('cap[Q-1]=20-req;for(U vv=OUT;','cap[Q-1]=20-req;for(U vv=EXTRA;vv;vv&=vv-1)cap[__builtin_ctzll(vv)]++;for(U vv=OUT;')
sub('if(cost)outs.push_back(m);}assert(outs.size()==4900);','if(!cost)outs.push_back(m);}assert(outs.size()==462);')
sub('OK.assign(outs.size(),false);int samples=0;','int samples=0;map<U,int> native;for(int i=0;i<462;i++)native[mask[i]]=i;for(int down=0;down<(int)outs.size();down++){EXTRA=outs[down];OK.assign(outs.size(),false);for(int j=0;j<down;j++)OK[j]=1;')
sub('cout<<"TRUE "<<id<<" outsider_mask "<<OUT<<" remain";','cout<<"TRUE "<<id<<" remain "<<native.at(EXTRA)<<" "<<native.at(OUT);')
sub('assert(count(OK.begin(),OK.end(),true)==4900);nc++;cout<<"COMPLETE "<<id<<" external maximal NONUNIT 4900 explicitly solved "', 'assert(count(OK.begin(),OK.end(),true)==462);if(down%50==49)cout<<"incomplete block "<<id<<" first "<<down+1<<" of 462"<<endl;}nc++;cout<<"COMPLETE "<<id<<" external unit unordered pairs 106953 explicitly solved "')
out.write_text(s)
