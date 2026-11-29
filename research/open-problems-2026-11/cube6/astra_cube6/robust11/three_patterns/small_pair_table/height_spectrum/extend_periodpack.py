"""Generate a packing checker for a 32-face subdeck plus exactly one external true face; each real-positive is independently checked in original coordinates."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/'deck_packing.cpp').read_text()
def sub(a,b):
 global s
 assert s.count(a)==1;s=s.replace(a,b)
sub('int Q=3,K=17;', 'int Q=3,K=18,EX=-1;')
sub('cap[Q-1]=20-req;', 'cap[Q-1]=20-req;assert(EX>=0);for(U vv=mask[EX];vv;vv&=vv-1)cap[__builtin_ctzll(vv)]++;')
sub('assert(ac==3||ac==4);req=atoi(av[2]);if(ac==4)K=atoi(av[3]);','assert(ac==5);req=atoi(av[2]);int from=atoi(av[3]),to=atoi(av[4]);')
sub('Solver s(deck);s.rec(s.L0,s.U0);if(s.yes){cout<<"TRUE "<<id<<" remain";', 'if(id<from||id>=to)continue;int checked=0;for(int im=1;im>=0;--im)for(EX=0;EX<462;EX++){if((int)((mask[EX]>>(Q-1))&1)!=im)continue;Solver s(deck);s.rec(s.L0,s.U0);if(s.yes){cout<<"TRUE "<<id<<" remain "<<EX;')
sub('nc++;total+=s.nodes;cout<<"COMPLETE "<<id<<" NO nodes "<<s.nodes<<" integer_dual "<<s.closed<<endl;}', 'checked++;total+=s.nodes;}nc++;cout<<"COMPLETE "<<id<<" ALL "<<checked<<" external additions integer nodes total "<<total<<endl;}')
Path(sys.argv[1]).write_text(s)
