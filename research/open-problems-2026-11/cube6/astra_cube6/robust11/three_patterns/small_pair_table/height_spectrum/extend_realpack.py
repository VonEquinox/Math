"""Adapt integer packing to any true maximal external face; coalesce other outsider roots satisfying the SAME rounded nonnegative dual certificate exactly."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/'deck_packing.cpp').read_text()
def sub(a,b):
 global s
 assert s.count(a)==1;s=s.replace(a,b)
sub('int Q=3,K=17;', 'int Q=3,K=18;U OUT=0;int EX=-1;vector<U>outs;vector<ll>Wy; vector<bool>OK;')
sub('cap[Q-1]=20-req;', 'cap[Q-1]=20-req;for(U vv=OUT;vv;vv&=vv-1)cap[__builtin_ctzll(vv)]++;')
sub('if(slack<0){closed++;return;}', '''if(nodes==1&&slack<0){bigint zero=slack;for(U z=OUT;z;z&=z-1)zero-=y[__builtin_ctzll(z)];for(int i=0;i<(int)outs.size();i++)if(!OK[i]){bigint F=zero;for(U z=outs[i];z;z&=z-1)F+=y[__builtin_ctzll(z)];if(F<0)OK[i]=1;}}if(slack<0){closed++;return;}''')
sub('assert(ac==3||ac==4);req=atoi(av[2]);if(ac==4)K=atoi(av[3]);','''assert(ac==6);req=atoi(av[2]);int from=atoi(av[3]),to=atoi(av[4]);ifstream ex(av[5]);string line;while(getline(ex,line)){istringstream is(line);U m;int d,z,cost;is>>m>>d;for(int j=0;j<7;j++)is>>z;is>>cost;assert(is);if(cost)outs.push_back(m);}assert(outs.size()==4900);''')
sub('Solver s(deck);s.rec(s.L0,s.U0);if(s.yes){cout<<"TRUE "<<id<<" remain";','''if(id<from||id>=to)continue;OK.assign(outs.size(),false);int samples=0;for(int im=1;im>=0;--im)for(EX=0;EX<outs.size();EX++){OUT=outs[EX];if(OK[EX]||(int)((OUT>>(Q-1))&1)!=im)continue;samples++;Solver s(deck);s.rec(s.L0,s.U0);if(s.yes){cout<<"TRUE "<<id<<" outsider_mask "<<OUT<<" remain";''')
sub('nc++;total+=s.nodes;cout<<"COMPLETE "<<id<<" NO nodes "<<s.nodes<<" integer_dual "<<s.closed<<endl;}','''OK[EX]=true;total+=s.nodes;}assert(count(OK.begin(),OK.end(),true)==4900);nc++;cout<<"COMPLETE "<<id<<" external maximal NONUNIT 4900 explicitly solved "<<samples<<" union nodes "<<total<<endl;}''')
Path(sys.argv[1]).write_text(s)
