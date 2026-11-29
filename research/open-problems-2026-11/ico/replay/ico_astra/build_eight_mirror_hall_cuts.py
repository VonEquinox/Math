"""Instrument the max-flow discovery only to recover a human-checkable integer Hall witness on each orientation, never accept flow value without a violated cut. The checking program uses no flow solver."""
from pathlib import Path
h=Path(__file__).resolve().parent;s=(h/'eight_mirror_capacity.cpp').read_text()
s=s.replace('assert(ac==5);ifstream sc','assert(ac==6);ofstream co(av[5]);ifstream sc')
s=s.replace('else{const int K=p3[n];int ic=', 'else{vector<long long>cut;const int K=p3[n];int ic=')
s=s.replace('if(bad)continue;const int s=','if(bad){cut.push_back(0);continue;}const int s=')
s=s.replace('if(H.flow(s,t)==30){ngood++;if(first<0)first=ic;}}cache[key]','if(H.flow(s,t)==30){ngood++;if(first<0)first=ic;cut.push_back(-1);}else{long long bits=0;int dm=0,sh=0,lg=0;for(int i=0;i<K;i++)if(X.acc[i]&&H.lv[2*K+i]<0){bits|=1LL<<i;dm+=X.acc[i];}for(int i=0;i<K;i++){bool adj=0;for(int j=0;j<K;j++)if((bits>>j&1)&&fits[n][i][j])adj=1;if(adj)sh+=ch[i],lg+=ch[K+i];}assert(dm>sh+min(20,lg));cut.push_back(bits);}}if(!ngood){co<<n<<" "<<key.size();for(int q:key)co<<" "<<q;co<<" "<<cut.size();for(auto w:cut)co<<" "<<w;co<<"\\n";}cache[key]')
(h/'eight_mirror_hall_cuts.cpp').write_text(s)
