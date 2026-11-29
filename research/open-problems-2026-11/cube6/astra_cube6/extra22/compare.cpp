#define main ignore_main
#include "quartic22.cpp"
#undef main
using Obj=pair<vector<int>,vector<int>>;
set<Obj> readsets(const string&P,const string&H){
 ifstream fs(P),hs(H);map<int,R>pat;string line;while(getline(fs,line)){istringstream in(line);int ix,r;in>>ix;while(in>>r)pat[ix].push_back(r);}
 map<int,pair<R,R>>groups;set<Obj>out;
 while(getline(hs,line)){istringstream in(line);int id,ix,c;in>>id>>ix;R h;while(in>>c)h.push_back(c);
  if(!groups.count(id)){R best,gs,x;
   for(int g=0;g<(int)pm.size();g++){x.clear();for(int r:pat[id])x.push_back(pm[g][r]);sort(x.begin(),x.end());if(best.empty()||x<best){best=x;gs.clear();}if(x==best)gs.push_back(g);}groups[id]={best,gs};
  }auto &pp=groups[id];R best,x;for(int g:pp.second){x.clear();for(int j:h)x.push_back(pc[g][j]);sort(x.begin(),x.end());if(best.empty()||x<best)best=x;}
  if(!out.insert({pp.first,best}).second){cerr<<"duplicate high case"<<endl;exit(1);}
 }return out;
}
int main(int ac,char**v){init();auto a=readsets(v[1],v[2]),b=readsets(v[3],v[4]);if(a!=b){cerr<<"sets differ"<<endl;return 1;}cout<<"PASS: "<<a.size()<<" complete (surplus, fixed high multiset)-orbits identical after S7 canonicalization."<<endl;}
