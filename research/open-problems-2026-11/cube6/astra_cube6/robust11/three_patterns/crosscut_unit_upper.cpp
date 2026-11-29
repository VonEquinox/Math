// Stream marked excess lists. The ordinary high solver is shared with the nonunit branches, but pre-filter high counts by the independently exhaustive 9-orbit census.
#define main previous_pair_upper_main
#include "pair_double_upper.cpp"
#undef main
map<array<int,7>,vector<array<int,9>>> census;bool allow[53][4][7];struct Arc{vector<int>cs;int a;};map<pair<int,uint64_t>,vector<Arc>> pool32;W normal{},pointW[64];long long ct[53]{};
uint64_t modkey(W const&w){uint64_t k=0;int j=0;for(int q:AB)k|=(uint64_t)(w[q]&3)<<(2*j++);for(int q:AA)k|=(uint64_t)(w[q]&3)<<(2*j++);return k;}
int main(int ac,char**av){assert(ac==7);int lowid=atoi(av[4]),hiid=atoi(av[5]);ifstream cc(av[1]);string l;while(getline(cc,l)){if(l[0]!='N')continue;istringstream s(l);string a;s>>a;array<int,9>n;array<int,7>e;for(int&v:n)s>>v;s>>a;for(int&v:e)s>>v;census[e].push_back(n);}assert(census.size()<=53);
 int k0=0;for(auto &[e,L]:census){for(auto&n:L){assert(n[0]<=3&&n[1]+n[6]<=6);allow[k0][n[0]][n[1]+n[6]]=true;}k0++;}
 init();for(int s=0;s<64;s++)for(int q:Q){pointW[s][q]=pc(s&q)%2?-1:1;if(s&&s!=3)normal[q]+=11*pointW[s][q];}
 ifstream normf(av[6]);int nv,nt;normf>>nv>>nt;vector<W>native(nv);for(auto&w:native){for(int j=0;j<64;j++){int z;normf>>z;for(int q:Q)w[q]+=z*pointW[j][q];}}assert(normf.good());
 vector<int>c;W w{};auto rec=[&](auto&&self,int i)->void{pool32[{w[126],modkey(w)}].push_back({c,(int)c.size()});if(c.size()==3)return;for(int j=i;j<10;j++){int id=high32[j];c.push_back(id);for(int q:Q)w[q]+=fw[id][q];self(self,j);for(int q:Q)w[q]-=fw[id][q];c.pop_back();}};rec(rec,0);T=nt;
 ifstream f(av[2]);low.open(av[3]);long long lines=0;int last=-1;while(getline(f,l)){if(l.empty())continue;const char*s=l.c_str();int g=0;while(*s>='0'&&*s<='9')g=g*10+*s++-'0';seq=lines++;if(g>=hiid)break;if(g<lowid)continue;group=g;ct[g]++;if(g!=last){if(last>=0)cout<<"profile "<<last<<" targets "<<ct[last]<<" odd-quartic "<<stat[last][1]<<" whole-fourth "<<stat[last][2]<<endl;last=g;}
 while(*s&&*s!='E')s++;assert(*s=='E');s++;int V[28],n=0,frame=-1;while(*s){while(*s==' ')s++;if(!*s)break;int v=0;while(*s>='0'&&*s<='9')v=v*10+*s++-'0';if(v>=64){assert(frame<0);frame=v-64;}else{assert(v>0&&v!=3&&n<27);V[n++]=v;}}
 assert(frame>=0&&frame<nv);y=native[frame];int c6[7],total=0;for(int j=0;j<7;j++){int v=y[127^(1<<j)];for(int k=0;k<n;k++)v+=pointW[V[k]][127^(1<<j)];c6[j]=v;total-=v;}unsigned ab=0;for(int a=0;a<=3;a++){int xx=total-35*a;if(xx<0||xx%20||xx/20>6||!allow[g][a][xx/20])continue;bool good=true;for(int j=0;j<2;j++){int v=c6[j]+5*a;if(v<0||v%10||v>10*a)good=false;}for(int j=2;j<7;j++){int v=-c6[j]-5*a;if(v<0||v%10)good=false;}if(good)ab|=1u<<a;}if(!ab)continue;
 for(int k=0;k<n;k++)for(int q:Q)y[q]+=pointW[V[k]][q];auto it=pool32.find({c6[0],modkey(y)});if(it==pool32.end())continue;for(auto&e:it->second)if(ab>>e.a&1)check32(e.cs,e.a,(total-35*e.a)/20);}
 if(last>=0)cout<<"profile "<<last<<" targets "<<ct[last]<<" odd-quartic "<<stat[last][1]<<" whole-fourth "<<stat[last][2]<<endl;return 0;}
