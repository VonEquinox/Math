// Compile-time exact necessary inequalities, batched across all type histograms.
// min/max of each nonnegative projection on each layer permits point upper constraints.
#define main hidden_moment_main
#include "sig_moments.cpp"
#undef main
using Vec=vector<int>;struct Prof{int id;vector<pair<int,int>>ct;};
int main(int ac,char**av){
 int K=atoi(av[1]);string prefix=av[2],cards=av[3],choice=av[4],output=av[5];
 vector<vector<int>>D;vector<int>Et;
 {ifstream f(prefix+".graphs");int g,m,e,o,n;while(f>>g>>m>>e>>o>>n){Et.push_back(e);D.emplace_back(63);for(int&x:D.back())f>>x;}}
 ifstream fty(cards);int T;fty>>T;vector<array<int,3>>type(T);map<array<int,3>,int>ti;for(int j=0;j<T;j++){for(int&x:type[j])fty>>x;ti[type[j]]=j;}
 map<int,vector<Prof>> opts;int e,oid,sz;
 while(fty>>e>>oid>>sz){Prof p;p.id=oid;for(int j=0;j<sz;j++){int t,q;fty>>t>>q;p.ct.emplace_back(t,q);}opts[e].push_back(move(p));}
 make();auto prior=F;auto oldhp=ehit;F.clear();ehit.clear();for(int i=0;i<63;i++)add({1ull<<i,0,0},{1,0,0});
 for(auto &v:prior)add(v.b,v.a);
 // Skew predicates using all pairs of singleton points and all incidence-stars
 // on top of ordinary Walsh and contracted layer rows.
 for(int i=0;i<63;i++)for(int j=i+1;j<63;j++)if(pc(vs[i])==1||pc(vs[j])==1)add({1ull<<i|1ull<<j,0,0},{1,0,0});
 const int NF=F.size();vector<array<int,3>>mi(NF),ma(NF);for(int q=0;q<NF;q++)for(int l=0;l<3;l++){mi[q][l]=ehit[q][l+1].front();ma[q][l]=ehit[q][l+1].back();}
 vector<int>ct;vector<vector<unsigned char>> raw;{ifstream f("nonedge.bin",ios::binary);U a;while(f.read((char*)&a,8)){
 array<int,3>typ;for(int i=0;i<3;i++)typ[i]=pc(a&lay[i+1]);ct.push_back(ti.count(typ)?ti.at(typ):-1);raw.emplace_back();if(ct.back()==-1)continue;auto&v=raw.back();v.reserve(NF);for(auto&y:F)v.push_back(val(y,a));}}
 set<int>complete;for(int k=6;k<ac;k++){ifstream f(av[k]);string s;while(getline(f,s))if(s.find(" cert 1 ")!=string::npos)complete.insert(stoi(s));}
 ifstream in(choice);ofstream ou(output);int gi,n;long long seen=0,left=0;
 while(in>>gi>>n){vector<int>I(n);for(int&j:I)in>>j;if(complete.count(gi)||I.empty())continue;
 vector<vector<unsigned char>> mx(T,vector<unsigned char>(NF,0)),mn(T,vector<unsigned char>(NF,255));vector<int>freq(T),dh=D[gi];vector<int>threshold(2*NF);
 array<int,3>dl{};for(int i=0;i<63;i++)dl[pc(vs[i])-1]+=dh[i];
 for(int q=0;q<NF;q++){int b=inner_product(dh.begin(),dh.end(),F[q].coeff.begin(),0);threshold[q]=b-inner_product(dl.begin(),dl.end(),mi[q].begin(),0);threshold[NF+q]=-b+inner_product(dl.begin(),dl.end(),ma[q].begin(),0);}
 for(int j:I)if(ct[j]>=0){freq[ct[j]]++;auto &u=mx[ct[j]],&l=mn[ct[j]];auto&x=raw[j];for(int q=0;q<NF;q++){u[q]=max(u[q],x[q]);l[q]=min(l[q],x[q]);}}
 vector<vector<short>>gam(T,vector<short>(2*NF));for(int t=0;t<T;t++)if(freq[t])for(int q=0;q<NF;q++){gam[t][q]=mx[t][q]-inner_product(type[t].begin(),type[t].end(),mi[q].begin(),0);gam[t][NF+q]=inner_product(type[t].begin(),type[t].end(),ma[q].begin(),0)-mn[t][q];}
 int all=0,ok=0;vector<int> ids;
 for(auto&p:opts[Et[gi]]){all++;bool pass=1;for(auto[t,k]:p.ct)if(!freq[t])pass=0;if(!pass)continue;
  for(int q=0;q<2*NF;q++)if(threshold[q]>0){int m=0;for(auto[t,k]:p.ct)m+=k*gam[t][q];if(m<threshold[q]){pass=0;break;}}
  if(pass){ids.push_back(p.id);ok++;}
 }
 ou<<gi<<" "<<all<<" "<<ok;for(int j:ids)ou<<" "<<j;ou<<endl;seen+=all;left+=ok;cout<<gi<<" total "<<all<<" surviving "<<ok<<endl;
 }
 cout<<"TOTAL thresholds "<<2*NF<<" profiles "<<seen<<" box-admissible "<<left<<endl;return 0;
}
