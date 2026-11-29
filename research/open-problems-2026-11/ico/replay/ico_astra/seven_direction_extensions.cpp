// Exhaustive real rank-three single-element extension superset of the independently complete 17 simple six-point projective types.
// Three-term and four-term signed Plucker identities are necessary. We do not require abstract admitted types to be realizable.
#include <bits/stdc++.h>
using namespace std; using U=uint32_t; using Pt=array<int,3>;
int sgn(long long t){return(t>0)-(t<0);}int det(Pt a,Pt b,Pt c){return sgn((long long)a[0]*(b[1]*c[2]-b[2]*c[1])+(long long)a[1]*(b[2]*c[0]-b[0]*c[2])+(long long)a[2]*(b[0]*c[1]-b[1]*c[0]));}
struct Ref{int id;array<int,6> p;unsigned f;};struct Type{array<Pt,6>P;vector<array<int,12>> aut;};vector<Type>T;vector<Pt> tri;int q[7][7][7],ii[6][6];vector<pair<int,int>> ep;U pw[21];unordered_map<U,Ref>lookup6;int cix;
void put(int i,int j,int k,int v){q[i][j][k]=q[j][k][i]=q[k][i][j]=v;q[j][i][k]=q[i][k][j]=q[k][j][i]=-v;}
void prep(string filename){pw[0]=1;for(int i=1;i<21;i++)pw[i]=3u*pw[i-1];for(int i=0;i<6;i++)for(int j=i+1;j<6;j++){ii[i][j]=ii[j][i]=ep.size();ep.push_back({i,j});for(int k=j+1;k<6;k++)tri.push_back({i,j,k});}
 ifstream f(filename);int id,g,n;U a,b;string s;while(f>>id>>a>>b>>n>>g>>s){assert(id==(int)T.size());T.emplace_back();auto&t=T.back();for(auto&x:t.P)for(int&i:x)f>>i;t.aut.resize(g);for(auto&p:t.aut)for(int&i:p)f>>i;
 array<int,6>p={0,1,2,3,4,5};do{int h[20];for(int z=0;z<20;z++){auto[i,j,k]=tri[z];h[z]=det(t.P[p[i]],t.P[p[j]],t.P[p[k]]);}
 for(unsigned f=0;f<64;f++){U v=0;for(int z=0;z<20;z++){auto [i,j,k]=tri[z];int a=__builtin_parity(f&(1u<<i|1u<<j|1u<<k))?-h[z]:h[z];v+=U(1+a)*pw[z];}auto[it,nw]=lookup6.emplace(v,Ref{id,p,f});assert(nw||it->second.id==id);}
 }while(next_permutation(p.begin(),p.end()));}assert(T.size()==17&&lookup6.size()==225792);}
U orbitz(int id,array<int,15>const&z){U best=UINT32_MAX;for(auto&au:T[id].aut){U v=0;for(int e=0;e<15;e++){auto[i,j]=ep[e];int p=au[2*i],r=au[2*j];bool s=(p&1)^(r&1)^((p/2)>(r/2));v+=U(1+(s?-z[e]:z[e]))*pw[ii[p/2][r/2]];}best=min(best,min(v,pw[15]-1-v));}return best;}
map<pair<int,U>,set<pair<int,U>>>classes;set<pair<int,U>>basecanon;long long admitted=0,extensions=0;array<int,15>d;
void accept0(){for(int i=0;i<6;i++){bool ok=false;for(int j=0;j<6;j++)if(i!=j)ok|=q[i][j][6]!=0;if(!ok)return;}admitted++;
 auto own=make_pair(cix,orbitz(cix,d));if(!basecanon.insert(own).second)return;extensions++;auto best=own;
 for(int l=0;l<6;l++){array<int,6>keep{};int at=0;for(int i=0;i<7;i++)if(i!=l)keep[at++]=i;U code=0;bool rank3=false;for(int h=0;h<20;h++){auto[i,j,k]=tri[h];int w=q[keep[i]][keep[j]][keep[k]];rank3|=w!=0;code+=U(1+w)*pw[h];}if(!rank3)continue;
 auto it=lookup6.find(code);if(it==lookup6.end()){cerr<<"noncatalog six-element deletion "<<code<<" in extension of base "<<cix<<"\n";abort();}auto ref=it->second;if(ref.id>best.first)continue;array<int,15>w;
 for(int e=0;e<15;e++){auto[i,j]=ep[e];int a=ref.p[i],b=ref.p[j];int s=__builtin_parity(ref.f&(1u<<i|1u<<j))^(a>b);int v=q[keep[i]][keep[j]][l];w[ii[a][b]]=s?-v:v;}best=min(best,make_pair(ref.id,orbitz(ref.id,w)));}
 classes[best].insert(own);}
struct Term{int x,y,c;};struct R{vector<Term>t;};vector<R>checks[15];
pair<int,int>scalar(array<int,3>P){if(find(P.begin(),P.end(),6)==P.end())return{-1,q[P[0]][P[1]][P[2]]};int inv=0;for(int i=0;i<3;i++)for(int j=0;j<i;j++)inv^=P[i]<P[j];sort(P.begin(),P.end());return{ii[P[0]][P[1]],inv?-1:1};}
void add(vector<array<int,7>>terms){R r;int at=-1;for(auto a:terms){auto[x,c]=scalar({a[0],a[1],a[2]});auto[y,e]=scalar({a[3],a[4],a[5]});if(c&&e){r.t.push_back({x,y,c*e*a[6]});at=max({at,x,y});}}if(at>=0)checks[at].push_back(r);}
void constraints(){for(auto&L:checks)L.clear();for(int k=0;k<7;k++)for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)for(int c=b+1;c<7;c++)for(int e=c+1;e<7;e++)if(k!=a&&k!=b&&k!=c&&k!=e)
 add({{k,a,b,k,c,e,1},{k,a,c,k,b,e,-1},{k,a,e,k,b,c,1}});
 for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)for(int skip=0;skip<7;skip++)if(skip!=a&&skip!=b){vector<int>J;for(int j=0;j<7;j++)if(j!=a&&j!=b&&j!=skip)J.push_back(j);vector<array<int,7>>tmp;for(int h=0;h<4;h++){vector<int>x=J;x.erase(x.begin()+h);tmp.push_back({a,b,J[h],x[0],x[1],x[2],h%2?-1:1});}add(tmp);}}
void dfs(int h){if(h==15){accept0();return;}auto [i,j]=ep[h];for(int s=-1;s<=1;s++){d[h]=s;put(i,j,6,s);bool ok=true;for(auto&r:checks[h]){int a=0,b=0;for(auto[t,x,c]:r.t){int v=c*(t<0?1:d[t])*(x<0?1:d[x]);a|=v>0;b|=v<0;}if(a!=b){ok=false;break;}}if(ok)dfs(h+1);}}
int main(int ac,char**av){assert(ac>=3);prep(av[1]);for(cix=0;cix<17;cix++){for(auto[i,j,k]:tri)put(i,j,k,det(T[cix].P[i],T[cix].P[j],T[cix].P[k]));constraints();auto a=admitted,e=extensions;dfs(0);cout<<"six-point base "<<cix<<" admissible signed extensions "<<admitted-a<<" inequivalent fixed-base sections "<<extensions-e<<" seven-point classes so far "<<classes.size()<<endl;}
 ofstream o(av[2]);int id=0;map<int,int>zeros;for(auto&[k,raw]:classes){auto[ci,z]=k;for(auto[i,j,k]:tri)put(i,j,k,det(T[ci].P[i],T[ci].P[j],T[ci].P[k]));U t=z;for(auto[i,j]:ep){put(i,j,6,int(t%3)-1);t/=3;}int zn=0;vector<int>v;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int k=j+1;k<7;k++){int w=q[i][j][k];zn+=w==0;v.push_back(w);}zeros[zn]++;o<<id++<<" "<<ci<<" "<<z<<" "<<zn<<" "<<raw.size();for(int x:v)o<<" "<<x;o<<"\n";}cout<<"PASS all real seven-projective-direction types covered by superset of "<<classes.size()<<" classes ("<<admitted<<" total signed / "<<extensions<<" fixed-base classes). By collinear triples:";for(auto [k,n]:zeros)cout<<" "<<k<<":"<<n;cout<<". No realizability of every candidate is required."<<endl;}
