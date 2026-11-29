// Two arbitrary fixed negative marks (including repetition); remaining singleton errors zero. Native six-Walsh sieve.
#define main orig_upper_main
#ifdef QUARTIC_HIGH
#include "../../extra22/quartic22.cpp"
#else
#include "../../upper_independent.cpp"
#endif
#undef main
#include <functional>
int SP=0,FD=0,LF=0;Bv FA{};W AF{};bool preserve(int g){if(SP&&pm[g][SP]!=SP)return false;if(!FD)return true;for(int i=0;i<7;i++)if(FA[i]!=FA[permutations7[g][i]])return false;return true;}
struct General:Cases{
 long long sols=0,targets=0,spins=0,crude=0,degreeSeq=0,canonical=0,labeled=0;ofstream& records;int B,C,cap, mark{},plus{},dd{}, cneg[7]{}, shift=0;long long fullLab=0;int pD[7]{},tD[7]{},eraw[128]{};vector<int>fixP{0},GG;vector<int> lists[2];array<int,128> el;set<string>processed;
 General(int x,int positivesingle,int def,int bb,ofstream&f,ofstream&o,ofstream&r):Cases(0,{},f,o),records(r),B(bb){
    mark=x;plus=positivesingle;dd=def;auto cost=[](int s){return pop(s)==1?10:pop(s)==2?2:1;};
    C=3+def*cost(x)-10*!!plus-LF-2*B;assert(C>=0);int raw=0;for(auto [v,m]:vector<pair<int,int>>{{x,def},{plus,-1}})if(v){int sg=pop(v)%2?-1:1;shift-=m*sg;raw+=m*sg*(7-2*pop(v));for(int i=0;i<7;i++)if(v>>i&1)cneg[i]+=m*sg;}
    cap=77-3*B+C+raw;for(int i=0;i<7;i++)cap+=AF[wid[127^(1<<i)]];Gid={0};for(int g=0;g<5040;g++)if(pm[g][x]==x&&pm[g][plus]==plus && preserve(g))GG.push_back(g);assert(!GG.empty());
 }
 bool canon(const R&z,const vector<int>&gs){R im;im.reserve(z.size());for(int g:gs){im.clear();for(int k:z)im.push_back(pm[g][k]);sort(im.begin(),im.end());if(im<z)return false;}return true;}
 void exact(int A,int J){crude++;auto &q=lists[0],&r=lists[1];int which=(C<B?0:1);if(!canon(lists[which],fixP))return;
  canonical++;spins++;for(int i=0;i<64;i++){int t=walsh[i];int w=(i?-11:693);w-=dd*(pop(t&mark)%2?-1:1);if(plus)w+=pop(t&plus)%2?-1:1;for(auto& v:lists)for(int x:v)w+=pop(t&x)%2?-1:1;wtar[i]=w-AF[i];}
  for(int i=0;i<7;i++){int d=cneg[i]+tD[i]-pD[i];assert(wtar[wid[127^(1<<i)]]==-11+B+shift-C+2*d-AF[wid[127^(1<<i)]]);}
  preseen.clear();finalset.clear();raw=0;W temp{};vector<int>cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);try32(J,0,cs);targets+=raw;
  if(finalset.size()){int ix=0;for(auto&h:finalset){auto a=fwcols(h);flow<<spins<<' '<<ix;for(int t:tr)flow<<' '<<(a[wid[127^t]]-wtar[wid[127^t]])/8;for(int t:edge)flow<<' '<<(a[wid[t]]-wtar[wid[t]])/8;flow<<'\n';colout<<spins<<' '<<ix;for(int j:h)colout<<' '<<j;colout<<'\n';ix++;}records<<spins<<" B "<<B<<" P";for(int k:q)records<<' '<<k;records<<" T";for(int k:r)records<<' '<<k;records<<" H "<<ix<<'\n';sols+=ix;}
 }
 void degrees(int which,int i,int left,int A,int J){if(i==7){if(left)return;degreeSeq++;array<int,7>D;for(int j=0;j<7;j++)D[j]=which?tD[j]:pD[j];R z;
  // graphgen uses a local list for recursion, forward final image explicitly by generating into correct selected list.
  #ifdef COLORED_AUG
  vector<int>sg;array<int,7>col;for(int j=0;j<7;j++)col[j]=(n5[j]*20+tD[j])*20+pD[j];
  for(int g:fixP){array<int,7>cc;for(int j=0;j<7;j++)cc[permutations7[g][j]]=col[j];if(cc<col)return;if(cc==col)sg.push_back(g);}
  long long before=crude;swap(sg,fixP);gen2(which,127,which?C:B,D,z,A,J);fullLab+=(crude-before)*(GG.size()/fixP.size());swap(sg,fixP);
  #else
  gen2(which,127,which?C:B,D,z,A,J);
  #endif
  return;}
  int hi=which?C:B;for(int x=0;x<=min(hi,left);x++){if(which)tD[i]=x;else pD[i]=x;int y=-11+B+shift-C+2*(cneg[i]+tD[i]-pD[i])-AF[wid[127^(1<<i)]];if((y+4*A+2*n5[i]+5*J)%10)continue;degrees(which,i+1,left-x,A,J);}
 }
 void gen2(int which,int m,int n,array<int,7>&D,R&selected,int A,int J){int lev=2+which;if(!n){if(accumulate(D.begin(),D.end(),0))return;lists[which]=selected;sort(lists[which].begin(),lists[which].end());exact(A,J);return;}int lab=-1,req=0,u=m;for(int i=0;i<7;i++)if(m>>i&1){if(D[i]>n)return;if(D[i]==0)u^=1<<i;else if(lab<0||D[i]<req)lab=i,req=D[i];}if(lab<0||pop(u)<lev)return;int bit=1<<lab;R op;for(int k:which?tr:edge)if((k&u)==k&&(k&bit)&&k!=mark)op.push_back(k);
  auto f=[&](auto&&self,int ix,int rem)->void{if(!rem){for(int j=0;j<7;j++)if(D[j]>n-req)return;gen2(which,u^bit,n-req,D,selected,A,J);return;}
   for(int j=0;j<7;j++)if(j!=lab&&D[j]>n-req+rem)return;
   for(int z=ix;z<(int)op.size();z++){int k=op[z];bool ok=true;for(int j=0;j<7;j++)if(k>>j&1)if(D[j]==0){ok=false;break;}if(!ok)continue;
    for(int j=0;j<7;j++)if(k>>j&1)D[j]--;selected.push_back(k);self(self,z,rem-1);selected.pop_back();for(int j=0;j<7;j++)if(k>>j&1)D[j]++;}};f(f,0,req);
 }
 void fixed(int w,const R&v){if(!canon(v,GG))return;lists[w]=v;int*dd=w?tD:pD;fill(dd,dd+7,0);for(int k:v)for(int i=0;i<7;i++)if(k>>i&1)dd[i]++;fixP.clear();for(int g:GG){R z;for(int k:v)z.push_back(pm[g][k]);sort(z.begin(),z.end());if(z==v)fixP.push_back(g);}
  const auto start=crude;for(int A=0;30*A<=cap;A++)for(int J=0;35*J+30*A<=cap;J++){if((cap-35*J-30*A)%10)continue;auto f=[&](auto&&self,int i,int n)->void{if(i==7){if(!n)degrees(1-w,0,w?2*B:3*C,A,J);return;}for(int a=0;a<=n;a++)n5[i]=a,self(self,i+1,n-a);};f(f,0,A);}
 #ifndef COLORED_AUG
 fullLab+=(crude-start)*(GG.size()/fixP.size());
 #endif
 labeled++;
  if(labeled%30==0)cerr<<"fixed "<<labeled<<" deg "<<degreeSeq<<" generated "<<crude<<" canonical "<<canonical<<" upper outputs "<<sols<<endl;
 }
 void run(){int w=C<B;auto V=w?tr:edge;sort(V.begin(),V.end());R z;auto f=[&](auto&&self,int j,int n)->void{if(!n){fixed(w,z);return;}for(int k=j;k<(int)V.size();k++){if(V[k]==mark)continue;z.push_back(V[k]);self(self,k,n-1);z.pop_back();}};f(f,0,w?C:B);cout<<"B "<<B<<" C "<<C<<" smaller-side orbits "<<labeled<<" ordered admissible degrees "<<degreeSeq<<" labelled complement candidates per smaller-side reps "<<crude<<" all-labelled signed upper residues "<<fullLab<<" canonical targets w/A "<<canonical<<" native upper raw "<<targets<<" surviving upper systems "<<sols<<endl;}
};
int main(int ac,char**av){if(ac<6)return 2;int a=atoi(av[1]),b=atoi(av[2]),d=atoi(av[3]),B=atoi(av[4]);assert(pop(a)>=2&&pop(a)<=3&&pop(b)<=1&&d>=3&&B>=0);targetK=11;init();if(ac==7){SP=atoi(av[6]);assert(pop(SP)==1);LF=10;for(int i=0;i<64;i++)AF[i]=pop(SP&walsh[i])%2?1:-1;}else if(ac>6){assert(ac==14);FD=atoi(av[6]);for(int j=0;j<7;j++)FA[j]=atoi(av[7+j]);assert(FD>0&&accumulate(FA.begin(),FA.end(),0)==2*FD);int w=0;for(int s:split){int n=0;for(int i=0;i<7;i++)if(s>>i&1)n+=FA[i];if(n!=FD)continue;w+=pop(s)==1?10:pop(s)==2?2:1;for(int i=0;i<64;i++)AF[i]+=pop(s&walsh[i])%2?-1:1;}LF=60-w;assert(LF>=12);}string p=av[5];ofstream f(p+"-lower.in"),o(p+"-upper.in"),r(p+"-targets.in");General X(a,b,d,B,f,o,r);X.run();return 0;}
