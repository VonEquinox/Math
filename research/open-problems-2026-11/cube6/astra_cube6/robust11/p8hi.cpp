// Two arbitrary fixed negative marks (including repetition); remaining singleton errors zero. Native six-Walsh sieve.
#define main orig_upper_main
#ifdef QUARTIC_HIGH
#include "../extra22/quartic22.cpp"
#else
#include "../upper_independent.cpp"
#endif
#undef main
#include <functional>
struct General:Cases{
 long long sols=0,targets=0,spins=0,crude=0,degreeSeq=0,canonical=0,labeled=0;ofstream& records;int B,C,cap, marks[2]{}, cneg[7]{}, shift=0;int Y0[7]{},rowid=0,j32=0,k221=0;W w0{}; static inline int outid=0; long long fullLab=0;int pD[7]{},tD[7]{},eraw[128]{};vector<int>fixP{0},GG;vector<int> lists[2];array<int,128> el;set<string>processed;

 General(int id,int x,int y,int bb,const vector<int>&ps,int den,const Bv &col,ofstream&f,ofstream&o,ofstream&r):Cases(0,{},f,o),records(r),B(bb),rowid(id){
    marks[0]=x;marks[1]=y;j32=(B==6);k221=j32?1:3;assert(B==5||B==6);auto cost=[](int s){return pop(s)==1?10:pop(s)==2?2:1;};
    array<int,128> de{};de[x]--;de[y]--;for(int s:ps){de[s]++;assert(pop(s)==1&&s!=x&&s!=y);}int speccap=0; for(int s:split){
       int sm=0;for(int i=0;i<7;i++)if(s>>i&1)sm+=col[i];if(den&&sm==den)speccap+=cost(s),de[s]--;}
    C=3+cost(x)+cost(y)-10*ps.size()-(den?60-speccap:0)-2*B;assert(C>=0);
    for(int k=0;k<64;k++){int ms=walsh[k];int f=k?-11:693;for(int s:split)f+=de[s]*(pop(s&ms)%2?-1:1);w0[k]=f;}cap=-3*B+C;for(int i=0;i<7;i++)Y0[i]=w0[wid[127^(1<<i)]],cap-=Y0[i];
    Gid={0};for(int g=0;g<5040;g++)if((pm[g][x]==x&&pm[g][y]==y)||(pm[g][x]==y&&pm[g][y]==x)){bool eq=true;for(int i=0;i<7;i++)if(col[permutations7[g][i]]!=col[i])eq=false;for(int s:split)if(de[pm[g][s]]!=de[s])eq=false;if(eq)GG.push_back(g);}assert(!GG.empty());
 }
 bool canon(const R&z,const vector<int>&gs){R im;im.reserve(z.size());for(int g:gs){im.clear();for(int k:z)im.push_back(pm[g][k]);sort(im.begin(),im.end());if(im<z)return false;}return true;}

 void p8hi(int left,vector<int>&cs){if(left){for(int h:sorted32){cs.push_back(h);p8hi(left-1,cs);cs.pop_back();}return;}auto w=fwcols(cs);int mult[7]{},ns=0;for(int i=0;i<7;i++){int h=wid[127^(1<<i)],n=w[h]-wtar[h];if(n<0||n%20)return;mult[i]=n/20;ns+=mult[i];}if(ns!=k221)return;
 auto rec=[&](auto&&fn,int i,int j,int cnt)->void{if(i==7){raw++;auto r=fwcols(cs);int nz=0;for(int a:tr){int q=wid[127^a],x=r[q]-wtar[q];if(x<0||x%24)return;nz+=x/24;}if(nz!=19-j32-k221)return;for(int e:edge)if((r[wid[e]]-wtar[wid[e]])%8)return;auto f=cs;sort(f.begin(),f.end());finalset.insert(f);return;}if(cnt==0){fn(fn,i+1,0,i==6?0:mult[i+1]);return;}for(int k=j;k<15;k++){cs.push_back(c221[i][k]);fn(fn,i,k,cnt-1);cs.pop_back();}};rec(rec,0,0,mult[0]);}
 void exact(int A,int J){crude++;auto &q=lists[0],&r=lists[1];int which=(C<B?0:1);if(!canon(lists[which],fixP))return;
  canonical++;spins++;for(int i=0;i<64;i++){int t=walsh[i];int w=w0[i];for(auto& v:lists)for(int x:v)w+=pop(t&x)%2?-1:1;wtar[i]=w;}
  for(int i=0;i<7;i++){int d=tD[i]-pD[i];assert(wtar[wid[127^(1<<i)]]==Y0[i]+B-C+2*d);}
  preseen.clear();finalset.clear();raw=0;W temp{};vector<int>cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);p8hi(J,cs);targets+=raw;
  if(finalset.size()){int oid=++outid;int ix=0;for(auto&h:finalset){auto a=fwcols(h);flow<<oid<<' '<<ix;for(int t:tr)flow<<' '<<(a[wid[127^t]]-wtar[wid[127^t]])/8;for(int t:edge)flow<<' '<<(a[wid[t]]-wtar[wid[t]])/8;flow<<'\n';colout<<oid<<' '<<ix;for(int j:h)colout<<' '<<j;colout<<'\n';ix++;}records<<oid<<" decorated "<<rowid<<" B "<<B<<" P";for(int k:q)records<<' '<<k;records<<" T";for(int k:r)records<<' '<<k;records<<" H "<<ix<<'\n';sols+=ix;}
 }
 void degrees(int which,int i,int left,int A,int J){if(i==7){if(left)return;degreeSeq++;array<int,7>D;for(int j=0;j<7;j++)D[j]=which?tD[j]:pD[j];R z;
  // graphgen uses a local list for recursion, forward final image explicitly by generating into correct selected list.
  #ifdef COLORED_AUG
  vector<int>sg;array<int,7>col;for(int j=0;j<7;j++)col[j]=(n5[j]*64+tD[j])*64+pD[j];
  for(int g:fixP){array<int,7>cc;for(int j=0;j<7;j++)cc[permutations7[g][j]]=col[j];if(cc<col)return;if(cc==col)sg.push_back(g);}
  long long before=crude;swap(sg,fixP);gen2(which,127,which?C:B,D,z,A,J);fullLab+=(crude-before)*(GG.size()/fixP.size());swap(sg,fixP);
  #else
  gen2(which,127,which?C:B,D,z,A,J);
  #endif
  return;}
  int hi=which?C:B;for(int x=0;x<=min(hi,left);x++){if(which)tD[i]=x;else pD[i]=x;int y=Y0[i]+B-C+2*(tD[i]-pD[i]);if((y+4*A+2*n5[i]+5*J)%10)continue;degrees(which,i+1,left-x,A,J);}
 }
 void gen2(int which,int m,int n,array<int,7>&D,R&selected,int A,int J){int lev=2+which;if(!n){if(accumulate(D.begin(),D.end(),0))return;lists[which]=selected;sort(lists[which].begin(),lists[which].end());exact(A,J);return;}int lab=-1,req=0,u=m;for(int i=0;i<7;i++)if(m>>i&1){if(D[i]>n)return;if(D[i]==0)u^=1<<i;else if(lab<0||D[i]<req)lab=i,req=D[i];}if(lab<0||pop(u)<lev)return;int bit=1<<lab;R op;for(int k:which?tr:edge)if((k&u)==k&&(k&bit)&&k!=marks[0]&&k!=marks[1])op.push_back(k);
  auto f=[&](auto&&self,int ix,int rem)->void{if(!rem){for(int j=0;j<7;j++)if(D[j]>n-req)return;gen2(which,u^bit,n-req,D,selected,A,J);return;}
   for(int j=0;j<7;j++)if(j!=lab&&D[j]>n-req+rem)return;
   for(int z=ix;z<(int)op.size();z++){int k=op[z];bool ok=true;for(int j=0;j<7;j++)if(k>>j&1)if(D[j]==0){ok=false;break;}if(!ok)continue;
    for(int j=0;j<7;j++)if(k>>j&1)D[j]--;selected.push_back(k);self(self,z,rem-1);selected.pop_back();for(int j=0;j<7;j++)if(k>>j&1)D[j]++;}};f(f,0,req);
 }
 void fixed(int w,const R&v){if(!canon(v,GG))return;lists[w]=v;int*dd=w?tD:pD;fill(dd,dd+7,0);for(int k:v)for(int i=0;i<7;i++)if(k>>i&1)dd[i]++;fixP.clear();for(int g:GG){R z;for(int k:v)z.push_back(pm[g][k]);sort(z.begin(),z.end());if(z==v)fixP.push_back(g);}
  const auto start=crude;for(int A=0;30*A<=cap;A++)for(int J=0;35*J+30*A<=cap;J++){if(A||J!=j32||(cap-35*J-30*A)%10)continue;auto f=[&](auto&&self,int i,int n)->void{if(i==7){if(!n)degrees(1-w,0,w?2*B:3*C,A,J);return;}for(int a=0;a<=n;a++)n5[i]=a,self(self,i+1,n-a);};f(f,0,A);}
 #ifndef COLORED_AUG
 fullLab+=(crude-start)*(GG.size()/fixP.size());
 #endif
 labeled++;
  if(labeled%30==0)cerr<<"fixed "<<labeled<<" deg "<<degreeSeq<<" generated "<<crude<<" canonical "<<canonical<<" upper outputs "<<sols<<endl;
 }
 void run(){int w=C<B;auto V=w?tr:edge;sort(V.begin(),V.end());R z;auto f=[&](auto&&self,int j,int n)->void{if(!n){fixed(w,z);return;}for(int k=j;k<(int)V.size();k++){if(V[k]==marks[0]||V[k]==marks[1])continue;z.push_back(V[k]);self(self,k,n-1);z.pop_back();}};f(f,0,w?C:B);cout<<"B "<<B<<" C "<<C<<" smaller-side orbits "<<labeled<<" ordered admissible degrees "<<degreeSeq<<" labelled complement candidates per smaller-side reps "<<crude<<" all-labelled signed upper residues "<<fullLab<<" canonical targets w/A "<<canonical<<" native upper raw "<<targets<<" surviving upper systems "<<sols<<endl;}
};

int main(int ac,char**av){if(ac<3)return 2;targetK=11;init();ifstream in(av[1]);string p=av[2];ofstream f(p+"-lower.in"),o(p+"-upper.in"),r(p+"-targets.in");int id,x,y,B,n,den;long long count=0,out=0;while(in>>id>>x>>y>>B>>n){vector<int>ps(n);for(int&t:ps)in>>t;in>>den;Bv col;for(int&i:col)in>>i;General X(id,x,y,B,ps,den,col,f,o,r);X.run();count++;out+=X.sols;if(count%100==0)cerr<<"completed decorated profiles "<<count<<" high possible "<<out<<endl;}cout<<"COMPLETE decorated queries "<<count<<" valid lower instances "<<out<<endl;}
