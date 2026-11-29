#define main original_upper_main
#include "../upper_independent.cpp"
#undef main
struct Near:Cases{
 Near(int id,const array<int,128>&e,ofstream&f,ofstream&o):Cases(id,R{},f,o){Gid.clear();for(int z=0;z<5040;z++){bool ok=true;for(int v:split)if(e[v]!=e[pm[z][v]])ok=false;if(ok)Gid.push_back(z);}for(int j=0;j<64;j++){int t=walsh[j];wtar[j]=j?-11:11*63;for(int k:split)wtar[j]+=e[k]*(pop(k&t)%2?-1:1);}}
 void go(){int cap=0;for(int i=0;i<7;i++)cap-=wtar[wid[127^(1<<i)]];for(int A=0;30*A<=cap;A++){auto rec=[&](auto&&self,int i,int rem)->void{if(i<7){for(int k=0;k<=rem;k++){n5[i]=k;self(self,i+1,rem-k);}return;}if(rem)return;vector<int>cs;for(int i=0;i<7;i++)cs.insert(cs.end(),n5[i],c5[i]);for(int n=0;35*n+30*A<=cap;n++){if((cap-35*n-30*A)%10)continue;bool ok=true;for(int i=0;i<7;i++)if((wtar[wid[127^(1<<i)]]+4*A+2*n5[i]+5*n)%10)ok=false;if(ok)try32(n,0,cs);}};rec(rec,0,A);}int ix=0;for(auto&cs:finalset){auto a=fwcols(cs);flow<<id<<' '<<ix;for(int h:tr)flow<<' '<<(a[wid[h^127]]-wtar[wid[h^127]])/8;for(int h:edge)flow<<' '<<(a[wid[h]]-wtar[wid[h]])/8;flow<<'\n';colout<<id<<' '<<ix;for(int j:cs)colout<<' '<<j;colout<<'\n';ix++;}cout<<"target "<<id<<" stabilizer "<<Gid.size()<<" processed high raw "<<raw<<" geometrically possible "<<ix<<endl;}
};
int main(int ac,char**av){targetK=11;init();ofstream f(string(av[1])+"-lower.in"),o(string(av[1])+"-upper.in");array<int,128>a{},b{};a[7]=-1;a[24]=a[96]=1;b[3]=-1;for(int i=2;i<7;i++)b[3|(1<<i)]=1;Near X(0,a,f,o);X.go();Near Y(1,b,f,o);Y.go();return 0;}
