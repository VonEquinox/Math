struct Mat{array<array<uint8_t,10>,10>b{};int rank=0;};int PR,invP[64];vector<vector<array<uint8_t,10>>> constrain;long long cutP=0;
bool addOne(Mat&m,array<uint8_t,10>x){for(int j=0;j<10;j++)if(x[j]){if(!m.b[j][j]){int s=invP[x[j]];for(int k=j;k<10;k++)x[k]=x[k]*s%PR;m.b[j]=x;return ++m.rank<10;}int s=PR-x[j];for(int k=j;k<10;k++)x[k]=(x[k]+s*m.b[j][k])%PR;}return true;}
#include "polar_grassmann_ideal.hpp"
bool tryFace(Mat&m,int r){for(auto&v:constrain[r])if(!addOne(m,v)){cutP++;return false;}return polarGrass(m);}
void pRead(const char*path,int nr){ifstream f(path);int n;f>>PR>>n;assert(n==nr&&PR<64);for(int q=1;q<PR;q++)for(int t=1;t<PR;t++)if(q*t%PR==1)invP[q]=t;constrain.resize(n);for(auto&w:constrain){int h;f>>h;Mat m;for(int i=0;i<h;i++){array<uint8_t,10>x;for(auto&v:x){int t;f>>t;v=t;}addOne(m,x);}for(auto&v:m.b)if(any_of(v.begin(),v.end(),[](int c){return c!=0;}))w.push_back(v);}assert(f);}
