// At most three true cut edges: all 32-point cuts and 24-point mirrors have
// zero degree-6 Walsh coefficients. Every 24-point mirror has EXACTLY ONE
// degree-4 coefficient, either +24 (35 half quartets) or -24 (140 tripods).
// All low-column multisets with total cardinal deficit <=8e-9 are enumerated.
// Allows arbitrary actual graph; exceptional caps may optionally be disabled.
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;int pc(U v){return __builtin_popcountll(v);}struct C{int id,c,w;array<int,42>f;};vector<C>L;vector<int>V,F;int E=3,D0=15,slots=15;array<int,42>s{};vector<int>sel;long long vis=0,good=0;map<pair<int,int>,int>counts;ofstream out;
void examine(int loss,int bad,int bw){vis++;int e=D0-loss,q=sel.size(),h=slots-q;if(q==0){assert(E==3);return;}array<int,35>dv;array<int,42>ex;int sm=0,pm=0;for(int i=35;i<42;i++){ex[i]=7+s[i];if(abs(ex[i])>e)return;}
 for(int i=0;i<35;i++){int a=7+s[i],op=0,at=0;for(int j=-(h);j<=1;j++)if(abs(a+24*j)<=e){op++;at=j;}if(!op)return;assert(op==1);dv[i]=at;sm+=at;pm+=max(0,at);ex[i]=a+24*at;}if((h+sm)%2)return;int z=(h+sm)/2;if(z<pm||z<0||z>1||z&&bad)return;
 // Sum Walsh4 <=3 each real, nonzero vertex; sum6 <=3, and exact joint
 // scalar sign support for any two rows as further necessary diagnostics.
 int a=accumulate(ex.begin(),ex.begin()+35,0),b=accumulate(ex.begin()+35,ex.end(),0);if(a>3*e||a< -5*e ||b>3*e||b< -5*e)return;
 // Solve all three global excess layer populations (each integer).
 bool valid=false;for(int t1=0;t1<=e;t1++)for(int t2=0;t1+t2<=e;t2++){int t3=e-t1-t2;if(-5*t1-5*t2+3*t3==a&&-5*t1+3*t2-t3==b)valid=true;}if(!valid)return;
 out<<q<<' '<<e<<' '<<z;for(int j:sel)out<<' '<<L[j].id;for(auto j:dv)out<<' '<<j;for(auto v:ex)out<<' '<<v;out<<'\n';good++;counts[{q,e}]++;}
void dfs(int start,int loss,int bad,int bw){examine(loss,bad,bw);for(int j=start;j<L.size();j++){auto &c=L[j];if(loss+c.c>D0)break;int nb=bad+(c.w<60),w=bw+(c.w<60?c.w:0);if(c.w<17||nb>2||nb==2&&w<80)continue;sel.push_back(j);for(int i=0;i<42;i++)s[i]+=c.f[i];dfs(j,loss+c.c,nb,w);for(int i=0;i<42;i++)s[i]-=c.f[i];sel.pop_back();}}
int main(int ac,char**av){if(ac>1)E=atoi(av[1]);assert(E==3);D0=8*E-9;slots=18-E;out.open(av[2]);for(int i=1;i<128;i++){if(pc(i)<=3)V.push_back(i);if(pc(i)==4)F.push_back(i);}for(int i=1;i<128;i++)if(pc(i)==6)F.push_back(i);vector<U>signs;for(int t:F){U x=0;for(int v=0;v<63;v++)if(pc(t&V[v])%2)x|=1ULL<<v;signs.push_back(x);}
 ifstream f("nonedge.bin",ios::binary);U m;int j=0,zero=0,plus=0,minus=0;while(f.read((char*)&m,8)){int n=pc(m),w=0;for(U v=m;v;v&=v-1){int b=pc(V[__builtin_ctzll(v)]);w+=b==1?10:b==2?2:1;}if(24-n<=D0){C a{j,24-n,w};for(int i=0;i<42;i++)a.f[i]=n-2*pc(m&signs[i]);if(n<24)L.push_back(a);else{int non=0;for(int k=0;k<42;k++)if(a.f[k]){assert(k<35&&abs(a.f[k])==24);non++;plus+=a.f[k]==24;minus+=a.f[k]==-24;assert(a.f[k]==24?w==30:w==60);}assert(non==1);}}j++;}assert(plus==35&&minus==140);sort(L.begin(),L.end(),[](auto&a,auto&b){return a.c!=b.c?a.c<b.c:a.id<b.id;});dfs(0,0,0,0);cout<<"all three-edge graphs; examined "<<vis<<" cardinality-admissible non24 multisets; degree4,degree6 and exact total/layer spectral survivors "<<good<<endl;for(auto[k,n]:counts)cout<<"low rows "<<k.first<<" excess "<<k.second<<" : "<<n<<endl;}
