/* A genuine constructor only: exhaustive radius-three from specified D=1 systems, if no arbitrary cap and permitted columns all units (or mixed with prescribed limits). */
#define main previous_main
#include "../repair_true13.cpp"
#undef main
bool hunt(D x,int cap,int H,int mx){int h[64]{};for(auto i:x)for(W z=A[i].w;z;z&=z-1)h[ct(z)]++;W levels[18]{};for(int v=1;v<64;v++)levels[max(0,min(17, h[v]+(v==3?13-H:0)))]|=bit(v);assert(pc(levels[12])==1&&!(levels[11]));W n=levels[12],t=levels[13],u=levels[14],v=levels[15];int rcnt=mode==2?2:3;vector<int>ix={0};long long starts=tests;for(int i=0;i<32;i++)for(int j=0;j<i;j++)for(int w=0;w<(rcnt==2?1:j);w++){
 vector<int>olds{i,j};W a=A[x[i]].w,b=A[x[j]].w,c=rcnt==2?0:A[x[w]].w;if(rcnt==3)olds.push_back(w); if(i+1<32&&x[i]==x[i+1]||j+1<i&&x[j]==x[j+1]||w+1<j&&x[w]==x[w+1])continue;
 W both=a&b,tr=both&c,doub=both|(a&c)|(b&c),uni=a|b|c;if(tr&n)continue;
 W m3=(doub&n)|(tr&t),m2=(uni&n)|(doub&t)|(tr&u),m1=n|(uni&t)|(doub&u)|(tr&v);
 int fee=35-2*(h[3]-int(a>>3&1)-int(b>>3&1)-int(c>>3&1));int limit=upper_bound(A.begin()+462,A.end(),fee,[](int price,const R&r){return price<r.price;})-A.begin();limit=min(limit,mx);int opts=0;if(rcnt==2){if(m3)continue;int l,r0;l=pairfind(m2,m1,-1,r0,limit,fee,false);if(l>=0)return out(x,olds,{l,r0});continue;}
 W F[8];for(int l=0;l<8;l++)F[l]=(l==7?bit(14)-1:~W(0));for(W s=m3;s;s&=s-1)for(int l=0;l<8;l++)F[l]&=ub[ct(s)][l];int low=pc(m1);for(int l=0;l<8;l++)for(W z=F[l];z;z&=z-1){int e=64*l+ct(z);W fw=A[e].w;W q2=m3|(m2&~fw),q1=m2|(m1&~fw);if(mx==462 && pc(m1&fw)*3<low)continue;int b;int a=pairfind(q2,q1,e,b,limit,fee,false);if(a>=0)return out(x,olds,{e,a,b});if(cap&&tests-starts>=cap)return false;}
 }return false;}
int main(int ac,char **av){init(av[1]);ok.resize(N);mode=3;int H=atoi(av[3]),cap=atoi(av[4]),mx=atoi(av[5]);if(!mx)mx=A.size();ifstream f(av[2]);D x;int ns=0;while(f>>x[0]){for(int i=1;i<32;i++)f>>x[i];sort(x.begin(),x.end());cerr<<"seed "<<ns++<<" at "<<tests<<endl;if(hunt(x,cap,H,mx))return 0;}cerr<<"local search exhausted selected neighborhoods only"<<endl;return 0;}
