#define main older_two_d_wall_scan
#include "polar_fourlevel_real.cpp"
#undef main
using U4=array<Q,4>;
Q dot4(U4 a,U4 b){Q s;for(int i=0;i<4;i++)s=s+a[i]*b[i];return s;}
Q det(Q a,Q b,Q c,Q d,Q e,Q f,Q g,Q h,Q i){return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);}
U4 ray(U4 a,U4 b,U4 c){U4 v;for(int i=0;i<4;i++){int j=(i+1)%4,k=(i+2)%4,l=(i+3)%4;v[i]=det(a[j],a[k],a[l],b[j],b[k],b[l],c[j],c[k],c[l]);if(i%2)v[i]=Q{}-v[i];}if(v[3]==Q{})return{};Q z{narrow((L)v[3].a+v[3].b),-v[3].b};ll g=0;for(Q&x:v)x=x*z,g=gcd(g,abs(x.a)),g=gcd(g,abs(x.b));if(v[3].a<0)g=-g;for(Q&x:v)x.a/=g,x.b/=g;assert(v[3].a>0&&v[3].b==0&&dot4(a,v)==Q{}&&dot4(b,v)==Q{}&&dot4(c,v)==Q{});return v;}
struct Raw4{unsigned m;U4 v;};
