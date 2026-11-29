// Exact field invariant: the six positive entries after division by four are 1,phi,phi^2,phi^3,sqrt(5)*phi,2*phi^2. Norms separate powers of 2 and sqrt(5); then phi>1 separates its exponent. Triple equality is exact.
#include <gmpxx.h>
using BI=mpz_class;
struct Exp3{int x=0,y=0,z=0;bool operator==(const Exp3&o)const{return x==o.x&&y==o.y&&z==o.z;}};
Exp3 operator+(Exp3 a,Exp3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}Exp3 operator-(Exp3 a,Exp3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
struct GoldenInt{BI a,b;};
GoldenInt mulGI(const GoldenInt&u,const GoldenInt&v){return {u.a*v.a+u.b*v.b,u.a*v.b+u.b*v.a+u.b*v.b};}
GoldenInt powGI(GoldenInt x,int n){GoldenInt r{1,0};for(;n;n>>=1,x=mulGI(x,x))if(n&1)r=mulGI(r,x);return r;}
int sigBI(const BI&v){return v>0?1:v<0?-1:0;}
int sigGI(const BI&a,const BI&b){BI c=2*a+b;int x=sigBI(c),y=sigBI(b);if(!x||x==y||!y)return x?x:y;BI t=c*c-5*b*b;int z=sigBI(t);return x*z;}
int monoExact(Exp3 e){static std::map<std::tuple<int,int,int>,int>mem;auto key=std::make_tuple(e.x,e.y,e.z);auto it=mem.find(key);if(it!=mem.end())return it->second;
 GoldenInt u=powGI(e.y<0?GoldenInt{-1,1}:GoldenInt{0,1},std::abs(e.y));u=mulGI(u,powGI({-1,2},std::abs(e.z)));BI den=1;if(e.x<0)den<<=(-e.x);else {u.a<<=e.x;u.b<<=e.x;}if(e.z<0){for(int i=0;i<-e.z;i++)den*=5;}int above=sigGI(u.a-den,u.b);if(above>=0)return mem[key]=8192+(above>0);int l=0,r=8192;while(l+1<r){int m=(l+r)/2;if(sigGI(u.a*8192-den*m,u.b*8192)>=0)l=m;else r=m;}return mem[key]=l;}
struct PriDS{int p[62];Exp3 off[62];PriDS(){std::iota(p,p+62,0);std::fill(off,off+62,Exp3{});}int root(int a){if(a==p[a])return a;int y=p[a],r=root(y);off[a]=off[a]+off[y];return p[a]=r;}
 bool force(int a,int b,Exp3 e){int ra=root(a),rb=root(b);if(ra==rb)return (off[a]-off[b])==e;p[ra]=rb;off[ra]=e+off[b]-off[a];return true;}};
