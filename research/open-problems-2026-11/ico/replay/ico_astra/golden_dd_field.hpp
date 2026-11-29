// Exact double description over Q(phi), for the Z=P° deformation cone. Four-coefficient equations consist of +/-1,+/-phi.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;using U=uint32_t;using B=uint64_t;struct K{mpq_class a,b;K(long x=0):a(x),b(0){}K(mpq_class x,mpq_class y):a(move(x)),b(move(y)){}bool zero()const{return a==0&&b==0;}};
K qadd(const K&v,const K&w){return K(v.a+w.a,v.b+w.b);}K minus0(const K&v){return K(-v.a,-v.b);}K times(const K&v,const K&w){return K(v.a*w.a+v.b*w.b,v.a*w.b+v.b*w.a+v.b*w.b);}K inv(const K&v){mpq_class t=v.a*v.a+v.a*v.b-v.b*v.b;assert(t!=0);return K((v.a+v.b)/t,-v.b/t);}
int signum(const K&v){int a=sgn(v.a),b=sgn(v.b);if(!b)return a;if(!a||a==b)return b;mpq_class u=2*v.a+v.b;int c=sgn(u);if(!c||b==c)return b;mpq_class f=u*u-5*v.b*v.b;int h=sgn(f);assert(h);return h>0?c:b;}
