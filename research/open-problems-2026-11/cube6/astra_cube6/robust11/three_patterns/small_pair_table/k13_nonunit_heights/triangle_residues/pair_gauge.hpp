namespace PGauge{
using PJoint::C3; std::vector<C3> gauge;long long total=0,accept=0;
void prep(){auto go=[&](auto&&self,int i,C3 val)->void{if(i==7){gauge.push_back(val);return;}for(int s=0;s<3;s++)self(self,i+1,PJoint::plus(val,PJoint::starm[i][s]));};go(go,0,{});assert(gauge.size()==2187);}
int best(int n1,int n2,int c){int r=c,a=std::min(r,n2);r-=a;int b=std::min(r/2,n1);r-=2*b;return n1+2*n2+c-3*(a+b+r/3);}
int minimal(C3 v,int c){int q=10000;for(auto g:gauge){auto u=PJoint::plus(v,g);q=std::min(q,best(__builtin_popcount(u.x),__builtin_popcount(u.y),c));}return q;}
bool possible(C3 v,int countP,int countN){for(auto g:gauge){auto u=PJoint::plus(v,g);int r=best(__builtin_popcount(u.x),__builtin_popcount(u.y),countN);if(r<=countP&&(countP-r)%3==0)return true;}return false;}
}
