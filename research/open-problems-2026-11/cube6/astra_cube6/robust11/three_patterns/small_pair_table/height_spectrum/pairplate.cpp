/* Exact two-displacement neighbors of actual systems with one incidence short, across an arbitrary integer target at the exceptional vertex. Capping/ordering the queue is a heuristic; only a genuine output is claimed. */
#define main raw_main
#include "../repair_true13.cpp"
#undef main
struct Hash{size_t operator()(const D&a)const{size_t h=3221;for(int i:a)h=(h^i)*11995408973635179863ull;return h;}};mt19937 rgen(133126);set<int>nheight;unordered_set<D,Hash>state;vector<D>Q;int cap,limit,H;int seennew=0;long long calls=0,blocks=0;
bool pass(D&d,int i,int j,int b,W more,W must){calls++;int k[64],nk=0;for(W u=must;u;u&=u-1)k[nk++]=ct(u);
 int sb=limit==462?b/64:0,nb=(limit+63)/64;for(int l=sb;l<nb;l++){blocks++;W full=~W(0);if(l==nb-1&&limit%64)full=bit(limit%64)-1;
 if(l<8 && limit==462 && l==sb)full&=-(bit(b%64));W part=0;
 if(more)for(int z=0;z<nk&&full;z++)full&=bits[k[z]][l];else for(int z=0;z<nk&&(full|part);z++){W w=bits[k[z]][l];part=(part&w)|(full&~w);full&=w;}
 if(!more && full){int c=64*l+ct(full);return out(d,{i,j},{b,c});}
 W pool=more?full:part;if(Q.size()>=cap)continue;for(;pool;pool&=pool-1){int c=64*l+ct(pool);if(c==d[i]||c==d[j]||b==d[i]||b==d[j])continue;D a=d;a[i]=b;a[j]=c;sort(a.begin(),a.end());if(state.insert(a).second){Q.push_back(a);seennew++;}}}
 return false;}
int main(int ac,char**av){init(av[1]);H=atoi(av[2]);cap=atoi(av[4]);int qlim=atoi(av[5]);limit=qlim==1?462:qlim>1?(upper_bound(A.begin()+462,A.end(),qlim,[](int a,const R&r){return a<r.price;})-A.begin()):A.size();ifstream f(av[3]);D x;while(f>>x[0]){for(int i=1;i<32;i++)f>>x[i];sort(x.begin(),x.end());if(state.insert(x).second)Q.push_back(x);}
 int initial=Q.size();cerr<<"seeds "<<initial<<" target "<<H<<endl;int pos=0;for(;pos<Q.size();pos++){int idx=pos+rgen()%(Q.size()-pos);swap(Q[pos],Q[idx]);auto d=Q[pos];int q[64]{};for(int t:d)for(W w=A[t].w;w;w&=w-1)q[ct(w)]++;
 W weak=0,tight=0,s1=0;for(int i=1;i<64;i++){int k=i==3?H:13;assert(q[i]>=k-1);if(q[i]==k-1)weak|=bit(i);if(q[i]==k)tight|=bit(i);if(q[i]==k+1)s1|=bit(i);}assert(pc(weak)==1);seennew=0;
 vector<pair<int,int>>pairs;for(int i=0;i<32;i++){if(i&&d[i]==d[i-1])continue;for(int j=0;j<i;j++){if(j&&d[j]==d[j-1])continue;pairs.emplace_back(i,j);}}shuffle(pairs.begin(),pairs.end(),rgen);
 for(auto[i,j]:pairs){W u=A[d[i]].w,v=A[d[j]].w,xy=u&v,un=u|v,g3=weak&xy,g2=(weak&un)|(tight&xy),g1=weak|(tight&un)|(s1&xy);
 for(int b=0;b<462;b++){W w=A[b].w;if(g3&~w)continue;W more=g3|(g2&~w);if(more&(more-1))continue;W need=g2|(g1&~w);if(pass(d,i,j,b,more,need))return 0;}}
 if(!(pos%25))cerr<<"processed "<<pos<<" queue "<<Q.size()<<" new "<<seennew<<" bit queries "<<calls<<" blocks "<<blocks<<endl;}
 cerr<<"no positive on this local 2-exchange plateau exploration; visited "<<pos<<endl;}
