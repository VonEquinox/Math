// Whole source bundles are the variables. For each original point, forward propagation keeps a bundle option only when its cost + the conditional per-point minima of every other current domain fits. This is a standard relaxation of the simultaneous integer constraints; enumerate on the smallest actual surviving domain and repropagate. No graph symmetry is applied to the singles. Integrality and Boolean/affine geometry are checked at every surviving leaf.
namespace CSP{
using U64=uint64_t;struct Dom{vector<U64>a;int n;};using Ds=array<Dom,5>;struct Table{int nw=0;vector<U64>q;array<unsigned char,128> maximum{};U64*at(int p,int v){return q.data()+(p*3+v)*nw;}};array<Table,5>T;R initS;long long calls,checks;int tight;
void rec(Ds ds){
 ++calls;R mins[5]{},z;bool any=false;
 for(;;){z=initS;for(int i=0;i<ng;i++){auto &d=ds[i];auto&t=T[i];for(int p=0;p<127;p++){int mx=t.maximum[p],k=0;
   if(d.n==1){int w=0;while(!d.a[w])w++;int j=w*64+__builtin_ctzll(d.a[w]);k=bb[order[i]].b[j].x[p];}
   else for(;k<mx;k++){U64*ptr=t.at(p,k);int j=0;while(j<t.nw&&!(d.a[j]&ptr[j]))j++;if(j<t.nw)break;}mins[i][p]=k;z[p]-=k;if(z[p]<0)return;}}
  any=false;for(int i=0;i<ng;i++){auto&d=ds[i];if(d.n<=1)continue;auto&t=T[i];bool dirty=false;
   for(int p=0;p<127;p++){int k=z[p]+mins[i][p];if(k>=t.maximum[p])continue;U64*q=t.at(p,k);bool live=false;for(int j=0;j<t.nw;j++){U64 zz=d.a[j]&q[j];if(zz!=d.a[j])dirty=true;d.a[j]=zz;live|=zz!=0;}if(!live)return;}
   if(dirty){d.n=0;for(auto a:d.a)d.n+=__builtin_popcountll(a);if(!d.n)return;any=true;}
  }if(!any)break;
 }
 int at=-1;for(int i=0;i<ng;i++)if(ds[i].n>1&&(at<0||ds[i].n<ds[at].n))at=i;
 if(!optimistic(z,at<0?(useAffine?0:(int)sec.size()):12))return;
 if(useAffine&&!Native2::allow(z,at>=0))return;
 if(at<0){hits++;return;}auto orig=ds[at];for(int w=0;w<orig.a.size();w++)for(U64 b=orig.a[w];b;b&=b-1){Ds kids=ds;auto&d=kids[at];fill(d.a.begin(),d.a.end(),0);d.a[w]=b&-b;d.n=1;rec(std::move(kids));}
}
void start(R s){
 Ds d;initS=s;for(int i=0;i<ng;i++){int e=order[i],n=bb[e].b.size(),words=(n+63)/64;auto&t=T[i];t.nw=words;t.q.assign(127*3*words,0);d[i].a.assign(words,~U64(0));d[i].n=n;if(n&63)d[i].a.back()=(U64(1)<<(n&63))-1;t.maximum.fill(0);
  for(int j=0;j<n;j++)for(int p=0;p<127;p++){int k=bb[e].b[j].x[p];t.maximum[p]=max<int>(k,t.maximum[p]);for(int v=k;v<3;v++)t.at(p,v)[j>>6]|=U64(1)<<(j&63);}
 }rec(std::move(d));
}
}
