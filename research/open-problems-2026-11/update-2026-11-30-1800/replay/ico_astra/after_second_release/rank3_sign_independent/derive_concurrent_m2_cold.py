"""Independent bounded graph enumeration, exact coflow arithmetic and matching."""
from pathlib import Path
p=Path(__file__).resolve().parent
f=(p/'concurrent_m2_transverse_physical.cpp').read_text()
f=f.replace('int need(B f,int b,int s){','int need_tree(B f,int b,int s){')
i=f.index('void append_subsets(',f.index('int need_tree('))
f=f[:i]+r'''unordered_map<W0,int> deletion_cache;
int need_direct(B f,int b,int s){
  B A=0,U=0;
  for(B x=f;x;x&=x-1){B m=G[fst(x)];U|=m;if(pc(m)==2)A|=x&-x;}
  if(pc(U&~(1u<<b))<=s)return 0;
  if(pc(U&~(1u<<b))-s>d)return d+1;
  int best=d+1;
  for(B z=A;z;z=(z-1)&A){
    int k=pc(z);if(k>=best)continue;
    B p=0;for(B x=f^z;x;x&=x-1)p|=G[fst(x)];
    if(pc(p&~(1u<<b))+k<=s)best=k;
  }
  return best;
}
int need(B f,int b,int s){
  W0 k=W0(f)|(W0(b)<<30)|(W0(s)<<35);
  auto it=deletion_cache.find(k);
  if(it!=deletion_cache.end())return it->second;
  int alt=need_direct(f,b,s);
  if(alt!=need_tree(f,b,s)){
    cerr<<"tree and exact delete disagree "<<f<<" "<<b<<" "<<s<<" "<<alt<<" "<<need_tree(f,b,s)<<"\n";
    abort();
  }
  if(deletion_cache.size()>300000)deletion_cache.clear();
  deletion_cache.emplace(k,alt);
  return alt;
}
'''+f[i:]
f=f.replace('using namespace std;using B=uint32_t;','using namespace std;using B=uint32_t;using W0=uint64_t;')
a=f.index('bool augment(');b=f.index('vector<vector<int>> parts[16]',a)
f=f[:a]+r'''bool match(const vector<B>&M){
 if(M.size()>unsigned(N))return false;
 int r[N],q[M.size()];fill(r,r+N,-1);
 for(unsigned z=0;z<M.size();z++){
  int pa[N],lead[M.size()];
  fill(pa,pa+N,-1);fill(lead,lead+M.size(),-2);
  lead[z]=-1;q[0]=z;int top=0,end=1,fre=-1;
  while(top<end&&fre<0){
   int i=q[top++];
   for(B x=M[i];x;x&=x-1){
    int j=fst(x);if(pa[j]!=-1)continue;
    pa[j]=i;
    if(r[j]<0){fre=j;break;}
    if(lead[r[j]]!=-2)continue;
    lead[r[j]]=j;q[end++]=r[j];
   }
  }
  if(fre<0)return false;
  for(int j=fre;j!=-1;){
   int i=pa[j];assert(i>=0);r[j]=i;j=lead[i];
  }
 }
 return true;
}
'''+f[b:]
a=f.index('struct MaskBasis{');b=f.index('Prof profile(',a)
f=f[:a]+r'''constexpr int prime=1009;int Invp[prime];
struct MaskBasis{
 array<array<int,6>,6> b{};
 bool take(B p,bool add){
  array<int,6> y;
  for(int i=0;i<6;i++)y[i]=(p>>i)&1;
  for(int i=0;i<6;i++){
   if(!y[i])continue;
   if(!b[i][i]){
    if(add){int f=Invp[y[i]];for(int k=i;k<6;k++)b[i][k]=y[k]*f%prime;}
    return false;
   }
   int a=y[i];for(int j=i;j<6;j++)y[j]=(y[j]-a*b[i][j]%prime+prime)%prime;
  }
  return true;
 }
 void push(B p){take(p,true);}
 bool has(B p){return take(p,false);}
};
'''+f[b:]
f=f.replace('oldb=-1;cacheopt.clear();keyb=-1;', 'deletion_cache.clear();oldb=-1;cacheopt.clear();keyb=-1;')
f=f.replace('int main(){','int main(){ Invp[1]=1;for(int a=2;a<prime;a++)Invp[a]=prime-(prime/a)*Invp[prime%a]%prime;')
(p/'concurrent_m2_transverse_cold.cpp').write_text(f)
py=(p/'concurrent_m2_transverse_physical.py').read_text().replace('concurrent_m2_transverse_physical','concurrent_m2_transverse_cold')
(p/'concurrent_m2_transverse_cold.py').write_text(py)
