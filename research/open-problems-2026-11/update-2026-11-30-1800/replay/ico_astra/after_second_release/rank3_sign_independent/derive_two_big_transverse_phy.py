from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'nontransverse_one_big_physical.cpp').read_text()
s=s.replace('s[4],a[10]','s[4],k[4],a[10]').replace('for(int&b:a.s)cin>>b;','for(int&b:a.s)cin>>b;for(int&b:a.k)cin>>b;')
a=s.index('void runone(');b=s.index('int main(){',a)
s=s[:a]+r'''map<int,vector<Opt>> opt_;
int oldOptb=-1;
const vector<Opt>&opts_(int b,int sh,int k,int pure,const vector<B>&F){
 if(oldOptb!=b){oldOptb=b;opt_.clear();}
 int key=(sh*7+k)*2+pure;
 if(auto q=opt_.find(key);q!=opt_.end())return q->second;
 vector<Opt>V;
 for(B a:F){
  int n=pc(a);if(n!=k)continue;
  if((k>sh&&!square(a,b))||(pure&&pro[a].bridge))continue;
  int e=need(a,b,sh);if(e>d)continue;
  auto q=pro[a];
  V.push_back({a,nodepos(a),endpointpos(a),k,e,q.comp,q.bridge});
 }
 return opt_.emplace(key,move(V)).first->second;
}
void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={},joint[4][4]={},delta[4]={h.s[0]-(h.k[0]>=5?4:3),h.s[1]-h.k[1],h.s[2]-h.k[2],h.s[3]-(h.k[3]>=4?4:3)};
 for(int j=0;j<N;j++){
  int v=h.cap[j];
  for(int f=1;f<16;f++)budget[f]+=bool(v&f);
  for(int i=0;i<4;i++)for(int k=i+1;k<4;k++)if((v>>i&1)&&(v>>k&1))joint[i][k]++;
 }
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)joint[i][j]=max(0,joint[i][j]-delta[i]-delta[j]);
 B shared=((1u<<ne)-1)&~(1u<<b);
 const auto& Big=opts_(b,h.s[0],h.k[0],0,F);
 const auto& A=opts_(b,h.s[1],h.k[1],0,F);
 const auto& C=opts_(b,h.s[2],h.k[2],0,F);
 const auto& T=opts_(b,h.s[3],h.k[3],1,F);
 auto okpair=[&](Opt const&a,Opt const&x,int i,int j){
  return !(a.m&x.m)&&a.e+x.e<=d&&pc(a.av&x.av&shared)>=joint[i][j]&&need(a.m|x.m,b,budget[(1<<i)|(1<<j)])<=d;
 };
 for(const auto&a:A)for(const auto&c:C){
  if(!okpair(a,c,1,2)||!commonpq(a.comp|c.comp,a.bridge|c.bridge))continue;
  countS++;
  for(const auto&z:Big){
   if(a.e+c.e+z.e>d||!okpair(z,a,0,1)||!okpair(z,c,0,2))continue;
   if(need(a.m|c.m|z.m,b,budget[7])>d)continue;
   if(!commonpq(a.comp|c.comp|z.comp,a.bridge|c.bridge|z.bridge))continue;
   base++;
   for(const auto&t:T){
    if(a.e+c.e+z.e+t.e>d||!okpair(z,t,0,3)||!okpair(a,t,1,3)||!okpair(c,t,2,3))continue;
    B U=a.m|c.m|z.m|t.m;
    if(need(U,b,budget[15])>d||need(a.m|c.m|t.m,b,budget[14])>d||
       need(z.m|a.m|t.m,b,budget[11])>d||need(z.m|c.m|t.m,b,budget[13])>d)continue;
    packed++;
    array<Opt,4>O{z,a,c,t};array<B,10>J{};
    bool ok=true;
    for(int i=0;i<10;i++){
     B nz=0;for(int g=0;g<4;g++)if(!(h.a[i]>>g&1))nz|=O[g].m;
     J[i]=trim(~0u,nz);if(!J[i]){ok=false;break;}
    }
    if(!ok)continue;
    early++;
    if(testmain(h,b,O,internal(U),J)){
     ++live;cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<z.m<<" "<<a.m<<" "<<c.m<<" "<<t.m<<"\n";
    }
   }
  }
 }
}
'''+s[b:]
s=s.replace('assert(n==8446)','assert(n==8476)').replace('keyb=-1;pairs_cache.clear();big_cache.clear();','keyb=-1;oldOptb=-1;opt_.clear();pairs_cache.clear();big_cache.clear();')
(p/'concurrent_two_big_transverse_physical.cpp').write_text(s)
s=(p/'nontransverse_one_big_physical.py').read_text().replace('nontransverse_one_big_physical','concurrent_two_big_transverse_physical')
s=s.replace("'nontransverse_one_big_profiles.json'","'concurrent_two_big_transverse_profiles.json'")
s=s.replace('sets=set(sets)|{mask(J)for J in combinations(range(30),2)}','sets=set(sets)|{mask(J)for k in (1,2)for J in combinations(range(30),k)}').replace('assert len(sets)==8446','assert len(sets)==8476')
s=s.replace('for i,(n,a,c,H0,s0,t)in enumerate(X):Z0.extend([n,i,*s0,*a,*c,*H0])','for i,(n,a,c,H0,s0,t,k)in enumerate(X):Z0.extend([n,i,*s0,*k,*a,*c,*H0])')
(p/'concurrent_two_big_transverse_physical.py').write_text(s)
