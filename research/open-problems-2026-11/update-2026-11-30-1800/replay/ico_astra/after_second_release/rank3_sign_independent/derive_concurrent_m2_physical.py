from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'generic_one_big_wide_physical.cpp').read_text()
s=s.replace('int N,id,s[4]','int N,id,tag,s[4]').replace('cin>>a.N>>a.id','cin>>a.N>>a.id>>a.tag')
s=s.replace('if(big&&sh==4&&!square(x,b))continue;','if(big&&(pro[x].bridge||(sh==4&&!square(x,b))))continue;')
a=s.index('void runone(');b=s.index('int main(){',a)
s=s[:a]+r'''vector<array<B,3>> CH[2];
void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={};
 for(int j=0;j<N;j++)for(int f=1;f<16;f++)budget[f]+=bool(h.cap[j]&f);
 const auto&Big=rightopts(b,h.s[0],true,F);
 const auto catch0=[&](const Opt&a, B x,B y,B z){
  array<B,4>J{a.m,x,y,z};
  if(a.m&(x|y|z))return;
  countS++;
  int nd=0;
  for(int f=1;f<16;f++){
   B k=0;for(int i=0;i<4;i++)if(f>>i&1)k|=J[i];
   int e=need(k,b,budget[f]);if(e>d)return;
   if(pc(f)==1)nd+=e;
  }
  if(nd>d)return;
  packed++;
  array<Opt,4> V{};
  for(int i=0;i<4;i++)V[i].m=J[i];
  array<B,10>U0{};
  for(int i=0;i<10;i++){
   B nz=0;for(int j=0;j<4;j++)if(!(h.a[i]>>j&1))nz|=J[j];
   if(!(U0[i]=trim(~0u,nz)))return;
  }
  early++;
  if(testmain(h,b,V,internal(a.m|x|y|z),U0)){
   ++live;cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b<<" "<<a.m<<" "<<x<<" "<<y<<" "<<z<<"\n";
  }
 };
 if(h.tag<2){
  for(const auto&a:Big)for(auto J:CH[h.tag])catch0(a,J[0],J[1],J[2]);
  return;
 }
 const auto& OA=rightopts(b,h.s[1],false,F);
 const auto& OB=rightopts(b,h.s[2],false,F);
 const auto& OC=rightopts(b,h.s[3],false,F);
 for(const auto&q:Big)for(const auto&a:OA){
  if(q.e+a.e>d||(q.m&a.m)||need(q.m|a.m,b,budget[3])>d)continue;
  for(const auto&x:OB){
   if(q.e+a.e+x.e>d||((q.m|a.m)&x.m)||!commonpq(a.comp|x.comp,a.bridge|x.bridge))continue;
   if(need(a.m|x.m,b,budget[6])>d||need(q.m|a.m|x.m,b,budget[7])>d)continue;
   for(const auto&y:OC){
    if(q.e+a.e+x.e+y.e>d||((q.m|a.m|x.m)&y.m))continue;
    if(!commonpq(a.comp|x.comp|y.comp,a.bridge|x.bridge|y.bridge))continue;
    catch0(q,a.m,x.m,y.m);
   }
  }
 }
}
'''+s[b:]
s=s.replace(' cin>>n;\n for(idx=0',' for(auto&u:CH){cin>>n;u.resize(n);for(auto&t:u)for(B&v:t)cin>>v;}\n cin>>n;\n for(idx=0')
(p/'concurrent_m2_transverse_physical.cpp').write_text(s)
s=(p/'generic_one_big_wide_physical.py').read_text()
s=s.replace('(19,20,21,22,23,24)','(19,20,22,23,24)').replace('generic_one_big_chart_masks.json','concurrent_m2_transverse_profiles.json')
s=s.replace('Z0=[len(X)]','''case={'same-222':0,'same-322':1,'mixed-332':2}
def dex(m):return (m>>3)|((m&7)<<1)
X=[(n,[dex(m)for m in a],c,[dex(m)for m in H0],[s[3],*s[:3]],case[tag])for n,a,c,H0,s,tag in X]
Z0=[len(X)]''')
s=s.replace('for i,(n,a,c,H0,s0)in enumerate(X):Z0.extend([n,i,*s0,*a,*c,*H0])','for i,(n,a,c,H0,s0,t)in enumerate(X):Z0.extend([n,i,t,*s0,*a,*c,*H0])')
s=s.replace('*R0,len(I)])','''*R0])
P0=json.loads((ME/'concurrent_m2_small_chords.json').read_text())
assert list(map(len,P0))==[1080,7440]
for K0 in P0:Z0.extend([len(K0),*(x for a in K0 for x in a)])
Z0.append(len(I))''').replace('generic_one_big_wide_physical','concurrent_m2_transverse_physical')
(p/'concurrent_m2_transverse_physical.py').write_text(s)
