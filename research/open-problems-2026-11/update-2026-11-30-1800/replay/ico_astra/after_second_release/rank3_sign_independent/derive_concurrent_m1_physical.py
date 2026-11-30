from pathlib import Path
p=Path(__file__).resolve().parent
z=(p/'generic_one_big_wide_physical.cpp').read_text()
x=z.index('void runone(');y=z.index('int main(){',x)
z=z[:x]+r'''vector<array<B,4>> key;
void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={};
 for(int j=0;j<N;j++)for(int f=1;f<16;f++)budget[f]+=bool(h.cap[j]&f);
 map<B,bool>sq;
 for(const auto&u:key)for(int t=0;t<2;t++){
  array<Opt,4> V{};
  auto x=u;if(t)swap(x[1],x[2]);
  for(int i=0;i<4;i++)V[i].m=x[i];
  if(!sq.count(x[0]))sq[x[0]]=square(x[0],b);
  if(!sq[x[0]])continue;
  countS++;
  int nd=0;bool ok=true;
  for(int f=1;f<16;f++){
   B a=0;for(int i=0;i<4;i++)if(f>>i&1)a|=x[i];
   int e=need(a,b,budget[f]);if(e>d){ok=false;break;}
   if(pc(f)==1)nd+=e;
  }
  if(!ok||nd>d)continue;
  packed++;
  array<B,10>U0{};bool good=true;
  for(int i=0;i<10;i++){
   B nz=0;for(int j=0;j<4;j++)if(!(h.a[i]>>j&1))nz|=x[j];
   U0[i]=trim(~0u,nz);if(!U0[i]){good=false;break;}
  }
  if(!good)continue;
  early++;
  if(testmain(h,b,V,internal(x[0]|x[1]|x[2]|x[3]),U0)){
   ++live;
   cout<<idx<<" "<<w<<" "<<N<<" "<<d<<" "<<h.id<<" "<<b;
   for(B j:x)cout<<" "<<j;
   cout<<"\n";
  }
 }
}
'''+z[y:]
z=z.replace(' cin>>n;\n for(idx=0',' cin>>n;key.resize(n);for(auto &x:key)for(B &a:x)cin>>a;\n cin>>n;\n for(idx=0')
(p/'concurrent_m1_transverse_physical.cpp').write_text(z)
z=(p/'generic_one_big_wide_physical.py').read_text()
z=z.replace('(19,20,21,22,23,24)','(19,20,23,24)').replace('generic_one_big_chart_masks.json','concurrent_m1_transverse_profiles.json')
z=z.replace('Z0=[len(X)]','''def dex(m):return (m>>3)|((m&7)<<1)
X=[(n,[dex(m)for m in a],c,[dex(m)for m in H0],[s[3],*s[:3]])for n,a,c,H0,s in X]
Z0=[len(X)]''')
z=z.replace('*R0,len(I)])','''*R0])
P0=sorted({(mask(j),mask(a),mask(b),mask(c))
           for j,r,s,a,b,c,w in json.loads((ME/'concurrent_m1_chords_remaining.json').read_text())})
assert len(P0)>1000
Z0.extend([len(P0),*(x for a in P0 for x in a),len(I)])''')
z=z.replace('generic_one_big_wide_physical','concurrent_m1_transverse_physical')
(p/'concurrent_m1_transverse_physical.py').write_text(z)
