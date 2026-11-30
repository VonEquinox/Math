from pathlib import Path
p=Path(__file__).resolve().parent
z=(p/'generic_one_big_wide_physical.cpp').read_text()
a=z.index('void runone(');b=z.index('int main(){',a)
z=z[:a]+r'''void runone(const Ch&h,const vector<B>&F,int b){
 int budget[16]={},joint[4][4]={},delta[4]={h.s[0]-4,h.s[1]-2,h.s[2]-2,h.s[3]-2};
 for(int j=0;j<N;j++){
  int v=h.cap[j];
  for(int f=1;f<16;f++)budget[f]+=bool(v&f);
  for(int i=0;i<4;i++)for(int k=i+1;k<4;k++)if((v>>i&1)&&(v>>k&1))joint[i][k]++;
 }
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)joint[i][j]=max(0,joint[i][j]-delta[i]-delta[j]);
 B shared=((1u<<ne)-1)&~(1u<<b);
 const auto& Big=rightopts(b,h.s[0],true,F);
 const auto& A=rightopts(b,h.s[1],false,F);
 const auto& C=rightopts(b,h.s[2],false,F);
 const auto& T=rightopts(b,h.s[3],false,F);
 for(const auto&t:T){
  if(t.bridge)continue; // Two edges all-nonzero pure flow = actual reverse pair.
  for(const auto&z:Big){
   if(z.m&t.m||z.e+t.e>d||pc(z.av&t.av&shared)<joint[0][3]||need(z.m|t.m,b,budget[9])>d)continue;
   countS++;
   vector<Opt>E[2];
   for(int j=0;j<2;j++)for(const auto&x:(j?C:A)){
    if(x.m&(z.m|t.m)||x.e+z.e+t.e>d||
       pc(x.av&z.av&shared)<joint[0][j+1]||pc(x.av&t.av&shared)<joint[j+1][3]||
       !commonpq(x.comp|z.comp,x.bridge|z.bridge))continue;
    if(need(x.m|z.m,b,budget[1|(2<<j)])>d||
       need(x.m|t.m,b,budget[8|(2<<j)])>d||
       need(x.m|z.m|t.m,b,budget[9|(2<<j)])>d)continue;
    E[j].push_back(x);
   }
   for(const auto&a:E[0])for(const auto&c:E[1]){
    if(a.m&c.m||a.e+c.e+z.e+t.e>d||pc(a.av&c.av&shared)<joint[1][2])continue;
    if(!commonpq(a.comp|c.comp|z.comp,a.bridge|c.bridge|z.bridge))continue;
    base++;
    B U=a.m|c.m|z.m|t.m;
    if(need(U,b,budget[15])>d||need(a.m|c.m|z.m,b,budget[7])>d||
       need(a.m|c.m|t.m,b,budget[14])>d||need(a.m|c.m,b,budget[6])>d)continue;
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
'''+z[b:]
z=z.replace('cap[25]','cap[31]').replace('sup[25]','sup[31]').replace('int p[25]','int p[31]')
(p/'nontransverse_one_big_physical.cpp').write_text(z)
s=(p/'generic_one_big_wide_physical.py').read_text()
s=s.replace('generic_one_big_wide_physical','nontransverse_one_big_physical').replace('generic_one_big_chart_masks.json','nontransverse_one_big_profiles.json')
s=s.replace('for w in (20,22):','for w in (20,22,26,28,30):').replace('for N in (19,20,21,22,23,24):','for N in range(19,31):')
s=s.replace('for i,(n,a,c,H0,s0)in enumerate(X):','for i,(n,a,c,H0,s0,t)in enumerate(X):').replace('Z0=[len(X)]','assert all(r[0]<=30 for r in X)\nZ0=[len(X)]')
s=s.replace("cli.add_argument('--circuits',type=int);opt=cli.parse_args()","cli.add_argument('--circuits',type=int); cli.add_argument('--catalog',default='nontransverse_one_big_profiles.json'); cli.add_argument('--tag',default='');opt=cli.parse_args()")
s=s.replace("Ptag=f'_N{opt.circuits}' if opt.circuits else ''","Ptag=opt.tag+(f'_N{opt.circuits}' if opt.circuits else '')")
s=s.replace("ME/'nontransverse_one_big_profiles.json'","ME/opt.catalog")
(p/'nontransverse_one_big_physical.py').write_text(s)
