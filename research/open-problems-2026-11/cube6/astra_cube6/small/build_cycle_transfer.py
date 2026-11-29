from pathlib import Path
s=Path('four_transfer.cpp').read_text().replace('ri[15]','ri[7]').replace('array<unsigned char,35>','array<unsigned char,40>').replace('using Key=array<int,10>','using Key=array<int,40>').replace('rawID(32768,-1)','rawID(128,-1)').replace('for(int e=0;e<10;e++){if(a.n[25+e]<k[e])','for(int e=0;e<40;e++){if(a.n[e]<k[e])').replace('a.n[25+e]-=k[e];if(!a.n[25+e])a.active&=~(1ULL<<(25+e));','a.n[e]-=k[e];if(!a.n[e])a.active&=~(1ULL<<e);').replace('U(q[i])<<36','U(q[i])<<40')
i=s.index('for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)e5id');j=s.index(' {ifstream f(pre+".graphs")',i)
s=s[:i]+'''for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)e5.push_back(bit(i)|bit(j));
 {ifstream f("local3-raw7-14.dat");int n,m;f>>n>>m;assert(n==40&&m==7035);for(int j=0;j<n;j++){int v;f>>v;rawID[v]=j;}for(int a=0;a<m;a++){Pat h{};int j,c;while(f>>j&&j>=0){f>>c;assert(j<40);h.n[j]=c;h.active|=1ULL<<j;}patterns.push_back(h);}}
 vector<int>V4={1,2,4,8,3,5,9};vector<int>ci;for(int e:e5){int m=0;for(int i=0;i<7;i++)if(p(V4[i]&e)==1)m|=bit(i);ci.push_back(rawID[m]);assert(rawID[m]>=0);}
 for(int T=0;T<128;T++)if(p(T)==4){Pt f{};vector<vector<int>>bs(1);for(int j=0;j<7;j++)if(T>>j&1)bs[0].push_back(j);for(int j=0;j<7;j++)if(!(T>>j&1))bs.push_back({j});sort(bs.begin(),bs.end(),[](auto&a,auto&b){return a[0]<b[0];});int lab[7];for(int i=0;i<4;i++)for(int k:bs[i])lab[k]=i;
  for(int z=0;z<21;z++){int e=e7[z],a=lab[__builtin_ctz(e)],b=lab[__builtin_ctz(e&(e-1))];if(a==b){f.inner|=bit(z);f.edge[z]=-1;}else f.edge[z]=ci[distance(e5.begin(),find(e5.begin(),e5.end(),bit(a)|bit(b)))];}
  for(int i=0;i<7;i++){int m=0;for(int j=0;j<7;j++)if(V4[i]>>lab[j]&1)m|=bit(j);if(p(m)>3)m^=127;f.ri[i]=rev[m];}P.push_back(f);}assert(P.size()==35);
'''+s[j:]
s=s.replace('for(int i=0;i<15;i++)if(A[j]','for(int i=0;i<7;i++)if(A[j]').replace('p(gg[c.g]&s.inner)!=3','p(gg[c.g]&s.inner)!=4').replace('true 4D pattern tests','true 3D cycle414-pattern tests').replace('literal nonoptimal four-traces','literal impossible three-traces')
Path('cycle_transfer.cpp').write_text(s)
