"""Form exact regional spectra test for any fixed seven-label cut graph."""
from pathlib import Path
s=Path('star_sharp.cpp').read_text()
a=s.index('int main(');b=s.index(' for(U a:uni)',a)
s=s[:a]+'''int main(int ac,char**av){if(ac<5)return 2;ifstream ff("nonedge.bin",ios::binary);U z;while(ff.read((char*)&z,8))AV[z]=A.size(),A.push_back(z);
 ifstream kk(av[4]);int G,slots,K,nb;kk>>G>>slots>>K>>nb;vector<int>need(K);for(int&i:need)kk>>i;L.assign(K,0);for(U&v:L)kk>>v;
 vector<int>reps;for(int t=0;t<nb;t++){int w,n,h;kk>>w>>n;for(int i=0;i<K;i++)kk>>h;vector<int>v(n);for(int&j:v)kk>>j;sort(v.begin(),v.end());reps.push_back(v[0]);for(int j:v)OR[j]=v;}
 ifstream gg("six7.graphs");int g,m,e,or0,n,full=0;while(gg>>g>>m>>e>>or0>>n){vector<int>d(63);for(int &v:d)gg>>v;if(g==G)D=d,full=m;}
 for(int i=0;i<K;i++){int d=0;for(int j=0;j<63;j++)if(L[i]>>j&1)d+=D[j];assert(d==need[i]);}
 int ix[128];for(int x=1;x<128;x++)if(pc(x)<=3){ix[x]=V.size();V.push_back(x);}array<int,7>op={0,1,2,3,4,5,6};vector<pair<int,int>>ee;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ee.emplace_back(i,j);
 vector<int>maps;do{int em=0;for(int e=0;e<21;e++)if(full>>e&1){auto [i,j]=ee[e];i=op[i];j=op[j];if(i>j)swap(i,j);em|=1<<distance(ee.begin(),find(ee.begin(),ee.end(),make_pair(i,j)));}if(em!=full)continue;array<int,63>im;for(int i=0;i<63;i++){int y=0;for(int j=0;j<7;j++)if(V[i]>>j&1)y|=1<<op[j];im[i]=ix[y];}gps.push_back(im);}while(next_permutation(op.begin(),op.end()));
 set<U>uni; U ALL=(1ULL<<63)-1;auto add=[&](U a){if(a&&a!=ALL)uni.insert(a);};vector<U>base;for(int l=0;l<K;l++)base.push_back(L[l]);if(K<=11){for(int m=1;m<(1<<K);m++){U r=0;for(int i=0;i<K;i++)if(m>>i&1)r|=L[i];base.push_back(r);}}else{for(int i=0;i<K;i++)for(int j=0;j<i;j++)base.push_back(L[i]|L[j]);base.push_back(ALL);}
 set<U>seed;for(int m=1;m<128;m++){bool canon=true;if(pc(m)<=3){int j=ix[m];for(auto&im:gps)if(im[j]<j){canon=false;break;}}else if(m!=127){int j=ix[127^m];for(auto&im:gps)if(im[j]<j){canon=false;break;}}if(!canon)continue;
 for(int d=0;d<=3;d++){U eq=0,ge=0,pa=0;for(int i=0;i<63;i++){int h=pc(V[i]&m);if(h==d)eq|=1ULL<<i;if(h>=d)ge|=1ULL<<i;if((h&1)==(d&1))pa|=1ULL<<i;}seed.insert(eq);seed.insert(ge);seed.insert(pa);}}
 for(U u:seed)for(U w:base)add(u&w);for(int j:reps){add(A[j]);add(ALL^A[j]);for(U r:L){add(r&A[j]);add(r&~A[j]);}}''' + s[b:]
s=s.replace('for(int l=1;l<=6;l++)','for(int l=0;l<K;l++)')
s=s.replace('assert(g==4);','assert(g==G);')
a=s.index(' for(int j:use)if(!OR.count(j))');b=s.index(' loc.resize',a);s=s[:a]+s[b:]
s=s.replace('int E[7]{};','vector<int>E(K,0);').replace('ofstream fo(av[2]);','ofstream fo(av[2]);').replace(' geometric direction representatives ',' geometric directions ').replace(' six-layer star subhistograms',' regional histograms').replace(' complete transitive S6 orbits',' complete transitive graph-stabilizer orbits')
Path('orbit_sharp.cpp').write_text(s)
