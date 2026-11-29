from pathlib import Path
h=Path(__file__).resolve().parent;s=(h/'folded_nine_face_mapping.cpp').read_text()
s=s.replace('struct Gr{unsigned p,s;M h;};','struct Gr{unsigned p,s;M h;bool inj=false;};')
s=s.replace('vector<Pair', 'vector<Pair')
s=s.replace('array<int,25>ass;','array<int,25>ass; int caploc[125]{},danger[19][19][25]{};M span2[32]{};unordered_map<unsigned,unsigned char>rankcache;int numericdrops=0,capdrops=0;')
s=s.replace('int ub(unsigned s){int L=0;for(;s;s&=s-1)L|=C[ct(s)];return sz(L)-r[L];}', 'int ub(unsigned s){auto it=rankcache.find(s);if(it!=rankcache.end())return it->second;unsigned t=s;int L=0;for(;s;s&=s-1)L|=C[ct(s)];int d=sz(L)-r[L];rankcache[t]=d;return d;}')
a=s.index(' bool native(');b=s.index(' bool forced(',a)
s=s[:a]+''' bool inj(int t,const Face&f){return prank(D->T[t])>=3&&ub(f.s)==3;}
 int loccap(M H){int s=0;while(H&&s<31){U lo=(U)H;int i=lo?ct(lo):64+ct(U(H>>64));s+=caploc[i];H^=M(1)<<i;}return s;}
 bool native(const Gr&e){if(!e.s)return !e.p;if(!e.h||sz(e.s)<sz(e.p)||prank(e.p)>ub(e.s))return 0;if(e.inj&&sz(e.s)>loccap(e.h)){capdrops++;return 0;}return 1;}
 bool valid(const Gr&g,int t,const Face&f){unsigned P=D->T[t],S=f.s;M H=D->H[t];bool st=inj(t,f);return native({g.p&P,g.s&S,g.h&H,g.inj||st})&&native({g.p&~P,g.s&~S,g.h&~H,g.inj});}
 bool nums(vector<Gr>&G,unsigned used){
   int owner[32][9]={},forced[20][9]={};unsigned dom[20]={};
   for(unsigned v=used;v;v&=v-1){int f=ct(v),B=F[ass[f]].b;for(int i=0;i<n;i++){unsigned k=C[i]&~B;if(sz(k)==1)owner[i][ct(k)]|=1<<f;}}
   for(auto&e:G)for(unsigned t=e.p;t;t&=t-1){int p=ct(t);dom[p]=e.s;for(int k=0;k<9;k++){unsigned om=used;for(unsigned v=e.s;v&&om;v&=v-1)om&=owner[ct(v)][k];forced[p][k]=om;}}
   bool changed=1;for(int iter=0;iter<3&&changed;iter++){changed=0;for(int p=0;p<D->t;p++)for(unsigned v=dom[p];v;v&=v-1){int c=ct(v);bool nogood=0;
     for(int k=0;k<9&&!nogood;k++)if(owner[c][k])for(int z=0;z<D->t&&!nogood;z++)if(z!=p&&forced[z][k])for(unsigned f=owner[c][k];f&&!nogood;f&=f-1)if(danger[p][z][ct(f)]&forced[z][k])nogood=1;
     if(nogood){dom[p]^=1u<<c;changed=1;if(!dom[p])return false;}}
    if(changed)for(int p=0;p<D->t;p++)for(int k=0;k<9;k++){unsigned a=used;for(unsigned v=dom[p];v&&a;v&=v-1)a&=owner[ct(v)][k];forced[p][k]=a;}
   }
   int match[32];fill(match,match+32,-1);auto aug=[&](auto&&self,int j,unsigned&seen)->bool{for(unsigned v=dom[j]&~seen;v;v&=v-1){int t=ct(v);if(seen>>t&1)continue;seen|=1u<<t;if(match[t]<0||self(self,match[t],seen)){match[t]=j;return true;}}return false;};for(int p=0;p<D->t;p++){unsigned seen=0;if(!aug(aug,p,seen))return false;}return true;}
''' +s[b:]
s=s.replace('if(++nodes>cap)return 2;if(sz(used)==D->m)', 'if(++nodes>cap)return 2;if(sz(used)>=4&&!nums(G,used)){numericdrops++;return 0;}if(sz(used)==D->m)')
s=s.replace('Gr a={g.p&D->T[best],g.s&X.s,g.h&D->H[best]},b={g.p&~D->T[best],g.s&~X.s,g.h&~D->H[best]};','Gr a={g.p&D->T[best],g.s&X.s,g.h&D->H[best],g.inj||inj(best,X)},b={g.p&~D->T[best],g.s&~X.s,g.h&~D->H[best],g.inj};')
s=s.replace('int solve(){if(n<D->t)return 0;','''int solve(){if(n<D->t)return 0;
 for(auto[f,j,p,k]:D->bad){danger[j][k][f]|=1<<p;danger[k][j][p]|=1<<f;}
 vector<int>vertex;set<int>req;for(int i:D->E)req.insert(D->col[i]);for(int a:D->patt){bool vm=true;for(int b:D->patt)if(a!=b&&!(a&~b)){vm=false;break;}if(vm)vertex.push_back(a);}
 for(int i=0;i<D->k;i++){int vc=0,ob=0;for(int j:vertex)if(!(D->patt[i]&~j))vc++,ob+=req.count(j);caploc[i]=vc==1?1:vc==2?2-ob:vc==ob?0:31;}''')
s=s.replace('<<t.nodes<<endl;', '<<t.nodes<<" "<<t.numericdrops<<" "<<t.capdrops<<endl;')
(h/'folded_nine_propagation.cpp').write_text(s)
