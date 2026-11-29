"""Across all native axes and all formally guaranteed infinitesimal real axes, impose first the MATROID rank condition for the common physical native representative choice. A shape depending on any actual real metric is never assumed. Use exact separating dense components and a small independently verifiable binary system."""
from pathlib import Path
import eight_lex_shared_direct as base
import subprocess,tempfile,sys
h=Path(__file__).resolve().parent
def src():
 s=base.source()
 a=s.index(' using Mat=array');b=s.index(' U ALL=',a);t=s[a:b];t=t.replace(' U ALL=', ' U ALL=')
 t+=''' for(int ai=0;ai<8;ai++){Mat D;for(int i=0;i<8;i++)for(int j=0;j<8;j++)D[i][j]=q[ai][i][j];GG.insert(D);}'''
 s=s[:a]+t+s[b:];s=s.replace('map<U,int>cut;bool scalar=false;int na=0;', 'map<U,int>cut;bool scalar=false;int na=0;vector<vector<pair<int,int>>>allg;')
 a=s.index('for(auto&D:GG){');b=s.index('for(int i=0;i<11;i++)for(int j=0;',a)
 s=s[:a]+'''for(auto&D:GG){vector<pair<int,int>>ic;int cap=0,dt[11][11]{},z[3]{},loop[11]{};for(int i=0;i<11;i++){if(g[i]<0){loop[i]=1;z[1]++;cap++;ic.emplace_back(1<<i,0);continue;}bool zp=true;for(int l=0;l<8;l++)zp&=!D[g[i]][l];if(zp){loop[i]=1;int pos=0;for(int u=0;u<8&&!pos;u++)for(int v=0;v<8&&!pos;v++)if(D[u][v])pos=D[u][v]*q[g[i]][u][v];assert(pos);int val=pos*sg[i];z[1+val]++;cap++;ic.emplace_back(1<<i,val);}}
 '''+s[b:]
 s=s.replace('if(g[i]>=0&&true)','if(g[i]>=0&&!loop[i])').replace('if(g[j]>=0&&true&&!dt[i][j])','if(g[j]>=0&&!loop[j]&&!dt[i][j])')
 s=s.replace('Ax A{p,nc,z[1],vector<vector<U>>(p,vector<U>(nc))},B{nc,p,z[1],vector<vector<U>>(nc,vector<U>(p))};int direct=0;','vector<pair<int,int>>G;int direct=0;')
 s=s.replace('==e);direct++;','==e);G.emplace_back(p+nc+v[1],p+nc+v[1]);direct++;').replace('assert(!A.M[v[0]][v[2]]);A.M[v[0]][v[2]]=B.M[v[2]][v[0]]=1ull<<ii;','G.emplace_back(v[0],p+v[2]);');s=s.replace('na++;separate(A,ALL,cut);separate(B,ALL,cut);','na++;allg.push_back(move(G));')
 a=s.index('}int state=0;if(!scalar)');b=s.index(' rows++;',a)
 s=s[:a]+''' }int state=0;long long total=0;int rounds=0;U mark=ALL;nodes=0;if(!scalar){int minrank=N;for(int rnd=0;rnd<14;rnd++){rounds++;int added=0;for(auto&G:allg){int f[64];iota(f,f+64,0);auto fs=[&](int i){while(f[i]!=i)i=f[i]=f[f[i]];return i;};
 for(U m=mark;m;m&=m-1){auto[x,y]=G[lo(m)];f[fs(x)]=fs(y);}int ec[64]{},vc[64]{};U verts=0;for(U m=mark;m;m&=m-1){auto[x,y]=G[lo(m)];ec[fs(x)]++;verts|=(1ull<<x)|(1ull<<y);}for(U u=verts;u;u&=u-1)vc[fs(lo(u))]++;
 int rank=0;U rich=0,holes=0;for(int x=0;x<64;x++){rank+=min(ec[x],vc[x]);if(ec[x]>vc[x])rich|=1ull<<x;}for(U u=verts;u;u&=u-1)if(rich>>fs(lo(u))&1)holes|= u&-u;
 if(rnd==0){minrank=min(minrank,rank);if(rank<19){scalar=true;state=0;break;}}if(pc(mark)-rank<=11)continue;
 U rule=0;for(int j=0;j<N;j++){auto[x,y]=G[j];if((holes>>x&1)&&(holes>>y&1))rule|=1ull<<j;}int b=pc(holes)+11;assert(pc(rule&mark)>b);if(!cut.count(rule)||cut[rule]>b)cut[rule]=b,added++;
 }if(scalar)break;if(!added&&pc(mark)==30){state=1;break;}vector<Rule>r={{ALL,30,30},{SH,10,pc(SH)}};for(auto[u,b]:cut){r.push_back({u,0,b});if(30>b)r.push_back({ALL^u,30-b,pc(ALL^u)});}nodes=0;budget=15000;state=ind(0,0,ALL,r);total+=nodes;if(state!=1)break;mark=satmark;assert(pc(mark)==30);state=2;}
 }out<<ix<<" "<<state<<" "<<na<<" "<<cut.size()<<" "<<total<<" "<<scalar<<" "<<rounds;
 if(!state&&!scalar){for(auto[u,b]:cut)out<<" "<<u<<" "<<b;}out<<"\\n";out.flush();\n'''+s[b:]
 s=s.replace('long long nodes=0,budget=', 'U satmark=0;long long nodes=0,budget=').replace('if(!u)return 1;','if(!u){satmark=yes;return 1;}')
 return s
def go(k,n):
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);f=t/'a.cpp';e=t/'a';f.write_text(src());subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_0715_remaining.dat',h/f'eight_hall_{k}.dat',str(k),str(n)],check=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
