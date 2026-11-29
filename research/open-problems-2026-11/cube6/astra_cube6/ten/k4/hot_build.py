from pathlib import Path
p=Path(__file__).resolve().parent
src=(p/'../../../astra_max_plane/k10/graph_hotdual.cpp').read_text().split('int main(')[0]
src=src.replace('R=d.size();col.resize(N);',r'''// Exact singleton excess<=3, total exceptional<=1, and per-surface harmonic costs.
  M ls1=0,ls2=0;int vi=0;for(int v=1;v<128;v++)if(pc(v)<=3){if(pc(v)==1)ls1|=M(1)<<vi;if(pc(v)==2)ls2|=M(1)<<vi;vi++;}
  vector<int>units;for(int j=0;j<N;j++){M u=C[ids[j]];int w=pc(u)+9*pc(u&ls1)+pc(u&ls2);if(w==60)units.push_back(j);}rows.push_back(units);d.push_back(h-1);
  for(M m=ls1;m;m&=m-1){int i=__builtin_ctzll(m),cap=h-gr.d[i]-3;if(cap>0){vector<int>neg;for(int j=0;j<N;j++)if(!(C[ids[j]]>>i&1))neg.push_back(j);rows.push_back(neg);d.push_back(cap);}}
  R=d.size();col.resize(N);''')
src=src.replace('max<long long>(0,min<long long>(10000000,llround(y[r]*1.e6)))','max<long long>(0,min<long long>(10000000,llround(max(-10.,min(10.,y[r]))*1.e6)))')
src+=r'''
struct Group{int t,q;vector<int>ids;};struct Case{int g,o;vector<Group>grp;};
int main(int ac,char**av){int shard=atoi(av[3]),mod=atoi(av[4]);vector<M>C;M m;{ifstream f("nonedge.bin",ios::binary);while(f.read((char*)&m,8))C.push_back(m);}
 vector<Pt>P;{ifstream f("six10.parts");Pt p;while(f>>p.e>>p.s>>p.cap>>p.b)P.push_back(p);}vector<Gr>GS;{ifstream f("six10.graphs");int i,o,n;Gr g;while(f>>i>>g.g>>g.E>>o>>n){g.d.resize(63);for(int&v:g.d)f>>v;GS.push_back(g);}}
 map<int,vector<Case>>all;{ifstream f(av[1]);int g,o,n;while(f>>g>>o>>n){Case ca{g,o};for(int i=0;i<n;i++){int t,q,s;f>>t>>q>>s;ca.grp.push_back({t,q,vector<int>(s)});}for(auto&x:ca.grp)for(int&j:x.ids)f>>j;if(g%mod==shard)all[g].push_back(move(ca));}}
 ofstream out(av[2]);long long total=0,pass=0,cc0=0,cc1=0;for(auto&[g,cs]:all){int keep=0;vector<int>ct(C.size(),-1),cid;for(auto&ca:cs)for(auto&x:ca.grp)for(int j:x.ids)if(ct[j]<0)ct[j]=x.t,cid.push_back(j);else assert(ct[j]==x.t);Dual d(cid,ct,40,C,GS[g],P,40);for(auto&ca:cs){total++;vector<int>nx(40);for(auto&x:ca.grp)nx[x.t]=x.q,cc0+=x.ids.size();vector<vector<int>>fil;if(!d.solve(nx,fil))continue;bool good=true;for(auto&x:ca.grp){auto &t=fil[x.t];sort(t.begin(),t.end());x.ids.erase(remove_if(x.ids.begin(),x.ids.end(),[&](int id){return !binary_search(t.begin(),t.end(),id);}),x.ids.end());if(x.ids.empty())good=false;}if(!good)continue;pass++;keep++;out<<g<<' '<<ca.o<<' '<<ca.grp.size();for(auto&x:ca.grp){cc1+=x.ids.size();out<<' '<<x.t<<' '<<x.q<<' '<<x.ids.size();}for(auto&x:ca.grp)for(auto j:x.ids)out<<' '<<j;out<<'\n';}out.flush();cout<<g<<" from "<<cs.size()<<" kept "<<keep<<endl;}cout<<"TOTAL "<<total<<" -> "<<pass<<" candidate cells "<<cc0<<" -> "<<cc1<<endl;}
'''
(p/'hot.cpp').write_text(src)
