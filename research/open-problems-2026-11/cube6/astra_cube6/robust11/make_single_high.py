from pathlib import Path
P=Path(__file__).resolve().parent;s=(P/'recover_near.cpp').read_text().replace('#include "../upper_independent.cpp"','#include "../upper_independent.cpp"');s=s[:s.index('int main(int ac,char**av)')]
s=s.replace(' Near(int id,const array<int,128>&e,ofstream&f,ofstream&o)', ' Near(int id,const array<int,128>&e,ofstream&f,ofstream&o,Bv special={})')
s=s.replace('if(ok)Gid.push_back(z);', 'for(int i=0;i<7;i++)if(special[permutations7[z][i]]!=special[i])ok=false;if(ok)Gid.push_back(z);')
s=s.replace('for(int k:split)wtar[j]+=e[k]*(pop(k&t)%2?-1:1);','for(int k:split){int tot=0;for(int i=0;i<7;i++)if(k>>i&1)tot+=special[i];wtar[j]+=(e[k]-(tot==1))*(pop(k&t)%2?-1:1);}')
s+='''
int main(int ac,char**av){targetK=11;init();int id=0;ofstream f(string(av[1])+"-lower.in"),o(string(av[1])+"-upper.in");
 if(atoi(av[2])==1){set<R>remaining;for(int w=1;w<7;w++){for(int a=0;a<35;a++)for(int b=a;b<35;b++)for(int c=b;c<35;c++)remaining.insert({1<<w,tr[a],tr[b],tr[c]});for(int a:edge)for(int b:tr)remaining.insert({1<<w,a,b});}set<R>all;for(auto v:remaining){sort(v.begin()+1,v.end(),[](int a,int b){return pop(a)==pop(b)?a<b:pop(a)<pop(b);});all.insert(v);}assert(all.size()==51030);int cov=0;while(!all.empty()){R v=*all.begin();array<int,128>e{};e[1]=-1;for(int k:v)e[k]++;Near X(id++,e,f,o);X.go();for(int p=0;p<5040;p++)if(pm[p][1]==1){R z;for(int k:v)z.push_back(pm[p][k]);sort(z.begin()+1,z.end(),[](int a,int b){return pop(a)==pop(b)?a<b:pop(a)<pop(b);});cov+=all.erase(z);}}assert(cov==51030);}
 else{for(int tt:{7,14}){array<int,128>e{};e[1]=-1;e[tt]=1;for(Bv b:{Bv{-3,-1,1,1,1,1,2},Bv{-2,-2,1,1,1,1,2}}){set<Bv>rr;do{rr.insert(b);}while(next_permutation(b.begin(),b.end()));while(!rr.empty()){Bv a=*rr.begin();Near X(id++,e,f,o,a);X.go();for(int g=0;g<5040;g++)if(pm[g][1]==1&&pm[g][tt]==tt){Bv x;for(int i=0;i<7;i++)x[permutations7[g][i]]=a[i];rr.erase(x);}}}}}cout<<"ALL upper target/marker orbits "<<id<<endl;return 0;}
''';(P/'singleton_high.cpp').write_text(s)
