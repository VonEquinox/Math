"""Independent terminal oracle for the three-row barrier: generate every low-loss true maximal six-dimensional row and test bitwise containment, without rank or a finite field. The repeated outer choice is still the common direct finite argument."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'three_actual_refill.cpp').read_text()
a=s.index('unordered_map<W,bool> aff;');b=s.index(' for(int j=1;j<ac;j++)',a)
s=s[:a]+'''unordered_map<W,bool>aff;vector<W> tbl[64];unsigned nb;
bool existsaff(W s){auto it=aff.find(s);if(it!=aff.end())return it->second;int t[64],nt=0;for(W w=s;w;w&=w-1)t[nt++]=__builtin_ctzll(w);for(int i=0;i<nb;i++){W q=~W(0);for(int j=0;j<nt&&q;j++)q&=tbl[t[j]][i];if(q)return aff[s]=true;}return aff[s]=false;}
int main(int ac,char**av){vector<Row>units;C c{};set<W>L,unit;int cost[7]{0,10,2,1,1,2,10},dd;W b;ifstream f0(av[1]);while(f0>>dd){for(int i=0;i<6;i++)f0>>c[i];f0>>b;assert((b<<1)==hits(dd,c));int h=0;for(W v=(b<<1);v;v&=v-1)h+=cost[__builtin_popcount(__builtin_ctzll(v))];assert(h<=60);if(h<37)continue;sort(c.begin(),c.begin()+6);do{W a=hits(dd,c);L.insert(a);if(h==60&&unit.insert(a).second)units.push_back({dd,c,a});}while(next_permutation(c.begin(),c.begin()+6));}assert(units.size()==462);nb=(L.size()+63)/64;for(auto &x:tbl)x.resize(nb);int j=0;for(W a:L){for(W w=a;w;w&=w-1)tbl[__builtin_ctzll(w)][j/64]|=bit(j%64);j++;}cout<<"actual maximal catalogue loss <=23 "<<L.size()<<" of them exact unit "<<units.size()<<endl;
'''+s[b:].replace(' for(int j=1;j<ac;j++)',' for(int j=2;j<ac;j++)')
(p/'three_actual_geometry.cpp').write_text(s)
