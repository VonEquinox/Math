"""Verified weighted native capacities. Each proposed y is arbitrary nonnegative integers; no optimizer decision is used."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p/"indexed.cpp").read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("struct Bin{int parityGroup", "struct Bin{vector<long long> price;int parityGroup")
sub("vector<Atom>A;","vector<array<long long,63>> price;vector<long long>pd;long long priceStops=0;vector<Atom>A;")
sub("int fm=0;for(int l=0", """vector<vector<long long>> score(A.size(),vector<long long>(price.size()));
 for(int v=0;v<price.size();v++){long long need=0;for(int x=0;x<63;x++)need+=D[x]*price[v][x];pd.push_back(need);
  for(int j=0;j<A.size();j++)for(U u=A[j].h;u;u&=u-1)score[j][v]+=price[v][__builtin_ctzll(u)];}
 int fm=0;for(int l=0""")
sub("for(auto&b:o.b){U a=A[b.atoms[0]].h;","""for(auto&b:o.b){b.price.assign(price.size(),0);for(int i:b.atoms)for(int v=0;v<price.size();v++)b.price[v]=max(b.price[v],score[i][v]);U a=A[b.atoms[0]].h;""")
sub("for(int r=0;r<Y.size();r++){int ma=0;","""for(int r=0;r<pd.size();r++){long long ma=0;for(auto[j,n]:sel)ma+=n*o.b[j].price[r];if(ma<pd[r]){priceStops++;return false;}}
 for(int r=0;r<Y.size();r++){int ma=0;""")
sub("assert(N==1946);setup();","""assert(N==1946);int np=0;if(f>>np){assert(np>=0&&np<=3000);price.resize(np);for(auto&row:price)for(auto&x:row){f>>x;assert(f&&x>=0&&x<=1000000000LL);}}setup();""")
sub('" parity-cap-prunes "<<parStopped','" weighted-stops "<<priceStops<<" parity-cap-prunes "<<parStopped')
Path(sys.argv[1]).write_text(s)

