"""Derive a strengthened but sound native solver from pcap.cpp.
Every binary price uses only original point quotas. Per-orbit centering subtracts a
constant row price whose value is known from the parent histogram. No joint-frequency
realizability is assumed. A new geometric level retains the complete old proof.
"""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
s=(p/"pcap.cpp").read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("struct Lvl{vector<int> parityCap;","struct Lvl{vector<U> yy;vector<int> req;vector<int> parityCap;")
anchor="  map<set<int>,int> PG; set<int>coveredG;"
insert=r"""  set<U> pr;
  auto rev=[&](U y){y&=FULL;for(U s:o.P)if((y&s)==s)y^=s;if(y)pr.insert(y);};
  auto put=[&](U y){rev(y);rev(FULL^y);};
  for(U y:Y)put(y);
  auto row=[&](int x){if(pc(x)>3)x^=127;return int(lower_bound(V.begin(),V.end(),x)-V.begin());};
  // Lines in the folded binary cube: no integral a(S)=1 trace hits three collinear points.
  for(int x=0;x<63;x++)for(int y=x+1;y<63;y++){int t=row(V[x]^V[y]);if(t<y)continue;
   if(2*h-D[x]-D[y]-D[t]<=7)put((U(1)<<x)|(U(1)<<y)|(U(1)<<t));}
  // Joint base/partner quotas under a permutation of the currently unfixed labels.
  // For each choice of feature masks R and partner J we aggregate all rows R union J.
  if(l<=4){
   for(int d=1;d<=3;d++){
    vector<int>fs,up;for(int m=0;m<128;m++){if(!(m&~fm)&&pc(m)<=3-d)fs.push_back(m);if(!(m&fm)&&pc(m)==d)up.push_back(m);}
    if(up.size()<=1)continue;int nf=fs.size();
    for(int fn=1;fn<(1<<nf);fn++){
     if(nf>4&&pc(fn)>3)continue;
     vector<pair<int,U>> v;
     for(int u:up){int dm=0;U y=0;for(int j=0;j<nf;j++)if(fn>>j&1){int z=row(fs[j]|u);dm+=D[z];y|=U(1)<<z;}v.emplace_back(dm,y);}
     sort(v.begin(),v.end(),greater<pair<int,U>>());U cur=0;
     for(int k=0;k+1<v.size();k++){cur|=v[k].second;put(cur);}
    }
   }
  }
  for(U y:pr){o.yy.push_back(y);int v=0;for(U t=y;t;t&=t-1)v+=D[__builtin_ctzll(t)];o.req.push_back(v);}
"""
sub(anchor,insert+anchor)
sub("for(U y:Y){int mi=63,mx=0;for(int i:b.atoms){int c=pc(A[i].h&y);mi=min(mi,c);mx=max(mx,c);}b.cmi.push_back(mi);b.cma.push_back(mx);}",
 "for(U y:o.yy){int mx=0;for(int i:b.atoms)mx=max(mx,pc(A[i].h&y));b.cma.push_back(mx);}")
sub("for(int r=0;r<Y.size();r++){int ma=0;for(auto[j,n]:sel)ma+=n*o.b[j].cma[r];if(ma<yd[r])return false;}",
 """static vector<unsigned short> ag;const int nr=o.req.size();ag.assign(nr,0);
 for(auto[j,n]:sel){auto const&score=o.b[j].cma;for(int r=0;r<nr;r++)ag[r]+=n*score[r];}
 for(int r=0;r<nr;r++)if(ag[r]<o.req[r])return false;""")
sub('cout<<" tests "<<Y.size()<<endl;', 'cout<<" tests "<<Y.size()<<" joint";for(auto&o:L)cout<<" "<<o.yy.size();cout<<endl;')
Path(sys.argv[1]).write_text(s)

