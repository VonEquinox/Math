"""General Young subgroups: permit an arbitrary proper split of one current label block."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/"indexed.cpp").read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("void setup(){", "vector<int> cuts;void setup(){")
sub("int fm=0;for(int l=0;l<=6;l++){auto&o=L[l];map<pair<int,int>,int>pts;",
    "vector<int>blocks={127};for(int l=0;l<=6;l++){auto&o=L[l];map<int,int>pts;")
sub("auto x=make_pair(pc(V[i]),V[i]&fm);","int x=0;for(int b:blocks)x=4*x+pc(V[i]&b);")
sub("array<int,7>k;for(int j=0;j<7;j++)k[j]=A[i].a[order[j]];sort(k.begin()+l,k.end());",
    "array<int,7>k;int at=0;for(int bl:blocks){int lo=at;for(int j=0;j<7;j++)if(bl>>j&1)k[at++]=A[i].a[j];sort(k.begin()+lo,k.begin()+at);}assert(at==7);")
sub("assert(L[l-1].kid.back().size()<=2);}}if(l<6)fm|=1<<order[l];}}",
    """assert(L[l-1].kid.back().size()<=4);}}
 if(l<6){int m=cuts[l];int j=0;while(j<blocks.size()&&(blocks[j]&m)!=m)j++;assert(j<blocks.size()&&m&&blocks[j]!=m);
  blocks[j]^=m;blocks.push_back(m);}
 }}""")
sub("if(vv.size()==1)continue;int a=vv[0],b=vv[1];",
    "if(vv.size()==1)continue;if(vv.size()>2){for(int a:vv){axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[i]-o.de[i]+nx.de[a]);}continue;}int a=vv[0],b=vv[1];")
sub('assert(N==1946);setup();','''assert(N==1946);
  string pattern=ac>5?av[5]:"0:1:2:3:4:5";stringstream st(pattern);string piece;
  while(getline(st,piece,':')){int m=0;for(char c:piece){assert(c>='0'&&c<='6');m|=1<<order[c-'0'];}cuts.push_back(m);}assert(cuts.size()==6);
  setup();''')
Path(sys.argv[1]).write_text(s)

