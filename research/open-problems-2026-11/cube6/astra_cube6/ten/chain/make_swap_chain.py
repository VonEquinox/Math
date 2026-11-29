"""Exact restrictions for two or three disjoint transpositions, via invariant block flags.
Requires cycgroup.cpp. No parity packing, dual LP or rounded data."""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p/"cycgroup.cpp").read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("int opdim=3;int stopcy(){return 7-opdim;}","int opdim=2,pairs=2;int stopcy(){return 6-pairs;}")
sub("void setup(){","vector<int> cuts;void setup(){")
sub("for(int i=stopcy();i<7;i++)ac[order[i]]=A[j].a[order[i==6?stopcy():i+1]];", "for(int i=7-2*pairs;i<7;i+=2)swap(ac[order[i]],ac[order[i+1]]);")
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
sub("if(vv.size()==1)continue;int a=vv[0],b=vv[1];", "if(vv.size()==1)continue;if(vv.size()>2){for(int a:vv){axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[i]-o.de[i]+nx.de[a]);}continue;}int a=vv[0],b=vv[1];")
sub("if(ac>5)opdim=atoi(av[5]);assert(opdim==2||opdim==3||opdim==5);", "if(ac>5)pairs=atoi(av[5]);assert(pairs>=1&&pairs<=3);")
sub("assert(N==1946);setup();","""assert(N==1946);int fixed=7-2*pairs;for(int i=0;i<fixed;i++)cuts.push_back(1<<order[i]);
 for(int i=fixed;i<5;i+=2)cuts.push_back((1<<order[i])|(1<<order[i+1]));assert(cuts.size()==stopcy());
 for(int i=fixed;i<7;i+=2)cuts.push_back(1<<order[i]);assert(cuts.size()==6);setup();""")
Path(sys.argv[1]).write_text(s)

