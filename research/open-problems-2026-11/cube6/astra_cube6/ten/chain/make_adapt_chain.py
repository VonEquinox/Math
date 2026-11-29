"""Count or select complete shape strata; selecting is used only together with certified complementary projections."""
from pathlib import Path
from sys import argv
p=Path(__file__).resolve().parent
s=(p/(argv[2]if len(argv)>2 else "indexed.cpp")).read_text()
def sub(a,b):
 global s
 assert s.count(a)==1,a
 s=s.replace(a,b)
sub("using Nec=vector<pair<int,int>>;", """using Nec=vector<pair<int,int>>;map<long long,long long>prof;set<long long>keep;
bool profile=false,selectBase=false;""")
sub("if(l==stopLevel){writes++;","if(l==stopLevel){writes++;if(profile)prof[baseN]++;")
sub("assert(N==1946);setup();", """assert(N==1946);if(ac>5){string mode=av[5];if(mode=="profile")profile=true;
 else if(mode=="select"){selectBase=true;int ct;f>>ct;assert(f&&ct>0);for(int i=0;i<ct;i++){long long x;f>>x;assert(f&&x>0);keep.insert(x);}assert(keep.size()==ct);}
 else assert(false);}setup();""")
sub("baseN++;run(0,sel);","baseN++;if(!selectBase||keep.count(baseN))run(0,sel);")
sub('cout<<"base "<<baseN<<" visited "', '''if(profile)for(auto [a,b]:prof)cout<<"R "<<a<<' '<<b<<'\\n';cout<<"base "<<baseN<<" visited "''')
Path(argv[1]).write_text(s)

