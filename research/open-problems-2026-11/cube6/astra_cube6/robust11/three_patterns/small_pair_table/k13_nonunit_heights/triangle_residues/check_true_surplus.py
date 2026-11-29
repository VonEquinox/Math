from pathlib import Path
from itertools import combinations
import subprocess,json,sys,collections,tempfile
p=Path(__file__).resolve().parent;small=p.parent.parent.parent.parent.parent.parent/'small'
if not (small/'upper-10-26-weight1.json').exists():small=Path('astra_cube6/small')
S=list(combinations(range(7),1));E=list(combinations(range(7),2));T=list(combinations(range(7),3));cor=[]
def gen(s,m):
 if len(s)==6:cor.append(s+(1-m,));return
 for a in range(m+1):gen(s+(1-a,),m-a)
gen((),5);ID={c:i for i,c in enumerate(cor)};types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,1,1,1,1)]
from tempfile import TemporaryDirectory
with TemporaryDirectory(dir='/tmp')as d:
 d=Path(d);src=Path(sys.argv[1]);a=src.read_text().index('int main(int ac,char**av){init();PF::prep();');w=src.read_text()[:a]+'''int main(int ac,char**av){init();PF::prep();ZeroY::setbase();ifstream in(av[1]);in>>name>>k>>h;for(int&i:cnt)in>>i;setup();ifstream rows(av[2]);int t,i;int u=(-k%3+3)%3;PF::V v;if(u==1)v.x=PF::A;if(u==2)v.y=PF::A;while(rows>>t>>i){PF::pick.push_back(i);PF::kinds.push_back(t);v=PF::plus(v,t==9?PF::sc9[i]:t==8?PF::ec2[i]:t==7?PF::ec[i]:PF::C[i]);}int w=__builtin_popcountll(v.x)+2*__builtin_popcountll(v.y);assert(w<=T&&(T-w)%3==0);ZeroY::leaf(v.x,v.y,w,PF::kinds,PF::pick);assert(got);cout<<"PASS true positive "<<name<<" triple targets "<<ZeroY::ttset<<" Y "<<ZeroY::ysets<<endl;}''';cc=d/'control.cpp';cc.write_text(w);exe=d/'check';subprocess.run(['g++','-std=c++17','-O2','-mpopcnt',cc,'-o',exe],check=True)
 for k,m in ((10,26),(11,28),(13,33)):
  raw=json.loads((small/f'upper-{k}-{m}-weight1.json').read_text());rows=[tuple(1-int(x)for x in a)for a,n in raw.items()for _ in range(n)];cs=[types.index(tuple(sorted((1-i for i in a if i!=1),reverse=True)))for a in rows];co=collections.Counter(cs);s=[sum(c[i]==1 for c in rows)-k for i in range(7)];assert sum(s)>0 and min(s)>=0;pp=[sum(c[i]+c[j]==1 for c in rows)-k for i,j in E];q=pp.index(min(pp));h=k+pp[q];rare=[(ty,ID[c])for ty,c in zip(cs,rows)if ty<5];tok=[(9,i)for i,v in enumerate(s)for _ in range(v)]+[(7,i)for i,v in enumerate(pp)if i!=q for _ in range(v)]+ ([(7,q)]if(h-k)%3==1 else[(8,q)]if(h-k)%3==2 else[]);(d/'a').write_text(' '.join(map(str,[f'ctrl{k}',k,h,*[co[i]for i in range(7)]])));(d/'b').write_text(''.join(f'{ty} {i}\n'for ty,i in rare+tok));data=subprocess.check_output([exe,d/'a',d/'b'],text=True);l=next(l for l in data.splitlines()if l.startswith('TRUE'));qq=int(l.split('marked ')[1].split()[0]);ids=list(map(int,l.split('ids ')[1].split()));v=[sum(sum(cor[r][i]for i in range(7)if x>>i&1)==1 for r in ids)for x in range(128)];assert v[qq]==v[127^qq]==h and len(ids)==m and all(v[x]>=k for x in range(1,127)if x not in(qq,127^qq));assert [v[1<<i]-k for i in range(7)]==s;print(data.splitlines()[-1],'all 128 native positions checked; actual singleton overages',s,flush=True)
