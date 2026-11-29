"""Independent cut-graph-free search: add the 21 graphic atoms back to the native search, globally quotient labels.
The entire graph G is an UNKNOWN, never read or fixed. All label signatures are sorted canonically.
"""
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;s=(p.parent/'chain/chain.cpp').read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,a;s=s.replace(a,b)
rep('struct Atom{int id,w;','struct Atom{int fam=-1;int id,w;')
rep('vector<int>V,D,order;','vector<int>V,D,order,reservePlan;int singletonSur=0;U singleMask=0;')
rep('for(int i=1;i<128;i++)if(pc(i)<=3)V.push_back(i);','for(int i=1;i<128;i++)if(pc(i)<=3){if(pc(i)==1)singleMask|=U(1)<<V.size();V.push_back(i);}')
rep('struct Bin{vector<int>atoms,child;','struct Bin{int type=-1,forcedGamma=0;vector<int>atoms,child;')
rep('  for(auto&b:o.b){U a=A[b.atoms[0]].h;','''  for(auto&b:o.b){U a=A[b.atoms[0]].h;int ga=-1;b.type=A[b.atoms[0]].fam;for(int k:b.atoms){assert(A[k].fam==b.type);int gm=0;for(int i=0;i<7;i++)if(A[k].a[i]%2)gm|=1<<i;if(ga==-1)ga=gm;else if(ga!=gm)ga=0;}b.forcedGamma=ga;''')
rep('op.q[j]=n;op.qv.assign','''op.q[j]=n;
  if(L[l].b[bin].type==11)for(int a=0;a<ids.size();a++)if(op.q[a]>L[l+1].b[ids[a]].atoms.size())return;
  op.qv.assign''')
anchor='bool viable(int l,Nec const&sel,vector<int>&cm)'
extra=r'''int singletonDemand(U t){return 10*pc(t)+(singletonSur&&((t&1)!=0));}
bool isoViable(int l,Nec const&sel){
 // The first mark is the unique exceptional singleton if any. Among equally required labels,
 // sort each native column distribution lexicographically, beginning with the true-cut degree.
 array<array<unsigned char,120>,7> labels{};int byGamma[128]={};
 for(auto [j,n]:sel){auto& b=L[l].b[j];if(b.forcedGamma&&((byGamma[b.forcedGamma]+=n)>(b.type==11?1:2)))return false;
  auto&r=A[b.atoms[0]];for(int i=0;i<l;i++){int l0=order[i];
    if(b.type==11)labels[i][0]+=n*(r.a[l0]==1);
    else labels[i][1+b.type*9+4+r.a[l0]]+=n;
  }}
 for(int i=1+singletonSur;i<l;i++)if(labels[i-1]<labels[i])return false;
 return true;
}
'''
rep(anchor,extra+anchor)
rep('if(!viable(l,sel,cm))return;cnt[l]++;','''if(!isoViable(l,sel)||!viable(l,sel,cm))return;
 for(int i=0;i<L[l].P.size();i++)if((L[l].P[i]&singleMask)==L[l].P[i]&&cm[i]!=singletonDemand(L[l].P[i]))return;
 cnt[l]++;''')
rep('axis.push_back(a);lo.push_back(nx.de[a]);hi.push_back(cm[i]-nx.de[b]);','''axis.push_back(a);
 if((nx.P[a]&singleMask)==nx.P[a]){lo.push_back(singletonDemand(nx.P[a]));hi.push_back(lo.back());}
 else{lo.push_back(nx.de[a]);hi.push_back(cm[i]-nx.de[b]);}''')
rep('assert(N==1946);setup();','''assert(N==1967&&p>=7&&p<=11&&h==25&&ac>=6&&order[0]==0);array<int,7>old{};int fam=-1;
 for(auto&t:A){auto aa=t.a;sort(aa.begin(),aa.end());if(aa!=old){fam++;old=aa;}t.fam=fam;}assert(fam==11);
 string ss=av[5];replace(ss.begin(),ss.end(),',',' ');stringstream temp(ss);for(int n;temp>>n;)reservePlan.push_back(n);
 assert(reservePlan.size()==12&&reservePlan[11]==p&&accumulate(reservePlan.begin(),reservePlan.end(),0)==25);
 int ones=0,sp=0;for(int j=0;j<12;j++){auto at=find_if(A.begin(),A.end(),[j](auto&t){return t.fam==j;});ones+=reservePlan[j]*count(at->a.begin(),at->a.end(),1);sp+=reservePlan[j]*(at->w!=60);}
 singletonSur=ones-70;assert(sp<=1&&singletonSur>=0&&singletonSur<=(sp?0:1));
 setup();''')
rep('start(start,0,h,0);','''for(int t=0;t<12;t++)if(reservePlan[t]){assert(L[0].b[t].type==t);sel.emplace_back(t,reservePlan[t]);}baseN=1;run(0,sel);''')
Path(sys.argv[1]).write_text(s)
