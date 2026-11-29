"""Independent existential current-sign observations for fixed but incompletely assigned physical masks, with extra genuine XOR assumptions. Every inference is tested against ALL remaining sign completions, each by direct fixed-sign tree test."""
from pathlib import Path
from random import Random
from functools import lru_cache
from itertools import combinations,product
from paired_tree_marking import tr
from qa_doublehub_mark43_bounded import double
import subprocess as sp
r=Random(29111940);W=Path('.')
def main():
 f=Path('/tmp/euler_nmf_work/qa_hyp43');src=f.with_suffix('.cpp');base=(W/'qa_rect_cone_minor43.cpp').read_text();code=base[:base.index('#include "rect_cone_minor43.hpp"')]+'''
#include "hypothetical_hub43.hpp"
int main(){while(cin>>P>>Q){int nv;cin>>nv;R.assign(P,0);C.assign(Q,0);d.assign(P,0);e.assign(Q,0);vector<int> absolute(P);for(int &x:R)cin>>x;for(int &x:absolute)cin>>x;vector<pair<int,int>>var(nv);for(auto &v:var)cin>>v.first>>v.second;int nz;cin>>nz;vector<tuple<int,int,int>>xx(nz);for(auto &v:xx){int a,b,c;cin>>a>>b>>c;v={a,b,c};}UF f;f.unequal(P*Q,P*Q+1);for(int i=0;i<P;i++){d[i]=bc(R[i]);for(int j=0;j<Q;j++)if(R[i]>>j&1){C[j]|=1<<i;e[j]++;if(find(var.begin(),var.end(),make_pair(i,j))==var.end())f.unequal(i*Q+j,absolute[i]>>j&1?P*Q:P*Q+1);}}for(auto [a,b,c]:xx){int x=var[a].first*Q+var[a].second,y=var[b].first*Q+var[b].second;if(c)f.unequal(x,y);else{auto[p,s]=f.root(x);auto[q,t]=f.root(y);if(p!=q){f.p[q]=p;f.v[q]=s^t;}}}bool ok=hyp43::check(P,f);cout<<ok<<" ";for(auto v:var){auto[a,x]=f.root(v.first*Q+v.second);auto[b,y]=f.root(P*Q);cout<<(a==b?(x^y):2);}cout<<"\\n";}}
'''
 src.write_text('#include <tuple>\n'+code);sp.run(['g++','-O1','-std=c++17','-I.',src,'-o',f],check=True)
 origE=[15,11,11,14];origP=[12,10,11,12];A0=[e|496 for e in origE]+[511]*5;B0=origP+[1<<i for i in range(4,9)];Q=[];inp=[]
 for t in range(65):
  # Nondegenerate copies of a local path, plus deliberately re-signed fillers and full-positive obstructions.
  E=A0[:]if t%3 else[511]*9;P=B0[:]if t%3==1 else([w&r.getrandbits(9)for w in E]if t%3==2 else E[:]);pi=list(range(9));r.shuffle(pi);E=[E[v]for v in pi];P=[P[v]for v in pi];v=r.sample([(i,j)for i,w in enumerate(E)for j in range(9)if w>>j&1],4);cs=[(0,1,((P[v[0][0]]>>v[0][1])^(P[v[1][0]]>>v[1][1]))&1)]if t%2 else []
  inp.append(' '.join(map(str,[9,9,len(v),*E,*P,*sum(([i,j]for i,j in v),[]),len(cs),*sum(([a,b,c]for a,b,c in cs),[])])));Q.append((E,P,v,cs))
 rr=sp.run([f],input='\n'.join(inp)+'\n',text=True,capture_output=True,check=True).stdout.splitlines();c=nf=pr=0
 for oo,(E,P,v,cs)in zip(rr,Q):
  o,st=oo.split()
  for ass in product((0,1),repeat=len(v)):
   if any((ass[a]^ass[b])!=h for a,b,h in cs):continue
   if o=='1'and all(z=='2'or int(z)==w for z,w in zip(st,ass)):continue
   pp=P[:]
   for k,(i,j)in enumerate(v):pp[i]=(pp[i]&~(1<<j))|(ass[k]<<j)
   # Direct exact all-doublehub search, no partial-sign UF or heuristic score is reused.
   assert double(E,pp)or double(tr(E,9),tr(pp,9)),(E,pp,v,st,ass)
   c+=1
  nf+=st.count('0')+st.count('1');pr+=o=='0'
 assert c;print('PASS',len(Q),'correlated partial-sign domains+their proposed unit constraints directly checked on',c,'discarded complete sign assignments','native stops',pr,'fixed literal outputs',nf)
if __name__=='__main__':main()
