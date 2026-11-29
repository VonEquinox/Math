"""Complete sharp N>=34, h=7 source-region reduction for pentagon-punctured ten-direction 10-source model. Actual vertex degrees: five points of missing pentagon have 2 triangle + 1 pentagon, the other 25 have 2+2. All original 20 triangles retained, 11/12 pentagons. At least six short representatives are truly protected OFF the missing facet; never require the seventh one to be so."""
from pathlib import Path
import sys,subprocess
from collections import defaultdict,Counter
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];O=h/'pent10_fivefour'
def prep():
 from facet_puncture_shape_collect import props,iso
 L=[];seen=defaultdict(list);raw=Counter()
 for k in range(7):
  for l in(O/f'top{k}.dat').open():
   q=list(map(int,l.split()));ci,orientation,s,n,*C=q;C=tuple(sorted(C));assert len(C)==n and sum(c.bit_count()==3 for c in C)==s;raw[s,n]+=1;p=props(C)[2];a=seen[p];i=next((j for j in a if iso(C,L[j])),None)
   if i is None:a.append(len(L));L.append(C)
 with(O/'shape_top.dat').open('w')as f:
  for i,c in enumerate(L):print(i,0,0,0,'x',len(c),sum(m.bit_count()==3 for m in c),*c,file=f)
 print('PASS full ten-slot support equalities by permutation (not merely hashes), all source shape families',raw,'exact complexes',len(L),'classes',Counter((len(c),sum(t.bit_count()==3 for t in c))for c in L),flush=True)
def build():
 s=(h/'original_real_facet_stars.cpp').read_text().replace('bool ok(vector<M> S,M X)','bool ok(vector<M> S,M X,M sh)')
 s=s.replace('vector<char>on(N,1),need(N);','vector<char>on(N,1),need(N);M strongOnly=0,weakOnly=0;')
 s=s.replace('nH[1]<12||nL[0]>20||nL[1]>12','nH[1]<11||nL[0]>20||nL[1]>11').replace('(s?12:20)','(s?11:20)').replace('  for(M p=X;p;','  M maybeStrong=0,maybeWeak=0;for(M p=X;p;')
 s=s.replace('t.size()<2||u.size()<2','t.size()<2||u.size()<1').replace('int cases=0;','int cases=0,strong=0,weak=0;')
 w='for(int d=0;d<up.size();d++)for(int e=0;e<d;e++)';s=s.replace(w,'''if(!(strongOnly&bv))for(int g:up){if(int(need[g])!=us.size())continue;cases++;weak++;hits[i]++;hits[j]++;hits[g]++;}
    if(!(weakOnly&bv))'''+w)
 s=s.replace('cases++;hits[i]++;hits[j]++;hits[g]++;hits[f]++;','cases++;strong++;hits[i]++;hits[j]++;hits[g]++;hits[f]++;')
 s=s.replace('if(!cases)return false;t.insert','if(!cases)return false;if(strong)maybeStrong|=bv;if(weak)maybeWeak|=bv;t.insert')
 s=s.replace('  if(!changed)return true;','''  if(pc(maybeStrong)<25||pc(maybeWeak)<5||pc(maybeStrong&sh)<6)return false;
  M ss=strongOnly,ww=weakOnly;if(pc(maybeStrong)==25)strongOnly|=maybeStrong;if(pc(maybeWeak)==5)weakOnly|=maybeWeak;if(pc(maybeStrong&sh)==6)strongOnly|=maybeStrong&sh;
  strongOnly|=X&~maybeWeak;weakOnly|=X&~maybeStrong;if(strongOnly&weakOnly)return false;changed|=ss!=strongOnly||ww!=weakOnly;
  if(!changed)return true;''')
 s=s.replace('assert(pc(sm)==h&&h>=11)','assert(pc(sm)==h&&h>=6)').replace('m<2048','m<1024').replace('ok(move(S),X)','ok(move(S),X,sm&X)').replace('if(k0<11)','if(k0<6)').replace('original true 3.5.3.5 per native point','pentagon puncture 25 strong/5 weak true native points and all six actual protected short sources')
 p=O/'weak5star.cpp';e=Path('/tmp/ico_punc9/weak5star');p.write_text(s);subprocess.run(['g++','-O2','-std=c++17',p,'-o',e],check=True)
def make_positive():
 from reflection_search import fs
 s=(O/'weak5star.cpp').read_text().split('int main(')[0]+'''int main(){int n;while(cin>>n){vector<M>S(n);for(M&t:S)cin>>t;M sh;cin>>sh;cout<<ok(S,(1ull<<30)-1,sh)<<endl;}}''';p=O/'weak5star_pc.cpp';e=Path('/tmp/ico_punc9/weak5star_pc');p.write_text(s);subprocess.run(['g++','-O1','-std=c++17',p,'-o',e],check=True);G=[sum(1<<i for i in y)for y in fs[1:]];u=sum(1<<i for i in sorted(set(range(30))-set(fs[0]))[:6]);v=sum(1<<i for i in fs[0])|(u&-u);r=subprocess.run([e],input='\n'.join(str(len(G))+' '+' '.join(map(str,G))+f' {x}'for x in (u,v)),capture_output=True,text=True,check=True);assert r.stdout.split()==['1','0'];print('PASS genuine pentagon-punctured facets and six strong native rows accepted; placing five of six required shorts in true missing pentagon correctly rejected',flush=True)
if __name__=='__main__':prep();build();make_positive()
