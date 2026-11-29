"""Independent localization by pairwise signed slope comparisons, tie-contracted DAG/no strict cycles. Compares every emitted old-base/trit-index row to weak ranks, including all degeneracies at a spanned-line intersection. No assumption on triratios from a single metric realization."""
from pathlib import Path
import subprocess,tempfile
h=Path(__file__).resolve().parent;D=h/'nine_intersect'
def go():
 s=(h/'nine_native_intersection_extensions.cpp').read_text()
 a=s.index('int ncode=1;');b=s.index('int zeros=z;',a)
 s=s[:a]+r"""
 map<pair<int,int>,int>unknown;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)if(x[i]*y0[j]&&x[i]*y0[j]==x[j]*y0[i])unknown[{i,j}]=unknown.size();
 int ncode=1;for(int i=0;i<unknown.size();i++)ncode*=3;set<ll>used;for(int t=0;t<ncode;t++){int sc=t,ord[8][8]{};int comp[8];iota(comp,comp+8,0);auto root=[&](int a){while(comp[a]!=a)a=comp[a];return a;};for(auto[ij,p]:unknown){auto[i,j]=ij;int cmp=(sc%3)-1;sc/=3;ord[i][j]=cmp;ord[j][i]=-cmp;if(!cmp)comp[root(i)]=root(j);}bool less0[8][8]{};for(auto[ij,p]:unknown){auto[i,j]=ij;if(ord[i][j]<0)less0[root(i)][root(j)]=1;if(ord[i][j]>0)less0[root(j)][root(i)]=1;}
 for(int k=0;k<8;k++)for(int i=0;i<8;i++)for(int j=0;j<8;j++)less0[i][j]|=less0[i][k]&&less0[k][j];bool acyclic=true;for(int i=0;i<8;i++)acyclic&=!less0[i][i];if(!acyclic)continue;
 """+s[b:]
 s=s.replace('g0*sign0(x[i]*y[j]-x[j]*y[i])','g0*(unknown.count({i,j}) ? -ord[i][j]*x[i]*y0[j] : sign0(x[i]*y0[j]-x[j]*y0[i]))')
 s=s.replace('PASS intersecting-native','PASS independent comparison/tie contraction rank-native')
 with tempfile.TemporaryDirectory()as td:
  f=Path(td)/'a.cpp';e=Path(td)/'a';out=Path(td)/'orders.txt';f.write_text(s);subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,D/'eight_all.dat',out],check=True)
  A=set((D/'all_extensions.dat').read_text().splitlines());B=set(out.read_text().splitlines());assert len(A)==161632 and A==B, (len(A),len(B),len(A-B),len(B-A))
  print('PASS all 161632 old-chart / signed-extension keys identical in full physical weak-order and independent pairwise inequality cycle approaches, including ties; all 5487 base charts, with zero or one old triple allowed.')
if __name__=='__main__':go()
