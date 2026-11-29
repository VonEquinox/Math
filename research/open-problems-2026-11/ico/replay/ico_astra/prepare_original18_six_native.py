"""Nineteen-contact proof method extended to the N=18, six direct natives equality problem with all induced physical C(s) cuts in both enumerators. At present census only, do not infer infeasibility from partial labels."""
from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent;src=h/'original18_many_native';d=h/'original18_six_native';d.mkdir(exist_ok=True)
extra="""bool profile(const V& rows,int ncol){
 int n=rows.size();const int C[13]={0,0,1,2,4,6,9,12,16,18,20,22,24};
 for(int a=1;a<(1<<n);a++){int p=__builtin_popcount(a),deg[10]{};for(int i=0;i<n;i++)if(a>>i&1)for(int j=0;j<ncol;j++)deg[j]+=(rows[i]>>j)&1;sort(deg,deg+ncol,greater<int>());int e=0;for(int j=0;j<ncol;j++){e+=deg[j];if(e>C[p+j+1])return false;}}return true;}
"""
s=(src/'patterns.cpp').read_text().replace('bool weak(',extra+'\nbool weak(').replace('if(!weak(rows,q)||!weak(M,p))return;','if(!weak(rows,q)||!weak(M,p)||!profile(rows,q))return;');assert '!profile(rows,q)'in s
t=(src/'reverse.cpp').read_text().replace('bool ok5(',extra+'\nbool ok5(').replace('if(ok5(r,q)&&ok5(a,p))','if(ok5(r,q)&&ok5(a,p)&&profile(a,p))');assert '&&profile(a,p)'in t
for code,sname in [(s,'patterns'),(t,'reverse')]:
 f=d/(sname+'.cpp');f.write_text(code);subprocess.run(['g++','-O3','-std=c++17',f,'-o',d/sname],check=True)
p=int(sys.argv[1])
f=d/f'graph_6_{p}.dat';subprocess.run([d/'patterns','6',str(p),f,'1'],check=True);subprocess.run([d/'reverse','6',str(p),f],check=True)
