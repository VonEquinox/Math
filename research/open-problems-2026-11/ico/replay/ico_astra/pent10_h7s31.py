"""A complete source-stratum strategy for the remaining h7,N31. Every positive-carrier profile has either a positive five-line, or at least two positive four-lines. For the latter, move one to infinity. If the other meets it at a native point, its three finite points cause a 3-block at the FIRST chosen native infinity direction; if they are natively disjoint, its four points cause a 4-block which may be placed first in the finite sweep without constraining the four native infinity directions to be near it. This is source enumeration, not yet a width-ten contradiction."""
from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent;D=h/'pent10_h7n31';O=Path('/tmp/ico_punc9')
def build(typ):
 if typ=='s5':
  s=(h/'pent10_five_sweep.cpp').read_text().replace('if(h>2)continue','if(h>7)continue').replace('h==6&&n>=36||h==7&&n>=34','h==7&&n==31')
  old='for(int j=0;j<5;j++)dirs[j]=1-2*(j%2);choose(0,0,5+h,5+n);'
  new='''for(int mask=1;mask<32;mask+=2){int hi=0;for(int i=0;i<5;i++)dirs[i]=mask>>i&1?1:-1;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++)hi+=dirs[i]==dirs[k]&&dirs[i]!=dirs[j];if(hi<=0||hi+h>7)continue;makeReach(5,K);choose(0,0,hi+h,hi+n);}'''
  assert old in s;s=s.replace(old,new)
 else:
  s=(h/'pent10_three4/four_infty_sweep.cpp').read_text().replace('if(h>4)continue','if(h>7)continue').replace('h==6&&n==35&&nrich>=2','h==7&&n==31&&nrich>=1').replace('if(h+ch>6)','if(h+ch>7)')
  s=s.replace('if(hn!=2)continue;choose(0,1,2+h,2+n,0);','if(hn<1||h+hn>7)continue;makeReach(4,K);choose(0,'+('1'if typ=='flag'else '0')+',hn+h,hn+n,0);')
  s=s.replace('nr+=q==2','nr+=q>=1')
  s=s.replace('if(b3<2)return;','if(!b3)return;'if typ=='flag'else'if(false)return;')
  if typ=='flag':s=s.replace('if(!l&&(a!=1||!B3[a][u]))continue;','if(!l&&(a!=1||!B3[a][u]))continue;')
  if typ=='free':
   s=s.replace('if(k||blocks3)sweep','int four=0;for(int j=0;j<ng[k];j++)four+=pc(groups[k][j])==4;if(k||four)sweep')
   s=s.replace('&&(!l?a<=1:true)','').replace('if(!l&&(a!=1||!B3[a][u]))continue;','if(a==1)continue;') # chosen infinity not at the finite four-line orientation: otherwise this carrier would have five actual marks.
   # first event may have a four-block that is not ACTUALLY positive, but allowing it only enlarges the test. Mark another positive finite fourline is unnecessary for coverage.
   s=s.replace('h==7&&n==31&&nrich>=1','h==7&&n==31')
 pre='''int possible[7][35];void makeReach(int n,int K){for(int a=0;a<=K+1;a++)possible[n][a]=1;for(int j=n-1;j>=0;j--){possible[j][K+1]=0;for(int a=K;a>=0;a--)possible[j][a]=possible[j][a+1]|((possible[j+1][a+(a%2)]<<i3[a][dirs[j]>0])&255);}}
 '''
 s=s.replace('void choose(',pre+'void choose(').replace('{if(l=='+('5'if typ=='s5'else'4')+'){placed++;','{if(h>7||!(possible[l][lo]>>(7-h)&1))return;if(l=='+('5'if typ=='s5'else'4')+'){placed++;')
 f=D/(typ+'.cpp');f.write_text(s);subprocess.run(['g++','-O2','-std=c++17',f,'-o',O/(typ+'h7n31')],check=True)
if __name__=='__main__':build(sys.argv[1])
