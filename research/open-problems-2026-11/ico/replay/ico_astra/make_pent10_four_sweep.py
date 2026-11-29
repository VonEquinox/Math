from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent;O=h/'pent10_three4'
def build():
 s=(h/'pent10_five_sweep.cpp').read_text().replace('using P=array<int,5>','using P=array<int,6>').replace('int W[5][5],ftri[5][5][5], fin[5],dirs[5],cat[5]','int W[6][6],ftri[6][6][6], fin[6],dirs[4],cat[4]; int groups[32][6],ng[32],B3[33][2]').replace('if(sector>=0&&trace%8!=sector)','if(sector>=0&&trace%8!=sector)').replace('int i3[23][2],i4[23][2],p4[23][23][2][2]','int i3[33][2],i4[33][2],p4[33][33][2][2]').replace('trival[5][5][5]','trival[6][6][6]')
 a=s.index('checked++;for(');b=s.index(' for(int i=0;i<10;i++)for(int j=i+1;j<10;j++){int a=0,b=0;',a)
 s=s[:a]+'''checked++;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=j+1;k<4;k++)assignB(i,j,k,0);
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)assignB(i+4,j+4,k+4,ftri[i][j][k]);
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=0;k<6;k++)assignB(i,j,k+4,1);
 for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)for(int k=0;k<4;k++)assignB(k,i+4,j+4,one(cat[k],i,j));
 int s[10];for(int i=0;i<4;i++)s[i]=dirs[i];for(int i=0;i<6;i++)s[i+4]=fin[i];'''+s[b:]
 a=s.index('void choose(');b=s.index('void inspect()',a)
 s=s[:a]+'''void choose(int l,int lo,int h,int n,int nrich){if(l==4){placed++;if(h==6&&n==35&&nrich>=2)emit(h,n);return;}int u=dirs[l]>0;for(int a=lo;a<=2*ei&&(!l?a<=1:true);a++){if(!l&&(a!=1||!B3[a][u]))continue;int ch=i3[a][u];if(h+ch>6)continue;int cn=i4[a][u]+ch;for(int j=0;j<l;j++)cn+=p4[cat[j]][a][dirs[j]>0][u];cat[l]=a;choose(l+1,a+(a%2),h+ch,n+cn,nrich+B3[a][u]);}}
 '''+s[b:]
 a=s.index('void inspect()');b=s.index('long long invalid=',a);V=s[a:b].replace('m<32','m<64').replace('pc(m)==2||pc(m)==3','pc(m)>=2&&pc(m)<=4').replace('<5','<6').replace('if(h>2)continue','if(h>4)continue')
 V=V[:V.index(' // Five positive')]+''' for(int a=0;a<=K;a++)for(int u=0;u<2;u++){int nr=0;if(a%2){int k0=(a-1)/2;for(int g=0;g<ng[k0];g++){int z=groups[k0][g];if(pc(z)!=3)continue;int i=__builtin_ctz(z),j=__builtin_ctz(z&(z-1)),k=31-__builtin_clz(z);int q=(fin[i]==fin[k]&&fin[i]!=fin[j]);for(int x=0;x<6;x++)if(z>>x&1)for(int y=x+1;y<6;y++)if(z>>y&1)q+=(2*u-1)==fin[x]&&fin[x]==-fin[y];nr+=q==2;}}B3[a][u]=nr;}
 for(int w=1;w<16;w+=2){int hn=0;for(int i=0;i<4;i++)dirs[i]=w>>i&1?1:-1;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)for(int k=j+1;k<4;k++)hn+=dirs[i]==dirs[k]&&dirs[i]!=dirs[j];if(hn!=2)continue;choose(0,1,2+h,2+n,0);}}}
 '''
 s=s[:a]+V+s[b:];a=s.index('void sweep(');b=s.index('int main(',a)
 v=s[a:b].replace('<5','<6').replace('r<4','r<5').replace('m<16','m<32').replace('j<4','j<5').replace('int l=0;l<6;','int l=0;l<6;').replace('if(!ok)continue;P b=a;','if(!ok)continue;P b=a;ng[k]=0;')
 v=v.replace('for(int t=l;t<=r;t++)for(int z=t+1;','int mk=0;for(int t=l;t<=r;t++)mk|=1<<a[t];if(r>l)groups[k][ng[k]++]=mk;for(int t=l;t<=r;t++)for(int z=t+1;')
 v=v.replace('sweep(b,k+1);','int blocks3=0;for(int j=0;j<ng[k];j++)blocks3+=pc(groups[k][j])==3;if(k||blocks3)sweep(b,k+1);')
 v=v.replace('ei=k;','ei=k;{int b3=0;for(int t=0;t<k;t++)for(int u=0;u<ng[t];u++)b3+=pc(groups[t][u])==3;if(b3<2)return;}')
 s=s[:a]+v+s[b:];a=s.index('int maxcnt=0,nmax=0;');b=s.index('cout<<"PASS weak-sweep',a);s=s[:a]+"sweep({0,1,2,3,4,5},0);"+s[b:]
 p=O/'four_infty_sweep.cpp';p.write_text(s);subprocess.run(['g++','-O1','-std=c++17',p,'-o','/tmp/ico_punc9/sw4'],check=True)
if __name__=='__main__':build()
