/* Enumerate all signed decorations, arbitrary scales, of all six distinct nonzero projective quotient lines in R^3. We never equate projectively inequivalent metrics. All support-only/OM consequences agree across each class. */
#include <bits/stdc++.h>
using namespace std;int n,z,m[12],kk,ci,ng,K[100],r[64];vector<array<int,12>>G;vector<int>C;vector<vector<int>> groups;map<int,int> distN;long long raw=0,arb=0,usedN=0,num=0;int mx=0;ofstream fout;
void go(){
 raw++;for(auto&p:G){bool ok=true;for(int j=0;j<12;j++)if(m[p[j]]!=m[j]){if(m[p[j]]<m[j])return;break;}}
 int live=0,all=0,N=z;vector<int>Type;for(int i=0;i<12;i++)if(m[i])live|=1<<i;
 for(int l=0;l<kk;l++)if((live&K[l])==K[l]){all|=K[l];int sz=1;for(int j=0;j<12;j++)if(K[l]>>j&1)sz*=m[j];N+=sz;Type.push_back(K[l]);}
 arb++;if(live!=all)return;mx=max(mx,N);if(N<n)return;usedN++;
 C.clear();for(int i=0;i<z;i++)C.push_back(1<<i);int at=z;groups.assign(12,{});vector<int>gp(z,-1);for(int i=0;i<12;i++)for(int h=0;h<m[i];h++){groups[i].push_back(at++);gp.push_back(i/2);}
 for(int s:Type){auto f=[&](auto&&self,int p,int mask)->void{if(!p){C.push_back(mask);return;}int j=__builtin_ctz(p);for(int h:groups[j])self(self,p^(1<<j),mask|(1<<h));};f(f,s,0);}assert(at==11&&int(C.size())==N);
 for(int i=0;i<11;i++)for(int j=0;j<i;j++){int b=(1<<i)|(1<<j),t=0;for(int a:C)t+=(a&b)!=0;if(t<4)return;}num++;distN[N]++;
 fout<<ci<<" "<<z<<" ";for(int j:m)fout<<char('a'+j);fout<<" "<<N;for(int a:C)fout<<" "<<a;fout<<"\n";
}
void gen(int g,int left){if(!g){if(!left)go();return;}for(int t=1;t<=left-g+1;t++)for(int p=0;p<=t;p++){m[(g-1)*2]=p;m[(g-1)*2+1]=t-p;gen(g-1,left-t);}}
int main(int argc,char**argv){n=atoi(argv[1]);fout.open(argv[2]);int cnt;cin>>cnt;while(cnt--){cin>>ci>>kk>>ng;for(int i=0;i<kk;i++)cin>>K[i];for(int&i:r)cin>>i;G.assign(ng,{});for(auto&p:G)for(int&i:p)cin>>i;num=raw=arb=usedN=0;mx=0;distN.clear();for(z=0;z<=1;z++)gen(6,11-z);cout<<"class "<<ci<<" signed assignments "<<raw<<" orbital "<<arb<<" all-slots-max "<<mx<<" eligible "<<num<<" by-size ";for(auto [n,q]:distN)cout<<n<<":"<<q<<",";cout<<endl;}}
