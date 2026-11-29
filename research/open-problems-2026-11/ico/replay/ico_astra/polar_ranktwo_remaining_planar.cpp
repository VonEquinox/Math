// Enumerate all signed transverse projective charts and all scalar orders/ties within each mixed class. Positive elementary circuits, not numerical fitting. For l=0,1,2 assumed true common-line slots, outputs necessary families, NOT full realizations.
#include <bits/stdc++.h>
using namespace std;
using ar=array<int,2>;
int L,pc,mc,zc,dl[7][7][3][3];
int count_under(int a,int b,int p,int m){
 if(!a||!b)return 0;vector<ar>g;int best=0;
 function<void(int,int)> f=[&](int A,int B){if(!A&&!B){
 int w=0,pb=0,mb=0;
 for(auto [x,y]:g){
 // equal positive/negative slopes means a zero true pair; otherwise include one actual L slot of opposite sign; or two same-side external slopes strictly straddling one opposite.
 w+=x*y+p*(pb*y)+m*(mb*x)+y*pb*(a-pb-x)+x*mb*(b-mb-y);
 pb+=x;mb+=y;
 }best=max(best,w);return;
 }for(int x=0;x<=A;x++)for(int y=0;y<=B;y++)if(x+y){g.push_back({x,y});f(A-x,B-y);g.pop_back();}};
 f(a,b);return best;
}
int main(){
 for(int a=0;a<=6;a++)for(int b=0;a+b<=6;b++)for(int p=0;p<=2;p++)for(int m=0;p+m<=2;m++)dl[a][b][p][m]=count_under(a,b,p,m);
 for(L=0;L<=2;L++){
 map<array<int,4>,long long>H;map<array<int,3>,int>lo,hi;map<array<int,2>,int>maxT;vector<ar>cy;long long charts=0,ad=0;
 function<void(int,int,int,int,int,int,int)> w=[&](int n,int a0,int b0,int ab0,int ba0,int pairs,int tris){
 if(!n){charts++;int g=0;for(auto [a,b]:cy)g+=a*b>0;
 int nt=L+pairs+tris;if(nt<19||g<2)return;
 int best=0,lb=20;
 for(int p=0;p<=L;p++)for(int m=0;p+m<=L;m++){
 auto z=L-p-m;int exc=(z||p*m)?1:0;
 vector<int>co;for(auto [a,b]:cy)if(a&&b)co.push_back(dl[a][b][p][m]);
 int total=accumulate(co.begin(),co.end(),exc);int ma=*max_element(co.begin(),co.end());
 // At all nonzero residual blocks each mixed direction must have at least TWO physical marked blocks outside that direction (no singleton stress).
 if(total-ma<2)total-=ma; // that direction cannot be used; all other capacities still overestimate.
 best=max(best,min(total,12));
 }
 if(best<4)return;
 ad++;array<int,4> idx={L,(int)cy.size(),g,pairs};H[idx]++;
 array<int,3> id={L,(int)cy.size(),g};if(!lo.count(id))lo[id]=100;lo[id]=min(lo[id],nt);hi[id]=max(hi[id],nt);
 array<int,2> it={g,pairs};maxT[it]=max(maxT[it],nt);
 return;
 }
 for(int t=1;t<=min(n,6-L);t++)for(int a=0;a<=t;a++){int b=t-a;cy.push_back({a,b});w(n-t,a+a0,b+b0,ab0+a0*b,ba0+b0*a,pairs+a*b,tris+ab0*a+ba0*b);cy.pop_back();}
 };w(11-L,0,0,0,0,0,0);cout<<"true-L "<<L<<" raw signed weak-circle charts "<<charts<<" admitted threshold19 and 4 marked upper "<<ad<<"\n";
 for(auto [k,lo0]:lo)cout<<"l,m,g count:"<<k[0]<<","<<k[1]<<","<<k[2]<<" T range "<<lo0<<"-"<<hi[k]<<"\n";
 for(auto [k,count]:H)cout<<"detail "<<k[0]<<" "<<k[1]<<" "<<k[2]<<" "<<k[3]<<" "<<count<<"\n";
 for(auto [u,n]:maxT)cout<<"MIX "<<L<<" "<<u[0]<<" "<<u[1]<<" "<<n<<"\n";
 }}
