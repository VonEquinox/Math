// A second source: independently iterate all adjacent ties for nine projective
// positions and each of 512 assignments of true signs. The actual
// representative (s, s*t), s=+/-1, t in [0,8], has every projective rank-two
// weak ordering; exact integer cyclic minors identify positive triple circuits.
#include <array>
#include <cassert>
#include <iostream>
#include <set>
using namespace std;int main(){int maxc[10]{},mxpair=0,raw=0;set<int>three;
 for(int ties=0;ties<256;ties++){int t[9]={};for(int i=1;i<9;i++)t[i]=t[i-1]+int((ties>>(i-1))&1);if(!t[8])continue;
 for(int z=0;z<512;z++){int a[9],x[9]{},y[9]{},p=0,q=0;for(int i=0;i<9;i++){a[i]=((z>>i)&1)?1:-1;(a[i]>0?x[t[i]]:y[t[i]])++;}int g=0;for(int i=0;i<=t[8];i++)g+=x[i]&&y[i];if(g<2)continue;
 for(int i=0;i<9;i++)for(int j=0;j<i;j++){if(t[i]==t[j]&&a[i]!=a[j])p++;for(int k=0;k<j;k++){int A=a[i]*a[j]*(t[j]-t[i]),B=a[j]*a[k]*(t[k]-t[j]),C=a[k]*a[i]*(t[i]-t[k]);if((A>0&&B>0&&C>0)||(A<0&&B<0&&C<0))q++;}}
 maxc[g]=max(maxc[g],p+q);if(p+q>=21){assert(g<=3&&p<=3);if(g==3){assert(p==3&&p+q==21&&t[8]+1==6);}mxpair=max(mxpair,p);raw++;if(p==3)three.insert(g);}}
 }
 assert(mxpair==3&&maxc[2]==24&&maxc[3]==21&&maxc[4]==18&&three==set<int>({2,3}));cout<<"PASS independently tested 256 weak axis partitions x 512 genuine signs, literal integer cross determinants. At least 2 mixed axes, >=21 positive circuits: "<<raw<<" raw parameter assignments, at most "<<mxpair<<" opposite pairs, whence >=7 of ten fixed faces calibrated. Maxima at g=2,3,4: "<<maxc[2]<<" "<<maxc[3]<<" "<<maxc[4]<<".\n";}
