#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Row=array<int,5>; using M4=array<array<int,4>,4>; using Pair=array<uint64_t,2>;
int d3(int a,int b,int c,int d,int e,int f,int g,int h,int i) {
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g);
}
int d4(const M4&x) {
    const auto &a=x[0],&b=x[1],&c=x[2],&d=x[3];
    return a[0]*d3(b[1],b[2],b[3],c[1],c[2],c[3],d[1],d[2],d[3])
        - a[1]*d3(b[0],b[2],b[3],c[0],c[2],c[3],d[0],d[2],d[3])
        + a[2]*d3(b[0],b[1],b[3],c[0],c[1],c[3],d[0],d[1],d[3])
        - a[3]*d3(b[0],b[1],b[2],c[0],c[1],c[2],d[0],d[1],d[2]);
}
int main() {
    int n;assert(cin>>n);assert(n==6);
    set<Pair> out;
    for (int t=0;t<n;t++) {
        array<Row,128> A{};
        set<Row> lines;
        for(auto &r:A) {
            for(auto &u:r){assert(cin>>u);assert(-1<=u&&u<=1);}
            for(int k=0;k<4;k++)if(r[k]) {
                auto rr=r;
                if(r[k]<0)for(auto &v:rr)v=-v;
                lines.insert(rr);
                break;
            }
        }
        vector<Row> R(lines.begin(), lines.end());int s=R.size();
        set<Row> P;
        for(int i=0;i<s;i++)for(int j=i+1;j<s;j++)for(int k=j+1;k<s;k++)for(int l=k+1;l<s;l++) {
            array<Row,4> v={R[i],R[j],R[k],R[l]};M4 Q{};
            for(int a=0;a<4;a++)for(int b=0;b<4;b++)Q[a][b]=v[a][b];
            int den=d4(Q);
            if(!den)continue;
            assert(-16<=den&&den<=16);
            Row r{};r[4]=den;int g=abs(den);
            for(int b=0;b<4;b++) {
                for(int a=0;a<4;a++)Q[a][b]=v[a][4];
                r[b]=d4(Q);assert(-16<=r[b]&&r[b]<=16);g=gcd(g,abs(r[b]));
                for(int a=0;a<4;a++)Q[a][b]=v[a][b];
            }
            if(den<0)g=-g;
            for(auto &u:r)u/=g;
            P.insert(r);
        }
        for(auto&r:P) {
            Pair z{};
            for(int j=1;j<128;j++) {
                const auto &a=A[j];int s=0;
                for(int i=0;i<4;i++)s+=r[i]*a[i];
                if(s==a[4]*r[4])z[j>>6]|=uint64_t{1}<<(j&63);
            }
            out.insert(z);
        }
    }
    assert(cin);
    for (auto h:out)cout<<h[0]<<' '<<h[1]<<'\n';
}
