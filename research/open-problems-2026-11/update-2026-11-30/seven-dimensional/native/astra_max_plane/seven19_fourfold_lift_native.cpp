#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
using namespace std;
using Pair=array<uint64_t,2>;
int main() {
    array<int,8>B{};for(auto&x:B){assert(cin>>x);assert(0<=x&&x<4);}
    int n;assert(cin>>n&&n==5235);set<Pair> R;
    for(int k=0;k<n;k++) {
        int d;array<int,8>a{};assert(cin>>d&&d>0);for(int &x:a){assert(cin>>x);}
        // Full distinct permutations of every ambient maximal coefficient orbit.
        sort(a.begin(),a.end());
        do {
            array<int,4> c{};
            for(int j=0;j<8;j++)c[B[j]]+=a[j];
            sort(c.begin(),c.end());
            if(c!=array<int,4>{0,0,d,d})continue;
            int S[128]{};Pair H{};
            for(int j=1;j<128;j++){
                S[j]=S[j&(j-1)]+a[__builtin_ctz((unsigned)j)];
                if(S[j]==d)H[j>>6]|=uint64_t{1}<<(j&63);
            }
            R.insert(H);
        }while(next_permutation(a.begin(),a.end()));
    }
    for(auto H:R)cout<<H[0]<<' '<<H[1]<<'\n';
}
