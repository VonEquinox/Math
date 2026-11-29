// Exact radius-at-most-two unit-plane exchanges from the two-cycle D=3 witness.
// This search does not enumerate all optimal covers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>

using Mask=uint64_t;
using Plane=std::array<int,7>;
std::vector<Plane> coeff;
std::vector<Mask> masks;
std::vector<int> witness;
Plane p{};
void gen(int a,int left){
    if(a<6){ for(int v=0;v<=left;++v){p[a]=1-v;gen(a+1,left-v);} return; }
    p[6]=1-left;
    Mask mask=0;
    for(int s=1;s<64;++s){
        int sum=0; for(int j=0;j<6;++j)if(s>>j&1)sum+=p[j];
        if(sum==1)mask|=Mask(1)<<(s-1);
    }
    coeff.push_back(p);masks.push_back(mask);
}
void add(Plane a){
    auto t=std::find(coeff.begin(),coeff.end(),a);
    assert(t!=coeff.end());
    witness.push_back(t-coeff.begin());
}
int pc(Mask s){return __builtin_popcountll(s);}
int main(){
    gen(0,5);
    assert(coeff.size()==462);
    for(int i=0;i<7;++i)for(int j=i+1;j<7;++j){
        if(i==0&&j==1)continue;
        Plane a{};a[i]=a[j]=1;add(a);
    }
    for(int i=0;i<7;++i){
        int j=i==0?1:i==1?0:i==6?2:i+1;
        Plane a; a.fill(1);a[i]=0;a[j]=-3;add(a);
    }
    assert(witness.size()==27);
    std::array<int,63> count{};
    for(int t:witness)for(int s=0;s<63;++s)count[s]+=masks[t]>>s&1;
    assert(std::count(count.begin(),count.end(),10)==3);
    std::array<int,4> opt{};
    for(int i=0;i<27;++i)for(int j=i+1;j<27;++j){
        std::array<Mask,5> A{};int base=0;
        for(int s=0;s<63;++s){
            int v=count[s]-(masks[witness[i]]>>s&1)-(masks[witness[j]]>>s&1);
            int need=std::max(0,11-v);base+=need;
            for(int k=1;k<=need;++k)A[k]|=Mask(1)<<s;
        }
        for(int x=0;x<462;++x)for(int y=x;y<462;++y){
            Mask U=masks[x]|masks[y], I=masks[x]&masks[y];
            int total=base-pc(A[1]&U)-pc(A[2]&I);
            assert(total>=3);
            if(total==3){
                int v3=pc(A[3]&~U)+pc(A[4]&(U&~I));
                int v2=pc(A[2]&~U)+pc(A[3]&(U&~I))+pc(A[4]&I);
                const int worst=v3?3:v2?2:1;
                if(++opt[worst]==1){
                    printf("first min with largest shortage %d: drop %d %d / insert %d %d\n",
                           worst,witness[i],witness[j],x,y);
                    for(int t:{x,y}){
                        for(auto c:coeff[t])printf("%d ",c);
                        puts("");
                    }
                }
            }
        }
    }
    printf("radius-at-most-two unit exchanges (with repeats): total Opt by largest shortage 1/2/3: %d %d %d\n",
           opt[1],opt[2],opt[3]);
}
