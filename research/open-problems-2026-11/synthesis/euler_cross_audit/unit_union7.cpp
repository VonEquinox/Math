// Independent unit-weight hyperplane union replay in dimension 7.
// Compile: g++ -std=c++17 -O3 unit_union7.cpp -o /tmp/unit_union7
// Run: /tmp/unit_union7
// The 127 cuts are represented by nonempty subsets of [0,6].
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <map>
#include <unordered_set>
#include <algorithm>

using U = unsigned __int128;
struct Hash {
    size_t operator()(U x) const {
        auto a = uint64_t(x), b = uint64_t(x >> 64);
        uint64_t h = a ^ ((b << 23) | (b >> 41));
        h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
        h ^= h >> 27; h *= 0x94d049bb133111ebULL;
        return h ^ (h >> 31);
    }
};
int pop(U x) { return __builtin_popcountll(uint64_t(x)) +
    __builtin_popcountll(uint64_t(x >> 64)); }
int bitindex(U x) {
    return uint64_t(x) ? __builtin_ctzll(uint64_t(x)) :
      64 + __builtin_ctzll(uint64_t(x >> 64));
}
std::array<U,128> levels{};
const int gram[8] = {0,720,120,48,36,48,120,720};
std::vector<U> planes;
std::array<int,8> coeff;
void coefficients(int i, int s) {
    if (i == 7) {
        coeff[i] = s; U mask = 0;
        for (int cut = 1; cut < 128; ++cut) {
            int v = 0;
            for (int j = 0; j < 7; ++j) if (cut >> j & 1) v += coeff[j];
            if (v == __builtin_popcount(cut)-1) mask |= U(1) << cut;
        }
        planes.push_back(mask); return;
    }
    for (int j = 0; j <= s; ++j) { coeff[i] = j; coefficients(i+1,s-j); }
}
template<class F> void bits(U x, F f) {
    while (x) { f(bitindex(x)); x &= x-1; }
}
int weight(U x) {
    int w = 0; for (int k = 1; k <= 7; ++k) w += gram[k]*pop(x&levels[k]);
    return w;
}
int main() {
    std::array<std::array<U,128>,7> swap{};
    U singletons = U(1) << 127;
    for (int k=0;k<7;++k) singletons |= U(1) << (1<<k);
    for (int cut=1;cut<128;++cut) {
        levels[__builtin_popcount(cut)] |= U(1) << cut;
        for (int k=0;k<7;++k) {
            int t = cut;
            if (((t>>k) ^ (t>>(k+1))) & 1) t ^= (3<<k);
            if (t & 128) t ^= 255;
            swap[k][cut] = U(1) << t;
        }
    }
    coefficients(0,6);
    assert(planes.size()==1716);
    assert((std::unordered_set<U,Hash>(planes.begin(),planes.end()).size()==1716));
    for (auto plane : planes) assert(weight(plane)==5040);

    std::unordered_set<U,Hash> visited; visited.reserve(1000000);
    std::vector<U> reps;
    const auto enqueue = [&](U s) {
        if (!visited.insert(s).second) return;
        reps.push_back(s);
        std::vector<U> orbit{s};
        for (size_t q=0;q<orbit.size();++q) {
            U a=orbit[q];
            for (auto const& perm : swap) {
                U t=0; bits(a,[&](int k){ t|=perm[k]; });
                if (visited.insert(t).second) orbit.push_back(t);
            }
        }
    };
    enqueue(0);
    std::map<int,int> max_contained, orbits_at_weight;
    int non_singleton_max=0;
    for (size_t q=0;q<reps.size();++q) {
        U s=reps[q]; int contained=0;
        for (auto plane : planes) {
            U t=s|plane;
            if (t==s) ++contained;
            else if (weight(t)<=7200) enqueue(t);
        }
        int w=weight(s);
        max_contained[w]=std::max(max_contained[w],contained);
        ++orbits_at_weight[w];
        if ((s&singletons)!=singletons)
            non_singleton_max=std::max(non_singleton_max,contained);
    }
    int max_at_cap=0, first16=-1, first21=-1;
    for (auto [w, n] : max_contained) {
        if (n>=16 && first16==-1) first16=w;
        if (n>=21 && first21==-1) first21=w;
        max_at_cap=std::max(max_at_cap,n);
    }
    assert(first16==6984 && max_contained[6984]==20);
    assert(first21==7020 && max_contained[7020]==36);
    assert(max_at_cap==36 && non_singleton_max==15);
    assert(reps.size()==958 && visited.size()==774667);
    printf("orbit representatives %zu, labeled unions %zu\n",reps.size(),visited.size());
    printf("first >=16: %d, contains %d; first >=21: %d, contains %d\n",
           first16,max_contained[first16],first21,max_contained[first21]);
    printf("maximum at or below 7200: %d; maximum without some singleton: %d\n",
           max_at_cap,non_singleton_max);
}
