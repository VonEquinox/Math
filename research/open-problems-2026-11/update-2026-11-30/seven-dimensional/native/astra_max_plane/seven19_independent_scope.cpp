/* Raw labelled DFS for 8 vertices, girth at least five; exact S8 orbit accounting. */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using U=uint32_t;
array<pair<int,int>,28>E;
int idx[8][8]{},a[8]{};
array<vector<U>,9> V;
vector<array<U,28>> P;
void dfs(int j,int p,U g) {
    if(p>=3)V[p].push_back(g);
    if(p==8)return;
    for(int k=j;k<28;k++) {
        auto [u,v]=E[k];if(a[u]&a[v])continue;
        bool cyc4=false;
        for(int w=0;w<8;w++)if((a[u]>>w&1)&&(a[w]&a[v])){cyc4=true;break;}
        if(cyc4)continue;
        a[u]|=1<<v;a[v]|=1<<u;
        dfs(k+1,p+1,g|(U{1}<<k));
        a[u]^=1<<v;a[v]^=1<<u;
    }
}
set<U> orb(U g) {
    set<U>D;
    vector<int>w;
    for(int j=0;j<28;j++)if(g>>j&1)w.push_back(j);
    for(auto &p:P){U r=0;for(int j:w)r|=p[j];D.insert(r);}
    return D;
}
int main(int argc,char**argv) {
    assert(argc==2||argc==3);
    int k=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++) {
        E[k]={i,j};idx[i][j]=idx[j][i]=k;k++;
    }
    array<int,8> z{0,1,2,3,4,5,6,7};
    do {array<U,28> p;for(int j=0;j<28;j++) {
        auto [u,v]=E[j];p[j]=U{1}<<idx[z[u]][z[v]];
    }P.push_back(p);}while(next_permutation(z.begin(),z.end()));
    assert(P.size()==40320);
    dfs(0,0,0);
    array<set<U>,9> R;
    for(int p=3;p<=8;p++){R[p]=set<U>(V[p].begin(),V[p].end());assert(R[p].size()==V[p].size());}
    ifstream f(argv[1]);U g;int p,d;array<int,9> given{};
    while(f>>g>>p>>d) {
        assert(p>=5&&p<=8&&p==__builtin_popcount(g));
        for(U h:orb(g))assert(R[p].erase(h)==1);
        given[p]++;
    }
    assert(f.eof());
    array<set<U>,9> old;
    if(argc==3) {
        ifstream fi(argv[2]);
        while(fi>>g>>p>>d)if(p>=3&&p<=8)old[p].insert(g);
        assert(fi.eof());
    }
    for(int q=3;q<=8;q++) {
        int n=0;
        while(!R[q].empty()) {
            U h=*R[q].begin();n++;
            auto O=orb(h);
            for(U u:O)assert(R[q].erase(u)==1);
            if(q>=5) {
                array<int,8>deg{};for(int j=0;j<28;j++)if(h>>j&1){auto [u,v]=E[j];deg[u]++;deg[v]++;}
                cout<<"not in snapshot "<<q<<' '<<h<<" degree "<<*max_element(deg.begin(),deg.end());
                for(U u:O)if(old[q].count(u))cout<<" old "<<u;
                cout<<'\n';
            }
        }
        cout<<"p "<<q<<" labelled "<<V[q].size()<<" all orbits "<<given[q]+n<<" inside old atlas "<<given[q]<<" outside "<<n<<'\n';
    }
}
