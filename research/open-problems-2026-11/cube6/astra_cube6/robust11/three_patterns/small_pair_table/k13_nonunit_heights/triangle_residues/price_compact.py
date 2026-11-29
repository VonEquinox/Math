from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'triangle_prices.cpp').read_text();s=s.replace('long long count[8][16]{}, labelled[8][16]{};','long long count[8][30]{}, labelled[8][30]{}; static unsigned char bits6[597873];')
s=s.replace('cap<16','cap<29')
a=s.index('if(visited[n].count(code))return;');b=s.index('count[n][v.sum]++;',a)
s=s[:a]+r'''size_t orb=0;if(n<7){
 // Dense rank of a true normalized F3 edge colouring: first pair set to 0. For six tags 3^14 bits, not one word per orbit image.
 auto edgecode=[&](int const*P){int x=0,t=1,shift=v.w[ei[P[0]][P[1]]];for(int e=1;e<edges[n];e++){x+=t*((v.w[ei[P[E[e][0]]][P[E[e][1]]]]-shift+3)%3);t*=3;}return x;};
 if(n==5){if(visited[n].count(code))return;size_t m=visited[n].size();for(auto const &z:G[n]){U c=0;for(int j=0;j<tri[n];j++)c+=pow3[z[j]]*v.q[j];visited[n].insert(c);}orb=visited[n].size()-m;}
 else {int a[7]={0,1,2,3,4,5,6};int l=edgecode(a);if(bits6[l/8]>>(l%8)&1)return;do{int v=edgecode(a);if(!(bits6[v/8]>>(v%8)&1)){bits6[v/8]|=1<<(v%8);orb++;}}while(std::next_permutation(a,a+n));}
}else{
 // Values of all pair link histograms canonically color the seven degree positions. Sort by this invariant; within equal-color blocks exhaust all label permutations, and count exact automorphisms.
 using Sig=std::array<int,6>;std::array<Sig,7>V;int a[7]={0,1,2,3,4,5,6};for(int i=0;i<7;i++){int o=0;for(int j=0;j<7;j++)if(j!=i){int x=0,y=0;for(int z=0;z<7;z++)if(z!=i&&z!=j){int b=v.q[ti[i][j][z]];x+=b==1;y+=b==2;}V[i][o++]=x+6*y;}std::sort(V[i].begin(),V[i].end());}std::sort(a,a+7,[&](int i,int j){return V[i]!=V[j]?V[i]<V[j]:i<j;});U minc=~U(0);int num=0;
 auto all=[&](auto&&self,int st)->void{if(st==7){U c=0;for(int j=0;j<35;j++)c+=pow3[j]*v.q[ti[a[T[j][0]]][a[T[j][1]]][a[T[j][2]]]];if(c<minc){minc=c;num=1;}else if(c==minc)num++;return;}int e=st+1;while(e<7&&V[a[st]]==V[a[e]])e++;do{self(self,e);}while(std::next_permutation(a+st,a+e));};
 all(all,0);if(!visited[7].insert(minc).second)return;assert(num>0&&5040%num==0);orb=5040/num;
}assert(orb>0&&G[n].size()%orb==0);''' +s[b:]
(p/'triangle_prices_compact.cpp').write_text(s)
