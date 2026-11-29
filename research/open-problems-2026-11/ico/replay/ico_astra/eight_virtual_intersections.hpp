// For this quotient plane arrangement, take projective intersections of two rich lines that share no physical direction.
// Every three-slot positive circuit's nonzero local covector is proportional to the normal of its true carrier plane.
// In the exactly-ten-short case ALL short assignments genuinely fail. A physical coloop in K at the unseen intersection forces a zero local covector when its rich plane is known not to contain that intersection.
vector<pair<M,M>> virtualPairs;long long virtFail=0,virtDel=0;
void virtualInit(){virtualPairs.clear();virtFail=virtDel=0;if(sz(shortmask)!=10)return;int z0=0;set<int>rich;for(int s=0;s<N;s++){int n=sz(c[s]);if(n==1)z0|=c[s];if(n==3)rich.insert(carrier[s]);}set<pair<M,M>>U;for(int a:rich)for(int b:rich)if(a<b&&!(a&b&~z0)){M on=0,off=0;for(int s=0;s<N;s++)if(sz(c[s])==3){int h=carrier[s];if(h==a||h==b)on|=bit(s);else if(h&(a|b)&~z0)off|=bit(s);}if(off)U.insert({on,off});}virtualPairs.assign(U.begin(),U.end());}
bool virtualCheck(M used){if(virtualPairs.empty()||sz(used)<3)return true;constexpr UM tot=(1u<<30)-1;UM unassigned=tot;for(int j=0;j<30;j++)if(chosen[j]>=0)unassigned^=1u<<j;
 bool ch;do{ch=false;for(auto[on,off]:virtualPairs){UM poss=0;for(M a=shortmask&used&~on;a;a&=a-1){int s=__builtin_ctzll(a);assert(srcImage[s]>=0);poss|=1u<<srcImage[s];}UM can=0;for(M a=shortmask&unused&~(on|used);a;a&=a-1)can|=allowed[__builtin_ctzll(a)];poss|=can&unassigned;UM bad=poss^JSallowed(poss);if(!bad)continue;
 for(M a=off&used;a;a&=a-1)if(bad>>srcImage[__builtin_ctzll(a)]&1){virtFail++;return false;}
 for(M a=off&unused&~used;a;a&=a-1){int s=__builtin_ctzll(a);if(allowed[s]&bad&unassigned){virtDel+=__builtin_popcount(allowed[s]&bad&unassigned);allowed[s]&=~M(bad&unassigned);ch=true;}}}}while(ch);return true;}
