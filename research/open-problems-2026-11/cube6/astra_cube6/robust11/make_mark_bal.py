from pathlib import Path
s=Path('mod3_bal.cpp').read_text()
i=s.index('struct Cnt');s=s[:i]+r'''
// Stream the non311 genuine typed multisets canonical under mark stabilizer itself, keeping rows sorted within type.
// If any sorted prefix is not canonical, its image extends to a strictly smaller sorted full set. Thus prefix tests lose no canonical solution.
template<class CB>void streamMarked(const II&ty,const O&q,CB leaf){
 if(ty.empty()){leaf(II{});return;}vector<int>G;for(int g=0;g<(int)pg.size();g++){auto&p=pg[g];if(p[q.s]==q.s&&((p[q.x]==q.x&&p[q.y]==q.y)||(p[q.x]==q.y&&p[q.y]==q.x)))G.push_back(g);}assert(!G.empty());
 int top=ty[0];array<int,140>mn;array<II,140>to;for(int j=0;j<(int)cm[top].size();j++){int a=255;for(int g:G)a=min(a,(int)cp[g][top][j]);mn[j]=a;for(int g:G)if(cp[g][top][j]==a)to[j].push_back(g);}
 II z,im;auto canonpref=[&](){int lo=z[0]&255;for(int c:z){if((c>>8)!=top)break;if(mn[c&255]<lo)return false;}for(int c:z){if((c>>8)!=top)break;if(mn[c&255]!=lo)continue;for(int g:to[c&255]){im.clear();for(int k:z)im.push_back((k&~255)|cp[g][k>>8][k&255]);sort(im.begin(),im.end());if(im<z)return false;}}return true;};
 auto rec=[&](auto&&self,int i)->void{if(i==(int)ty.size()){leaf(z);return;}int t=ty[i],j0=i&&ty[i-1]==t?z.back()&255:0;for(int j=j0;j<(int)cm[t].size();j++){z.push_back((t<<8)|j);if(canonpref())self(self,i+1);z.pop_back();}};rec(rec,0);}
''' +s[i:]
s=s.replace('auto&high=tems(t);set<De>dd;for(auto&p:pg){int a=p[q.x],b=p[q.y];if(a>b)swap(a,b);dd.insert({a,b,p[q.s]});}', 'set<De>dd;dd.insert({q.x,q.y,q.s});')
s=s.replace('<<high.size()<<" free 311 "', '<<"mark-fixed stream"<<" free 311 "')
s=s.replace('for(auto&h:high){if(solved)break;ct.hs++;','auto eachH=[&](const II&h){if(solved)return;ct.hs++;')
s=s.replace('vector<int>st;canon(h,&st);','vector<int>st={0};')
s=s.replace('if(solved)return ct;}}}}}return ct;}','if(solved)return;}}}}};streamMarked(t,q,eachH);return ct;}')
assert 'return ct;}}}}}'not in s and 'auto&h:high'not in s
s=s.replace('setup();Lw::init();initMaps();','setup();Lw::init();initMaps();for(int k=0;k<7;k++)for(auto&v:cm[k]){V neg{};for(int s:v.on)neg[s]=-1;auto a=code(neg);assert(a.x==v.ghost.x&&a.y==v.ghost.y);v.ghost=a;}')
s=s.replace('COMPLETE mod3 degree join','COMPLETE native fixed-mark orbit join')
Path('mod3_mark_bal.cpp').write_text(s)
