from pathlib import Path
s=Path('sig_search.cpp').read_text()
s=s.replace('struct Case{','struct ExtraRow{vector<int>x;unsigned allowed;};\nstruct Case{vector<unsigned>allowed;')
s=s.replace('vector<int>&d,I lmt){','vector<int>&d,I lmt,const vector<ExtraRow>&ex){')
s=s.replace('  R=rows.size();idx.resize(n);','''  allowed.assign(rows.size(),~0u);unordered_map<int,int>idx0;for(int j=0;j<n;j++)idx0[ids[j]]=j;
  for(auto &z:ex){vector<int>vs;for(int os:z.x)if(idx0.count(os))vs.push_back(idx0[os]);unsigned a=z.allowed;
    if(!a)abort();int lo=__builtin_ctz(a),hi=31-__builtin_clz(a);add(move(vs),lo,hi);allowed.push_back(a);}
  R=rows.size();idx.resize(n);''')
s=s.replace('bool gauss(vector<int>&l,','bool gauss(vector<int>&l,')
s=s.replace('t+=rl[i]==ru[i];','t+=((rl[i]==ru[i])||(!(allowed[i]&0x55555555))||(!(allowed[i]&0xaaaaaaaa)));')
s=s.replace('if(rl[i]==ru[i]){','if(rl[i]==ru[i]||(!(allowed[i]&0x55555555))||(!(allowed[i]&0xaaaaaaaa))){')
s=s.replace('vector<U> b(w);int r=rl[i];','vector<U> b(w);int r=(rl[i]==ru[i]?rl[i]:(!(allowed[i]&0x55555555)));')
s=s.replace('if(dl>du)return;ch|=', 'while(dl<=du&&!(allowed[i]>>dl&1u))dl++;while(du>=dl&&!(allowed[i]>>du&1u))du--;if(dl>du)return;ch|=')
s=s.replace('if(v<l[i]||v>u[i]){integral=false;break;}', 'if(v<l[i]||v>u[i]||!(allowed[i]>>v&1u)){integral=false;break;}')
s=s.replace('if(ir>=0&&(depth<3||br>.42))','if(ir>=0&&(depth<3||br>.42))') # allow targeting forbidden integer for sparse rows
s=s.replace('  if(ir>=0&&(depth<3||br>.42)){','''  for(int i=T;i<R;i++)if(allowed[i]!=~0u&&l[i]<u[i]){
   double v=0;for(int j:rows[i])v+=x[j];int t=(int)round(v);if(t<l[i]||t>u[i]||(allowed[i]>>t&1)||abs(v-t)>.2)continue;
   ir=i;split=t;br=10;break;
  }
  if(ir>=0&&(depth<3||br>.42)){''')
s=s.replace('ifstream f(input);int g,o,ng,tot=0','''ifstream ext(av[6]);ifstream f(input);int g,o,ng,tot=0''')
s=s.replace(' Case c(group,want,d[g],cap);',''' int eg,eo,nr;assert(ext>>eg>>eo>>nr);assert(eg==g&&eo==o);if(nr<0){cout<<g<<" opt "<<o<<" nodes 0 gf 0 closed 1 yes 0"<<endl;tot++;continue;}vector<ExtraRow>ex;
 for(int j=0;j<nr;j++){int n;unsigned w;ext>>w>>n;ExtraRow r;r.allowed=w;r.x.resize(n);for(int&v:r.x)ext>>v;ex.push_back(move(r));}
 Case c(group,want,d[g],cap,ex);''')
Path('sig_search_cut.cpp').write_text(s)
