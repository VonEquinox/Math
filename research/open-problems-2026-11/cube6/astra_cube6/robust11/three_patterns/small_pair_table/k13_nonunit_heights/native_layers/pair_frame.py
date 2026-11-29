"""Fast arbitrary-P hash buckets; with third arg 'FRAMES', each outer case reads a small text file of tentative nonhigh, noncut pair masks and jointly solves all other physical rows. Frame lists are search-only, not an outer infeasibility proof."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'native_pairs_general.cpp').read_text()
s=s.replace('vector<PS>PX;PS const*cur;','vector<PS>PX;vector<int>pxb[32768],oslot,pslot;PS const*cur;')
s=s.replace('assert(PX.size()==C);','''assert(PX.size()==C);oslot.clear();pslot.clear();for(int i=0;i<32768;i++){pxb[i].clear();if(!groups[i].empty())oslot.push_back(i);}for(int i=0;i<PX.size();i++)pxb[PX[i].syn].push_back(i);for(int i=0;i<32768;i++)if(!pxb[i].empty())pslot.push_back(i);''')
a=s.index('for(auto const&p:PX){if(q>=0');b=s.index('\nvector<int>seqt;',a)
s=s[:a]+'''int shift=key^(q<0?0:sw[q]);bool pick=oslot.size()<pslot.size();auto const&slots=pick?oslot:pslot;for(int c:slots){int os=pick?c:c^shift,ps=pick?c^shift:c;if(groups[os].empty()||pxb[ps].empty())continue;for(int j:pxb[ps]){auto const&p=PX[j];if(q>=0&&p.x[q])continue;cur=&p;for(auto const&o:groups[os]){og0++;orientTokens(0,o,-2,0);if(got)return;}}}}}'''+s[b:]
a=s.index('if(ac==3){ordTok.clear();');b=s.index('else {vector<int> G;',a)
s=s[:a]+'''if(ac==3){ordTok.clear();if(string(av[2])=="FRAMES"){string path;in>>path;ifstream f(path);int j;while(f>>j){assert(j>=0&&j<462);ordTok.push_back(tkid.at(j));for(int l=1;l<seqt.size();l++){f>>j;assert(f&&j>=0&&j<462);ordTok.push_back(tkid.at(j));}vector<int> t=seqt,u;for(int id:ordTok){assert(id>=0);u.push_back(tokens.at(id).ty);}sort(t.begin(),t.end());sort(u.begin(),u.end());assert(t==u);tokenframe();ordTok.clear();if(got)break;}}else{ifstream f(av[2]);int j;while(f>>j)ordTok.push_back(tkid.at(j));assert(ordTok.size()==seqt.size());tokenframe();ordTok.clear();}}'''+s[b:]
(p/'native_pairframes.cpp').write_text(s)
