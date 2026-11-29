from pathlib import Path
r=Path(__file__).resolve().parent;s=(r.parent/'label_shadow_look.cpp').read_text();a=s.index(' int p[7]{}');b=s.index('\n shP[0]-=empP;',a)
body=s[a:b].replace('continue;', 'return false;')
helper='''// Extend a single possible future label and exactly project all cell transfers, without choosing it.
struct Transfer {array<signed char,38> x;};
bool projection(int dep,int i,const S&v,Transfer&ret){int one=1<<i;bool fail=false;'''+body+'''
 int m=0;ret.x[m++]=empP;for(int g=0;g<dep;g++)ret.x[m++]=p[Rlist[g]];
 ret.x[m++]=empT;for(int g=0;g<dep;g++)ret.x[m++]=t[Rlist[g]];
 for(int g=0;g<dep;g++)for(int h=0;h<g;h++)ret.x[m++]=tr[(1<<Rlist[g])|(1<<Rlist[h])];
 return true;}
long long gcalls,ghall,gempty,gsum,gprunes;bool joint(int dep,int R){
 if(dep>=7)return true;gcalls++;int want[38]{},sumlo[38]{},sumhi[38]{},lo[7][38]{},hi[7][38]{};int d=0;
 want[d++]=2*shP[0];for(int g=0;g<dep;g++)want[d++]=shP[1<<Rlist[g]];want[d++]=3*shC[0];for(int g=0;g<dep;g++)want[d++]=2*shC[1<<Rlist[g]];for(int g=0;g<dep;g++)for(int h=0;h<g;h++)want[d++]=shC[(1<<Rlist[g])|(1<<Rlist[h])];assert(d<=38);
 int U=127^R;int allow[14][6]{};int lv=7-dep;
 // Keep transfers parallel to domain vectors; filtering here is sound separately for every candidate, because no lexicographic restriction on future labels is used.
 static array<array<vector<Transfer>,7>,8> mem;for(int i=0;i<7;i++)if(U>>i&1){auto&dom=act[dep][i];auto&t=mem[dep][i];t.clear();fill(lo[i],lo[i]+d,127);int n=0;
  for(const S*st:dom){Transfer w;if(!projection(dep,i,*st,w))continue;dom[n++]=st;t.push_back(w);for(int k=0;k<d;k++){lo[i][k]=min(lo[i][k],(int)w.x[k]);hi[i][k]=max(hi[i][k],(int)w.x[k]);}}
  dom.resize(n);if(!n){gempty++;return false;}for(int j=0;j<d;j++)sumlo[j]+=lo[i][j],sumhi[j]+=hi[i][j];}
 for(int j=0;j<d;j++)if(sumlo[j]>want[j]||sumhi[j]<want[j]){gsum++;return false;}
 for(int i=0;i<7;i++)if(U>>i&1){auto&dom=act[dep][i];auto&t=mem[dep][i];int n=0,can[6]{};for(int h=0;h<(int)dom.size();h++){auto&w=t[h];bool ok=true;
  for(int k=0;k<d;k++)if(sumlo[k]-lo[i][k]+w.x[k]>want[k]||sumhi[k]-hi[i][k]+w.x[k]<want[k]){ok=false;break;}
  if(ok){auto st=dom[h];dom[n++]=st;for(int a=0;a<6;a++)can[a]|=st->m[a];}else gprunes++;}
  dom.resize(n);if(!n){gempty++;return false;}for(int a=0;a<6;a++)for(int b=can[a];b;b&=b-1)allow[__builtin_ctz((unsigned)b)][a]|=1<<i;}
 // Hall for each real column's remaining coefficient multiplicities, using the true label states surviving all previous necessities.
 for(int col=0;col<N;col++){int select[6]{},c=0;bool full=true;for(int a=0;a<6;a++)if(left0[col][a]){if(pc(allow[col][a])<left0[col][a]){ghall++;return false;}select[c++]=a;full&=allow[col][a]==U;}if(full)continue;for(int f=1;f<(1<<c)-1;f++){int image=0,need=0;for(int j=0;j<c;j++)if(f>>j&1)image|=allow[col][select[j]],need+=left0[col][select[j]];if(pc(image)<need){ghall++;return false;}}}
 return true;}
'''
pos=s.index('void go(int dep,');s=s[:pos]+helper+s[pos:];s=s.replace('if(future)go(dep+1,now,ties&v.equal);','if(future&&joint(dep+1,now))go(dep+1,now,ties&v.equal);')
s=s.replace('cout<<"TOTAL shadow queries "', 'cerr<<"joint "<<gcalls<<" hall "<<ghall<<" dead-domain "<<gempty<<" sum "<<gsum<<" pruned individual "<<gprunes<<endl;cout<<"TOTAL shadow queries "');(r/'joint.cpp').write_text(s)
c=(r.parent/'label_shadow_look_control.cpp').read_text().replace('label_shadow_look.cpp','joint.cpp').replace('I<100','I<500').replace('PASS 100','PASS 500');(r/'joint_control.cpp').write_text(c)
