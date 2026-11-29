from pathlib import Path
p=Path("six_exact_lp.cpp");s=p.read_text()
s=s.replace('long long nodes=0,certs=0,singles=0,limit;', '''vector<vector<int>> agg; vector<int> aR,aL,qr,CrL,CrU;
 long long nodes=0,certs=0,singles=0,limit;''')
# Make one signed-dual row per aggregate, allowing both bounds. Only LP rows added by integrality branching, never assumptions.
s=s.replace('  NR=rhs.size();CL.assign', '''  auto reg=[&](vector<int>idx,int lo,int hi){ if(idx.empty())return;int r=rhs.size();for(int j:idx)coef[j].push_back({r,1});rhs.push_back(lo);sign.push_back(0);qr.push_back(r);agg.push_back(move(idx));aL.push_back(lo);aR.push_back(hi);};
  {vector<int> NON;map<int,vector<int>>byWeight,bySize;
   for(int j=0;j<NC;j++){if(wt[ids[j]]<60)NON.push_back(j);byWeight[wt[ids[j]]].push_back(j);bySize[pc(cols[j])].push_back(j);}
   reg(NON,0,min(budget,delta/12));
   for(auto &v:byWeight)if(v.first<60)reg(v.second,0,min(budget,delta/(60-v.first)));
   for(auto &v:bySize)reg(v.second,0,budget);
   int g0=graph;vector<int>vs,ee;for(int x=1;x<128;x++)if(pc(x)<=3)vs.push_back(x);for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)ee.push_back(1<<i|1<<j);
   for(int i=0;i<63;i++){int fixed=0;for(int zz=g0;zz;zz&=zz-1)fixed+=(pc(vs[i]&ee[__builtin_ctz(zz)])==1);
    vector<int>jval;for(int j=0;j<NC;j++)if(cols[j]>>i&1)jval.push_back(j);
    reg(move(jval),dem[i],min(budget,K-fixed+delta/(pc(vs[i])==1?10:pc(vs[i])==2?2:1)));
   }
  }
  NR=rhs.size();CL.assign''')
s=s.replace('h=Highs_create();','''CrL=aL;CrU=aR;for(int i=0;i<(int)qr.size();i++)rlo[qr[i]]=aL[i],rup[qr[i]]=aR[i];
  h=Highs_create();''')
s=s.replace('void rec(vector<int>I,vector<int>L,vector<int>R, bool warm=false)', 'void rec(vector<int>I,vector<int>L,vector<int>R, vector<int> RL,vector<int> RU)')
s=s.replace('  int nL=accumulate', '''  for(int q=0;q<(int)qr.size();q++)if(RL[q]!=CrL[q]||RU[q]!=CrU[q]){if(RL[q]>RU[q])return;Highs_changeRowBounds(h,qr[q],RL[q],RU[q]);CrL[q]=RL[q];CrU[q]=RU[q];}
  int nL=accumulate''')
s=s.replace('y[i]=max<Ll>(0,llround(sign[i]*dual[i]*SCALE))*sign[i];bound+=(Z128)rhs[i]*y[i];}', '''if(sign[i]){y[i]=max<Ll>(0,llround(sign[i]*dual[i]*SCALE))*sign[i];bound+=(Z128)rhs[i]*y[i];}else{int q=i-qr[0];y[i]=llround(dual[i]*SCALE);bound+=(Z128)(y[i]>=0?RL[q]:RU[q])*y[i];}}''')
s=s.replace('if(tightened){rec(move(I),move(L),move(R));return;}', 'if(tightened){rec(move(I),move(L),move(R),RL,RU);return;}')
s=s.replace('  if(integral){vector<U>', '  if(integral){vector<U>') # integral witnesses safe on raw vertices
s=s.replace('rec(I,L,move(r));L[j]=nearest[j];','rec(I,L,move(r),RL,RU);L[j]=nearest[j];')
s=s.replace('  if(I.empty())return;\n  if(pick<0','''  if(I.empty())return;
  if(ms==kHighsModelStatusOptimal){int aq=-1,az=0;double val=-1;
   for(int i=0;i<(int)agg.size();i++){if(RL[i]>=RU[i])continue;double v=0;for(int j:agg[i])v+=x[j];
    if(!isfinite(v))continue;double ff=abs(v-round(v));if(ff<.08||v<RL[i]+1e-6||v>RU[i]-1e-6)continue;
    double score=ff*(i==0?4.0:i<24?2.0:1.)/(1.+.02*(RU[i]-RL[i]));
    if(score>val)aq=i,az=floor(v),val=score;
   }
   if(aq>=0){auto T=RU;T[aq]=az;rec(I,L,R,RL,move(T));RL[aq]=az+1;rec(move(I),move(L),move(R),move(RL),move(RU));return;}
  }
  if(pick<0''')
s=s.replace('rec(I,L,move(r));L[pick]=z+1;rec(move(I),move(L),move(R));', 'rec(I,L,move(r),RL,RU);L[pick]=z+1;rec(move(I),move(L),move(R),move(RL),move(RU));')
s=s.replace('rec(idx,vector<int>(NC,0),vector<int>(NC,budget));','rec(idx,vector<int>(NC,0),vector<int>(NC,budget),aL,aR);')
Path('six_exact_agg.cpp').write_text(s)
