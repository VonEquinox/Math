from pathlib import Path
s=Path('six_exact_agg.cpp').read_text()
s=s.replace('NR=rhs.size();CL.assign','NR=rhs.size();NP=1+2*qr.size();CL.assign')
s=s.replace('lb(NC+1,0),ub(NC+1,budget),cost(NC+1,1)','lb(NC+NP,0),ub(NC+NP,budget),cost(NC+NP,1)')
s=s.replace('ub[NC]=1000;cost[NC]=1000;','for(int j=NC;j<NC+NP;j++)ub[j]=1000,cost[j]=1000;')
s=s.replace('for(int i=0;i<NR;i++){if(sign[i]>0)rlo','for(int q:qr){starts.push_back(indices.size());indices.push_back(q);val.push_back(1);starts.push_back(indices.size());indices.push_back(q);val.push_back(-1);}\n  for(int i=0;i<NR;i++){if(sign[i]>0)rlo')
s=s.replace('Highs_passLp(h,NC+NP','Highs_passLp(h,NC+NP')
s=s.replace('  if(nL==budget){','''  const int nR=accumulate(R.begin(),R.end(),0);if(nR<budget)return;
  for(int q=0;q<(int)agg.size();q++){int m=0,Mx=0;for(int j:agg[q])m+=L[j],Mx+=R[j];
   if(RL[q]>min(Mx,budget-(nL-m))||RU[q]<max(m,budget-(nR-Mx)))return;}
  if(nL==budget){''')
Path('six_exact_soft.cpp').write_text(s)
