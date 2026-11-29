from pathlib import Path
p=Path(__file__).parent
s=(p/'upper22.cpp').read_text()
a=s.index('  // For pair {i,j}, residual/4');b=s.index('  int nm=accumulate(ones.begin()',a)
text=r'''
  // Quartic-only reconstruction. For 4-system T and R=T^c a triple, the
  // parity of edges induced by R is c(T)+l(T)+N41. Signs apply to RAS
  // using the exact original F_T(a) of 5,32 columns and tail costs.
  int triNeed[128]={};const int n41=accumulate(ones.begin(),ones.end(),0);
  for(int r:tr){
   int t=127^r,sm=0,ls=0;for(int i=0;i<7;i++){if(r>>i&1)sm+=nd[i];else ls+=ones[i];}
   int residual=wtar[wid[t]]-a[wid[t]]-2*sm;if(residual%4)return;
   triNeed[r]=(residual/4+ls+n41)&1;
  }
  // Fix all edges incident to 7 as zero by switching; remaining graph is unique.
  u32 gamma=0;for(int e=0;e<21;e++)if(!(edge[e]&64) && triNeed[edge[e]|64])gamma|=1u<<e;
  for(int r:tr){int sum=0;for(int e=0;e<21;e++)if((edge[e]&r)==edge[e] && (gamma>>e&1))sum++;if((sum&1)!=triNeed[r])return;}
'''
s=s[:a]+text+s[b:];(p/'quartic22.cpp').write_text(s)
