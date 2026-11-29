// Sharp real nonnegative zero closure, conditioned only on *all* remaining possible preimages of a target.
// For slot k every local balance of p holds if section-circuit quotient spans the k-th quotient vector.
// In a genuine positive signed relation, all-zero positive side <=> all-zero negative side.
// These constraints on the same physical column u_:k remain true when several p impose them jointly.
vector<array<unsigned,3>>rules; unsigned covers[9]{},spans[9]{};long long localdrop=0,localtrim=0;
unsigned closeZ(unsigned z,unsigned full){for(bool ch=true;ch;){unsigned old=z;for(auto u:rules)if(full&u[0]){if(!(u[1]&~z))z|=u[2];if(!(u[2]&~z))z|=u[1];}ch=old!=z;}return z;}
bool localFilter(unsigned*dom,unsigned used){
 unsigned aAll=(1u<<D->m)-1,Z0[9]{};for(unsigned m=used;m;m&=m-1){int f=ct(m);for(unsigned u=F[ass[f]].b;u;u&=u-1)Z0[ct(u)]|=1u<<f;}
 for(int it=0;it<4;it++){unsigned balanced[9]{},Z[9],Zp[32][9];copy(Z0,Z0+9,Z);
  for(int v=0;v<D->t;v++){
   unsigned q=dom[v];if(!q)return false;for(int k=0;k<9;k++){if(!(q&~spans[k]))balanced[k]|=1u<<v;if(!(q&~covers[k]))Z[k]|=D->col[D->E[v]];}
  }
  for(int k=0;k<9;k++){Z[k]=closeZ(Z[k],balanced[k]);if(Z[k]==aAll){localdrop++;return false;}for(int v=0;v<D->t;v++){unsigned s=D->col[D->E[v]];Zp[v][k]=closeZ(Z[k]|s,balanced[k]|(1u<<v));}}
  bool ch=false;for(int v=0;v<D->t;v++){unsigned bad0=0,Zv=D->col[D->E[v]],d0=dom[v];for(unsigned v0=d0;v0;v0&=v0-1){int c=ct(v0);unsigned mask=aAll;bool impossible=false;for(unsigned u=C[c];u;u&=u-1){int k=ct(u);mask&=Zp[v][k];if(Zp[v][k]==aAll){impossible=true;break;}}if(impossible||(mask&~Zv))bad0|=1u<<c;}if(bad0){ch=true;dom[v]&=~bad0;localtrim+=sz(bad0);if(!dom[v]){localdrop++;return false;}}}
  if(!ch)break;
 }return true;}
