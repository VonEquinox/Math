function q6FastProjection(D,z,P,a,b,rev){
 let R=G0.get(D);if(!R){R=cone(D,rev);G0.set(D,R);}
 let u=0,p=0,n=0;const S=[];
 const sa=P>>a&1?1n:-1n,sb=P>>b&1?1n:-1n,has=D>>a&1;
 for(const [m,d,x,y,V]of R)if(!(m&z)){
  u=(u|m)>>>0;p|=x;n|=y;
  if(has)S.push([sa*stress(a,V),sb*stress(b,V)]);
 }
 if((P&~p)||((D^P)&~n)||!u)return {u:0,rg:null};
 if(!has)return {u,rg:null};
 let lo=null,hi=null;
 const cmp=(x,y)=>{if(!x[0]||!y[0])return x[0]?-1:y[0]?1:0;const s=x[1]*y[0]-y[1]*x[0];return s>0n?1:s<0n?-1:0;};
 const add=(a,b)=>{
  if(!lo||cmp([a,b],lo)<0)lo=[a,b];
  if(!hi||cmp([a,b],hi)>0)hi=[a,b];
 };
 for(const [a,b]of S)if((a||b)&&a>=0n&&b>=0n)add(a,b);
 for(const [a,b]of S)for(const [c,d]of S){
  if(a>0n&&c<0n&&a*d-c*b>0n)add(0n,1n);
  if(b>0n&&d<0n&&b*c-d*a>0n)add(1n,0n);
 }
 if(!lo)return {u:0,rg:null};
 return {u,rg:[lo,hi]};
}
