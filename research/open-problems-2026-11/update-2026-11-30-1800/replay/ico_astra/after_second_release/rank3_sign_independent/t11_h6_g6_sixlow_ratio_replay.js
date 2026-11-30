#!/usr/bin/env node
'use strict';
const readline=require("readline"),fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,g,mod,shard]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_sixlow_ratio.js")+"\nreturn q6CommonStressRatio;")(()=>[V,F,Q,K],rev);
(async()=>{
 let cnt=0,live=0,n=0,both=0;
 for await (const l of readline.createInterface({input:fs.createReadStream(g),crlfDelay:Infinity})){
  if(cnt++%Number(mod??1)!==Number(shard??0))continue;
  const x=JSON.parse(l),y=U(x,rev);n++;if(y.sig.length)live++;both+=Number(y.sig.length===2);
  // Store only receipt ratios in the main candidate, not hundreds of redundant angular samples.
  const {sample,...proof}=y,m=x.m;
  console.log(JSON.stringify(y.sig.length?{...x,...proof}:{m,T:x.T,D:x.D,mode:x.mode,special:x.special,...proof}));
 }
 console.log(JSON.stringify({summary:{tested:n,live,closed:n-live,both}}));
})();