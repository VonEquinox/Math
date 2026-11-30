#!/usr/bin/env node
'use strict';
const readline=require("readline"),fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,data,ang,mod,shard]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 key=x=>[x.m,x.T.join(),x.D.join(),x.special.join(),x.mode.join()].join(';'),
 jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse),
 A=new Map(jl(ang).filter(x=>x.kind==="open").map(x=>[key(x),x])),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_sixlow_fast_projective_gamma.js")+read("t11_h6_g6_sixlow_all_native_fast.js")+"\nreturn [q6SixNative,CSG,G0,S0];")(()=>[V,F,Q,K],rev);
(async()=>{
 const st={};let i=0;
 for await(const l of readline.createInterface({input:fs.createReadStream(data),crlfDelay:Infinity})){
  const x=JSON.parse(l);if(!x.T)continue;
  const p=A.get(key(x));if(!p)continue;
  if(i++%Number(mod??1)!==Number(shard??0))continue;
  const v=U[0](x,p,rev);st[v.status]=(st[v.status]??0)+1;st.words=(st.words??0)+v.pack.length;
  console.log(JSON.stringify({m:x.m,T:x.T,D:x.D,special:x.special,mode:x.mode,...v}));
  if(U[1].size>7800)U[1].clear();if(U[2].size>450){U[2].clear();U[3].clear();}
 }
 console.log(JSON.stringify({summary:st}));
})();