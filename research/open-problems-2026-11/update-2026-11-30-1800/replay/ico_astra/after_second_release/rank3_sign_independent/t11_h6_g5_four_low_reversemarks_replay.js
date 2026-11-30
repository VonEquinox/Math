#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,raw,nat,geo,mod,shard,mask]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).filter(Boolean).map(JSON.parse),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),
 A=new Map(jl(nat).filter(x=>x.status==='open').map(x=>[key(x),x])),
 T=jl(raw).filter(x=>A.has(key(x))&&(!mask||x.m===Number(mask))).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 G=fs.readFileSync(geo,"utf8").trim().split(/\r?\n/).map(s=>s.split(' ').map(Number)),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_highmarks_native_face.js")+read("t11_h6_g5_four_low_highmarks.js")+read("t11_h6_g5_four_low_eighth.js")+read("t11_h6_g5_four_low_reversemarks.js")+"\nreturn [g5FourReverseMarks,G0,S0];")(()=>[V,F,Q,K],rev),
 scope=args.includes('--affine')?'affine':args.includes('--planar')?'planar':'both';
const S={};for(const x of rev?T.slice().reverse():T){
 const u=U[0](x,A.get(key(x)),G,rev,scope);
 S[u.status]=(S[u.status]??0)+1;S.charts=(S.charts??0)+u.charts;
 const {m,T,D,B,mode}=x;console.log(JSON.stringify({m,T,D,B,mode,...u}));
 if(U[1].size>400){U[1].clear();U[2].clear();}
}
console.log(JSON.stringify({summary:S}));
