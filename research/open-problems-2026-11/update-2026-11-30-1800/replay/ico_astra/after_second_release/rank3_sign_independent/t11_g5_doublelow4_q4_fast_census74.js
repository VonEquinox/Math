#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path");
const args=process.argv.slice(2),[p,k,t,...split]=args.filter(x=>!x.startsWith("--"));
if(!p||!k||!t)throw Error("raw_ico k6 raw_low_roster_csv [fixed_four_native_orbit_csv] [--reverse] [--full]");
const R=JSON.parse(fs.readFileSync(p)),K=JSON.parse(fs.readFileSync(k)),F=R.facets,Q=R.vertices.map((_,j)=>F.flatMap((f,i)=>f.includes(j)?[i]:[])),D=[R.vertices,F,Q,K.edge];
const read=s=>fs.readFileSync(path.join(__dirname,s),"utf8"),rev=args.includes("--reverse"),RO=t.split(",").map(Number);
const src=["t11_hidden_q7_strict.js","t11_g5_same_exterior_atlas_lib.js","t11_g5_signed_caps.js","t11_g5_doublelow4_q4_fast_role.js","t11_g5_doublelow4_q4_anchor_ratio_numeric.js"].map(read).join("\n");
const [g,n,H,Flip]=new Function("load","REVERSE","RO",src+"\nreturn [runQ4,pnuT55,g55lower,K55flip];")(()=>D,rev,RO),all=H().Q,key=a=>[a[0],a[1],...a.slice(2).sort((x,y)=>x-y)].join(),rep=args.includes("--full")?all:JSON.parse(read("t11_g5_low4_double_target_profiles74.json"));
if(all.length!==426)throw Error("four-low K6 corpus mismatch: "+all.length);
const out=x=>console.log(JSON.stringify(x,(k,v)=>typeof v==="bigint"?v.toString():v));
out({result:"scope",all:all.length,reps:rep.length,roster:RO});
if(args.includes("--profiles-only")){out(rep);process.exit(0);}
for(const h of (split.length?split.map(a=>a.split(",").map(Number)):rev?rep.slice().reverse():rep)){
 const {out:st,P}=g(h,rev);out(st);
 if(args.includes("--geometry-only"))out({h,P});else{const z=n(P,rev);out({h,num:z.tested,terminal:z.left.length,stat:z.stat});if(z.left.length)out(z.left);}
}
