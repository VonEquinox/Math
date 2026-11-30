#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),[r,k,j,b,bud,...flags]=process.argv.slice(2);
const rev=flags.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),jl=f=>fs.readFileSync(f,"utf8").trim().split(/\r?\n/).map(JSON.parse);
const U=jl(j).filter(x=>x.T),W=jl(b).filter(x=>x.T),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8");
new Function("load","REVERSE","U0","W0","BUDGET",read("t11_hidden_q7_strict.js")+read("t11_h6_g6_lowfive_highmarks_native_face.js")+"\nrunG6NativeFace(U0,W0,REVERSE,100000,BUDGET);")(()=>[V,F,Q,K],rev,U,W,Number(bud??5000000));