#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),digest=P=>require("crypto").createHash("sha256").update(P.map(JSON.stringify).sort().join("\n")).digest("hex"),[r,k,j,...flags]=process.argv.slice(2);
const rev=flags.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),J=fs.readFileSync(j,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter(x=>x.T);
const read=f=>fs.readFileSync(path.join(__dirname,f),"utf8");
new Function("load","REVERSE","J","HASH",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_repeat1_angle_functions.js")+read("t11_h6_g6_lowfive_simple_angle.js")+read("t11_h6_g6_lowfive_special_angle_compact.js")+"\nrunG6SpecialAngle(J,REVERSE,HASH);")(()=>[V,F,Q,K],rev,J,digest);