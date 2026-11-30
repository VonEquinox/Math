#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),[r,k,j,...flags]=process.argv.slice(2);
const rev=flags.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),J=JSON.parse(fs.readFileSync(j));
const read=f=>fs.readFileSync(path.join(__dirname,f),"utf8");
new Function("load","REVERSE","J",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_repeat1_angle_functions.js")+read("t11_h6_g6_lowfive_simple_support.js")+"\nrunG6(J,REVERSE);")(()=>[V,F,Q,K],rev,J.D.concat(J.M));