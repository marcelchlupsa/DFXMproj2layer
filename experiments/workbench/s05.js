"use strict";
const $=id=>document.getElementById(id),pct=x=>x==null?"—":(x*100).toFixed(2)+"%";
const pctName=cut=>cut<0?"Weighted":cut>0?"β ≥ "+cut.toFixed(2):"Outer";
const runs=[],ids=[23,25,27,29,31,33,35,37,39];
for(const id of ids){
 const label=document.createElement("label");label.className="pill";
 label.innerHTML='<input type="checkbox" value="'+id+'"> '+id;
 $("choices").append(label)
}
const boxes=[...$("choices").querySelectorAll("input")];
const selected=()=>boxes.filter(x=>x.checked).map(x=>Number(x.value));
async function show(index){
 const x=runs[index],p=x.p05,ctrl=x.controls;
 for(const box of boxes)box.checked=x.layers.includes(Number(box.value));
 $("pctMode").value=x.cut;$("strength").value=x.strength;$("value").textContent=x.strength;
 $("fill").textContent=pct(x.fill);
 for(const k of ["coverage","agree","recovery"])$(k).textContent=pct(x.held[k]);
 $("history").replaceChildren();
 for(const [i,row] of runs.entries()){
  const tr=document.createElement("tr");
  if(i===index)tr.className="current";
  tr.innerHTML="<td><button>"+(row.layers.join(" · ")||"None")+"</button></td><td>"+pctName(row.cut)+"</td><td>"+row.strength+"</td><td>"+pct(row.fill)+"</td><td>"+pct(row.held.agree)+"</td><td>"+pct(row.held.recovery)+"</td>";
  tr.querySelector("button").onclick=()=>show(i);$("history").append(tr)
 }
 $("paired").textContent="On "+x.paired.total+" observations predicted by both runs, agreement changes from "+pct(x.base_paired.agree)+" without priors to "+pct(x.paired.agree)+" here.";
 $("controls").textContent="On "+ctrl.prior.total+" observations shared with the reversed control, this run scores "+pct(ctrl.prior.agree)+", reversed depth "+pct(ctrl.reverse.agree)+", dominant peak "+pct(ctrl.dominant.agree)+".";
 $("pixel").textContent=p.filled+" of "+p.total+" bins filled · "+p.orders+" candidate orders retained";
 $("orders").textContent=p.examples.map(row=>row.join(" → ")).join("\n");

 $("sheets").innerHTML=Object.entries(x.sheets).map(([j,m])=>"<tr><td>"+j+"</td><td>"+m.total+"</td><td>"+m.filled+"</td><td>"+m.hits+"</td><td><span class='bar'><i style='width:"+pct(m.agree??0)+"'></i></span>"+pct(m.agree)+"</td></tr>").join("");
 $("status").textContent="Displayed result · "+(x.layers.join(", ")||"projection only")+" · "+x.held.hits+" matches from "+x.held.filled+" predictions across "+x.held.total+" test observations.";
 await inspector.open(x)
}
async function run(layers,sweep=false){
 inspector.stop();
 const strength=Number($("strength").value),cut=Number($("pctMode").value);
 const controls=document.querySelectorAll("input,button,select");
 for(const e of controls)e.disabled=true;
 $("status").className="";$("status").textContent=sweep?"Solving six layer combinations…":"Solving S05 locally…";
 try{
  const req=await fetch("/s05/run",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify({layers,strength,sweep,cut})});
  const data=await req.json();if(!req.ok)throw Error(data.error);
  let i;
  for(const x of data){
   i=runs.findIndex(t=>t.cut===x.cut&&t.strength===x.strength&&String(t.layers)===String(x.layers));
   if(i===-1)i=runs.push(x)-1;else runs[i]=x;
  }
  await show(i)
 }catch(e){$("status").className="error";$("status").textContent=e.message}
 finally{for(const e of controls)e.disabled=false}
}
$("strength").oninput=()=>{$("value").textContent=$("strength").value};
$("run").onclick=()=>run(selected());$("sweep").onclick=()=>run([],true);
$("none").onclick=()=>run([]);$("all").onclick=()=>run(ids);
$("export").onclick=()=>{
 const rows=[["layers","strength","pct_mode","available_bins","masked_test","envelope_fill","test_observations","predicted","matches","coverage","agreement","recovery","paired","paired_baseline","paired_test","p05_filled","p05_orders"]];
 for(const x of runs)rows.push([x.layers.join(" "),x.strength,pctName(x.cut),x.material,x.masked_test,x.fill,x.held.total,x.held.filled,x.held.hits,x.held.coverage,x.held.agree,x.held.recovery,x.paired.total,x.base_paired.agree,x.paired.agree,x.p05.filled,x.p05.orders]);
 const url=URL.createObjectURL(new Blob([rows.map(r=>r.join(",")).join("\n")],{type:"text/csv"}));
 const a=document.createElement("a");a.href=url;a.download="s05-priors.csv";a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)
};
const inspector=createInspector(run);
run([]);
