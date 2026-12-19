"""Self-contained canvas view for render_s05_volume.py. No network requests."""

HTML = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>DFXM · Two-subgrain slab</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f1f5f8;color:#112f47;font:16px/1.45 system-ui,sans-serif}
main{max-width:1280px;margin:auto;padding:3vw}h1{font-size:clamp(24px,3vw,38px);letter-spacing:-.035em;margin:5px 0}
h2{font-size:18px;margin:0 0 10px}p{margin:5px 0 14px;color:#445e73}small{font-size:12px;color:#006960;font-weight:750;letter-spacing:1.6px}
.grid{display:grid;grid-template-columns:2fr 1fr;gap:16px;margin-top:22px}section{min-width:0;border:1px solid #d8e4ec;background:white;border-radius:14px;padding:20px}
.row{display:flex;flex-wrap:wrap;align-items:center;gap:12px;justify-content:space-between}
.controls{display:grid;grid-template-columns:1fr 1fr;gap:12px 24px}
select,button{background:#f4f8fb;padding:8px;border:1px solid #c2d4df;color:inherit;font:inherit;border-radius:7px}
button{cursor:pointer}label{font-size:14px;display:block}input[type=range]{width:100%;accent-color:#087267;margin:6px 0;display:block}
canvas{width:100%;display:block;touch-action:none}#solid{cursor:grab;aspect-ratio:1.75}#solid:active{cursor:grabbing}
#map{cursor:crosshair;aspect-ratio:3;border:1px solid #8299a8}
.note{font-size:13px;color:#4c6477}.num,output{font-variant-numeric:tabular-nums}output{float:right;font-weight:650}
hr{margin:18px 0;border:none;border-top:1px solid #dbe4eb}#key{width:100%;display:block;border:1px solid #adc1cc}
.ticks{display:flex;justify-content:space-between;font-size:12px;font-variant-numeric:tabular-nums}
.keygrid{display:grid;grid-template-columns:76px auto;align-items:stretch;font-size:12px;max-width:300px;margin:auto}
.v{display:flex;flex-direction:column;justify-content:space-between}.bar{height:15px;display:flex;border-radius:5px;overflow:hidden;margin:7px 0}
.legend{border-left:9px solid;padding-left:10px;margin-top:10px;font-size:14px;font-variant-numeric:tabular-nums}
@media(max-width:820px){.grid{grid-template-columns:1fr}main{padding:14px}section{padding:14px}}
</style></head><body><main>
<small>DFXM &nbsp; / &nbsp; 3B.4 &nbsp; · &nbsp; SYNTHETIC VOLUME</small>
<h1>Inside a two-subgrain projection</h1>
<p>Close 30/31 pair · 100 µm along the outgoing ray t · 30 µm across U · 10 µm across v</p>
<div class="grid"><section>
<div class="row"><h2>True mosaicity</h2>
<select id="plane" aria-label="Boundary geometry">
<option value="both">Combined tilt</option><option value="depth">Depth tilt</option>
<option value="height">Height tilt</option><option value="mirror">Mirrored height</option>
<option value="parallel">Parallel to ray</option><option value="flat">Flat step</option></select>
<button id="reset">Reset</button></div>
<canvas id="solid" width="1400" height="800" aria-label="Rotatable slab and selected ray"></canvas>
<p class="note">Drag to rotate. The outlined line shows the selected ray through the interior. Separation is for display only.</p>
<div class="controls">
<label>Rotation <output id="azVal"></output><input id="az" type="range" min="-180" max="180" value="37"></label>
<label>Elevation <output id="elVal"></output><input id="el" type="range" min="-88" max="88" value="42"></label>
<label>Separate the grains <output id="gapVal"></output><input id="gap" type="range" min="0" max="22" value="0"></label>
<label>B / A yield per µm <output id="ratioVal"></output><input id="ratio" type="range" min="0.5" max="2" step="0.05" value="1"></label>
</div><hr>
<h2>Projected angular center of mass</h2>
<canvas id="map" width="900" height="300" aria-label="Mosaicity projection, U horizontal and v vertical"></canvas>
<div class="ticks"><span>−15</span><span>U (µm)</span><span>+15</span></div>
<p class="note">Pick a point on the projection to trace its ray. The top edge is v = +5 µm. Colors between the three sampled rows follow the analytic plane.</p>
<div class="controls"><label>U <output id="uVal"></output><input id="u" type="range" min="-15" max="15" step=".1" value="0"></label>
<label>v <output id="vVal"></output><input id="v" type="range" min="-5" max="5" step=".1" value="0"></label></div>
</section><section>
<h2>Darfix HSV · min to max</h2>
<div class="keygrid"><div class="v"><span id="pmax"></span><b>φ (°)</b><span id="pmin"></span></div>
<div style="position:relative"><img id="key" alt="Darfix two-dimensional color key">
<div id="marker" style="position:absolute;width:12px;height:12px;border-radius:100%;transform:translate(-50%,-50%);border:2px solid #112f47;box-shadow:0 0 0 1px white"></div></div>
<span></span><div class="ticks"><span id="mmin"></span><b>μ (°)</b><span id="mmax"></span></div></div>
<div class="legend" id="ca"></div><div class="legend" id="cb"></div><hr>
<h2>Along the selected ray</h2>
<div class="row"><label>True chord length</label><b class="num" id="length"></b></div>
<div class="bar"><div id="amount"></div></div>
<div class="row"><label>Integrated signal</label><b class="num" id="signal"></b></div>
<div class="bar"><div id="intensity"></div></div>
<p class="note">The bars show A then B, regardless of depth order. The ray in the volume shows the actual order.</p>
<div class="legend" id="com"></div><hr>
<h2>Apparent gradient</h2>
<p id="grad" class="num"></p><p class="note">Magnitude along U for the continuous projection. Each subgrain has zero internal angular gradient. A sharp physical step is excluded.</p>
<p class="note">The model uses two fixed angular profiles, one planar interface and no extra aperture clipping. The color key stays fixed across views.</p>
</section></div></main>
<script>
"use strict";
const model=__MODEL__, $=id=>document.getElementById(id), val=id=>Number($(id).value);
const color=w=>"rgb("+model.lut[Math.round(1000*Math.max(0,Math.min(1,w)))].join(",")+")";
const refs=model.refs, sep=Math.hypot(...refs[1].map((q,i)=>q-refs[0][i]))*Math.PI/180*1000;
const axes=q=>"μ "+q[1].toFixed(5)+"°   φ "+q[0].toFixed(5)+"°";
const plane=()=>model.planes[$("plane").value];
function fraction(u,v){
 const {s,c}=plane();
 return s===0?Number(u>=c*v):Math.min(1,Math.max(0,.5+(u-c*v)/(100*Math.abs(s))));
}
function draw(){
 const canvas=$("solid"),ctx=canvas.getContext("2d"),{s,c}=plane(),gap=val("gap");
 const a=val("az")*Math.PI/180,e=val("el")*Math.PI/180;
 const ca=Math.cos(a),sa=Math.sin(a),ce=Math.cos(e),se=Math.sin(e);
 const eye=[-sa*ce,ca*ce,se], scale=Math.min(11.0,705/(100*Math.abs(sa*se)+(30+gap)*Math.abs(ca*se)+10*ce));
 const project=([t,u,v])=>[700+scale*(ca*t+sa*u),400-scale*(sa*se*t-ca*se*u+ce*v)];
 const dot=n=>n.reduce((q,b,i)=>q+b*eye[i],0);
 function path(v){
  ctx.beginPath();v.forEach((p,i)=>i?ctx.lineTo(...project(p)):ctx.moveTo(...project(p)));
 }
 ctx.clearRect(0,0,1400,800);ctx.lineJoin="round";
 const order=dot([-s,1,-c])>0?[-1,1]:[1,-1];
 for(const k of order){
  const xyz=(t,v,i)=>[t,(i===0?k*15:s*t+c*v)+k*gap/2,v];
  function face(n,points){
   if(dot(n)<1e-9)return;
   path(points);ctx.closePath();ctx.fillStyle=color((k+1)/2);ctx.fill();
   ctx.strokeStyle="#102c43";ctx.lineWidth=2.8;ctx.stroke();
  }
  for(const h of [-1,1]){
   face([0,0,h],[xyz(-50,h*5,0),xyz(-50,h*5,1),xyz(50,h*5,1),xyz(50,h*5,0)]);
   face([h,0,0],[xyz(h*50,-5,0),xyz(h*50,-5,1),xyz(h*50,5,1),xyz(h*50,5,0)]);
  }
  for(const i of [0,1])face(i?[k*s,-k,k*c]:[0,k,0],
    [xyz(-50,-5,i),xyz(50,-5,i),xyz(50,5,i),xyz(-50,5,i)]);
 }
 const u=val("u"),v=val("v"),cross=s?Math.min(50,Math.max(-50,(u-c*v)/s)):0;
 for(const [l,r] of [[-50,cross],[cross,50]]){
  if(l===r)continue;
  const k=u>=s*(l+r)/2+c*v?1:-1;
  path([[l,u+k*gap/2,v],[r,u+k*gap/2,v]]);
  ctx.lineWidth=12;ctx.strokeStyle="#102c43";ctx.stroke();
  ctx.lineWidth=6;ctx.strokeStyle=color((k+1)/2);ctx.stroke();
 }
 const origin=[128,665];
 for(const [name,d] of [["t",[84,0,0]],["U",[0,84,0]],["v",[0,0,84]]]){
  const q=project(d),dx=(q[0]-700)/scale,dy=(q[1]-400)/scale;
  if(Math.hypot(dx,dy)<14)continue;
  ctx.beginPath();ctx.moveTo(...origin);ctx.lineTo(origin[0]+dx,origin[1]+dy);
  ctx.strokeStyle="#496378";ctx.lineWidth=3;ctx.stroke();ctx.font="bold 25px system-ui";ctx.textAlign="center";
  ctx.fillStyle="#102c43";ctx.fillText(name,origin[0]+1.28*dx,origin[1]+1.28*dy+8);
 }
}
let mapImage, mapId;
function refresh(){
 draw();
 const u=val("u"),v=val("v"),r=val("ratio"),f=fraction(u,v),w=r*f/(1-f+r*f);
 const {s,c}=plane(),ctx=$("map").getContext("2d"),id=[s,c,r].join("/");
 if(id!==mapId){
  mapId=id;mapImage=ctx.createImageData(900,300);
  for(let j=0;j<300;j++)for(let i=0;i<900;i++){
   const x=(i+.5)/30-15,y=5-(j+.5)/30;
   const z=s===0?Number(x>=c*y):Math.max(0,Math.min(1,.5+(x-c*y)/(100*Math.abs(s))));
   const p=4*(900*j+i),rgb=model.lut[Math.round(1000*r*z/(1-z+r*z))];
   mapImage.data[p]=rgb[0];mapImage.data[p+1]=rgb[1];mapImage.data[p+2]=rgb[2];mapImage.data[p+3]=255;
  }
 }
 ctx.putImageData(mapImage,0,0);ctx.beginPath();ctx.arc((u+15)*30,(5-v)*30,10,0,2*Math.PI);
 ctx.lineWidth=7;ctx.strokeStyle="white";ctx.stroke();ctx.lineWidth=4;ctx.strokeStyle="#102c43";ctx.stroke();
 for(const key of ["az","el","gap","ratio","u","v"])$(key+"Val").textContent=val(key)+(key==="ratio"?"":key==="az"||key==="el"?"°":" µm");
 $("marker").style.left=(100*(1-w))+"%";$("marker").style.top=(100*(1-w))+"%";
 $("length").textContent=(100*(1-f)).toFixed(1)+" + "+(100*f).toFixed(1)+" µm";
 $("signal").textContent=(100*(1-w)).toFixed(1)+"% / "+(100*w).toFixed(1)+"%";
 $("amount").style.width=(100*(1-f))+"%";$("intensity").style.width=(100*(1-w))+"%";
 $("com").style.borderColor=color(w);
 $("com").textContent="Projected   "+axes(refs[0].map((x,i)=>x+(refs[1][i]-x)*w));
 const edge=Math.abs(Math.abs(u-c*v)-50*Math.abs(s))<1e-8;
 const g=f>0&&f<1?sep*r/(100*Math.abs(s)*(1+(r-1)*f)**2):0;
 $("grad").textContent=edge?"At a boundary or ramp edge":g.toFixed(4)+" mrad/µm";
}
for(const [i,k] of ["ca","cb"].entries()){
 $(k).style.borderColor=color(i);$(k).textContent="AB"[i]+"   "+axes(refs[i]);
}
for(const k of ["amount","intensity"]){$(k).style.background=color(0);$(k).parentElement.style.background=color(1)}
$("key").src="data:image/png;base64,"+model.key;
for(const [k,i,j] of [["pmin",0,0],["pmax",1,0],["mmin",1,1],["mmax",0,1]])$(k).textContent=refs[i][j].toFixed(5);
for(const k of ["az","el","gap","ratio","u","v","plane"])$(k).oninput=refresh;
$("reset").onclick=()=>{for(const [k,z] of Object.entries({az:37,el:42,gap:0,ratio:1,u:0,v:0,plane:"both"}))$(k).value=z;refresh()};
for(const id of ["solid","map"]){
 const x=$(id);let start;
 function move(ev){
  if(!start)return;
  const b=x.getBoundingClientRect();
  if(id==="solid"){
   $("az").value=((start[2]+(ev.clientX-start[0])*.55+5400+180)%360)-180;
   $("el").value=start[3]+(ev.clientY-start[1])*.5;
  }else{
   $("u").value=(ev.clientX-b.left)/b.width*30-15;$("v").value=5-(ev.clientY-b.top)/b.height*10;
  }
  refresh();
 }
 x.onpointerdown=ev=>{x.setPointerCapture(ev.pointerId);start=[ev.clientX,ev.clientY,val("az"),val("el")];move(ev)};
 x.onpointermove=move;x.onlostpointercapture=()=>{start=null};
}
refresh();
</script></body></html>"""
