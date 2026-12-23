"use strict";
const $=id=>document.getElementById(id), fmt=x=>x.toLocaleString("en-US"), clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const decode=(s,Type=Uint8Array)=>new Type(Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer);
const f32=s=>decode(s,Float32Array), dark="#102338", orange="#ffb44c", cyan="#46e3ce", pale="#c1d1df", coral="#ff755c";
const ranges={
 plateControls:[["width","α thickness",1,20,.25," µm"],["spacing","β spacing",1,25,.25," µm"],["tilt","Inclination",-85,85,1,"°"],["azimuth","Azimuth",-90,90,1,"°"],["length","Plate span",5,100,.1," µm"],["stagger","Stagger",0,1,.05,""],["offset","Phase offset",-25,25,.25," µm"]],
 slabControls:[["slope","Boundary slope",-3,3,.05,""]],
 angleControls:[["separation","G0 to G9 · Δµ",.02,1.3,.0001,"°"]],
 solverControls:[["seed_um","Seed path limit",1,100,1," µm"],["drift_um","Drift per link",0,15,.25," µm"],["gap","Angular gate",.02,.25,.01,"°"],["cosine","Min. cosine",0,1,.05,""],["tolerance","Length tolerance",0,.45,.01,""],["vertical","Column weight",0,2,.05,""],["feedback","Feedback",0,1,.05,""],["margin","Keep within",0,10,.05," µm"],["cycles","Round limit",1,40,1,""]],
 penaltyControl:[["penalty","Wrong-cell penalty",0,10,.25,"×"]],
 sheetControls:[["height","Sheet height",-50,50,.05," µm"],["thickness","Beam thickness",.25,5,.25," µm"]],
 depthControl:[["depth","Incident depth D",0,159,1," µm"]]
};
let defaults,rules,config,applied,key,scene,info,state,sheet,selected=-1,ray=0,cursor=0,baseCenters;
let working=false,auto=false,angle=-.62,elev=.42,px=0,py=0;
const scalar=id=>Number($(id).value);
function setRange(id,val){$(id).value=val;$(id).oninput()}
for (const [id,defs] of Object.entries(ranges)) for(const [k,title,min,max,step,unit] of defs){
 const label=document.createElement("label");label.className="slider";
 label.innerHTML=title+'<output id="'+k+'Value"></output><input id="'+k+'" type="range" min="'+min+'" max="'+max+'" step="'+step+'">';
 $(id).append(label);
 $(k).oninput=()=>{$(k+"Value").value=(k==="depth"?((scalar(k)-79.5)*.625).toFixed(2):$(k).value)+unit};
}
setRange("penalty",2);
const pct=x=>x==null?"—":(100*x).toFixed(2)+"%";
const orderMode=v=>["orders","lines"].includes(v);
function controls(x,r){
 for(const [k,v] of Object.entries({...x,...r,length:x.length})){
  if(k==="angles")continue;
  if($(k).type==="checkbox")$(k).checked=v;else if($(k).type==="range")setRange(k,v);else $(k).value=v;
 }
 $("lengthRule").checked=r.length;$("custom").checked=!!x.angles.length;
 if(baseCenters)parentInputs(x.angles.length?x.angles:baseCenters);
 toggle();
}
function parentInputs(angles){
 $("parents").replaceChildren();
 angles.forEach(([phi,mu],i)=>{
  const row=document.createElement("label");row.textContent="G"+i;
  for(const [v,n] of [[phi,"φ"],[mu,"µ"]]){
   let inp=document.createElement("input");inp.type="number";inp.step="any";inp.value=v;inp.title=n+" in degrees";
   row.append(inp)
  }
  $("parents").append(row)
 });
}
function toggle(){
 const slab=["slab","weak"].includes($("scene").value);
 $("slabControls").hidden=!slab;$("plateControls").hidden=$("scene").value!=="plates";
 $("orientation").hidden=slab;$("parents").hidden=!$("custom").checked;
 $("angleControls").hidden=$("custom").checked;
 $("bin").disabled=slab;if(slab)$("bin").value=4;
 const available=$("scene").value==="cylinder"&&scalar("bin")===4;
 const mode=$("continuation");
 for(const option of mode.options)if(orderMode(option.value))option.disabled=!available;
 if(!available&&orderMode(mode.value))mode.value="gradual";
 for(const k of ["seed_um","tolerance","lengthRule"])$(k).parentElement.hidden=orderMode(mode.value);
 for(const k of ["vertical","feedback","margin","sample_centers"])$(k).parentElement.hidden=mode.value!=="lines";
 $("search").hidden=!available||config?.scene!=="cylinder"||config.bin!==4;
 $("penaltyControl").hidden=$("dense").checked;
}
function readControls(obj,policy=false){
 const o={};
 for(const k of Object.keys(obj)){
  if(k==="angles"){
   o.angles=$("custom").checked&&!$("orientation").hidden?[...$("parents").children].map(row=>[...row.querySelectorAll("input")].map(i=>Number(i.value))):[];
  }else{
   const e=$(policy&&k==="length"?"lengthRule":k);
   o[k]=e.type==="checkbox"?e.checked:typeof obj[k]==="number"?Number(e.value):e.value;
  }
 }
 return o
}
async function api(path,data={}){
 const response=await fetch("/"+path,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(data)});
 const result=await response.json();if(!response.ok)throw Error(result.error||"Request failed");return result
}
function lock(on){
 working=on;
 for(const e of document.querySelectorAll("button, input, select"))if(!["close","help","auto"].includes(e.id))e.disabled=on;
 if(!on){
  toggle();$("next").disabled=$("round").disabled=$("finish").disabled=!!state?.done;$("undo").disabled=!cursor;
  $("auto").disabled=!!state?.done;
 }
}
function stop(){auto=false;$("auto").textContent="▶ Auto"}
async function task(title,fn){
 if(working)return;
 $("error").hidden=true;$("status").textContent=title;lock(true);
 try{await fn();$("status").textContent="●  Local · ready"}
 catch(err){stop();$("error").hidden=false;$("error").textContent=err.message;$("status").textContent="Check inputs"}
 finally{lock(false)}
}
const modes=["proj","layer","map"];
function request(){return {config,rules:applied,ray,cursor,depth:scalar("depth"),height:scalar("height"),thickness:scalar("thickness"),peak:selected,
 truth:$("truth").checked,display:{...Object.fromEntries(modes.map(k=>[k,$(k).value])),snap:$("snap").checked,plates:$("showPlates").checked,angle,elev}}}
function restore(x){
 config=x.config;applied={...rules,...x.rules};controls(config,applied);ray=x.ray;selected=x.peak;cursor=x.cursor;
 for(const k of ["height","depth","thickness"])setRange(k,x[k]);
 $("truth").checked=x.truth;for(const k of modes)$(k).value=x.display[k];
 $("snap").checked=x.display.snap;$("showPlates").checked=x.display.plates;angle=x.display.angle;elev=x.display.elev;
}
let lastGood;
async function view(overview=false,scan=false){
 let result;
 try{result=await api("view",{...request(),overview,sheet:scan})}
 catch(e){if(lastGood)restore(lastGood);throw e}
 if(result.overview){
  $("scores").textContent="";
  scene=result.overview;scene.grid=f32(scene.grid);
  for(const k of ["mosaic","com","intensity"])scene[k]=f32(scene[k]);
  scene.count=decode(scene.count);
  scene.c=Math.cos(scene.beta*Math.PI/180);scene.s=Math.sin(scene.beta*Math.PI/180);
  if(!baseCenters&&scene.centers.length===15){baseCenters=scene.centers;parentInputs(baseCenters)}
 }
 if(result.sheet){
  sheet=result.sheet;sheet.mosaic=f32(sheet.mosaic);sheet.intensity=f32(sheet.intensity);sheet.count=decode(sheet.count);
 }
 state=result.state;cursor=state.history.length;
 for(const k of Object.keys(state.maps))state.maps[k]=decode(state.maps[k],Uint16Array);
 info=result.inspect;info.assigned=f32(info.assigned);info.multiplicity=decode(info.multiplicity,Uint16Array);info.signal=f32(info.signal);info.section=decode(info.section,Int8Array);info.inclined=decode(info.inclined,Int8Array);
 info.peaks.sort((a,b)=>(b.track>=0)-(a.track>=0)||b.integral-a.integral);
 if(!info.peaks.some(p=>p.id===selected))selected=info.peaks[0]?.id??-1;
 if(state.done)stop();
 lastGood=request();render();
}
function build(reset=false){
 stop();task("Computing projection…",async()=>{
  if(reset)controls(defaults,rules);
  config=readControls(defaults);applied=readControls(rules,true);
  if(orderMode(applied.continuation))$("map").value="orders";
  const scale=4/config.bin,nx=(config.scene==="weak"?18:58)*scale,ny=(["slab","weak"].includes(config.scene)?26:72)*scale;
  ray=(ny/2-1)*nx+nx/2+4*scale;selected=-1;cursor=0;
  setRange("height",0);setRange("depth",80);await view(true,true)
 })
}
async function sessions(){
 const names=await api("sessions");$("sessions").replaceChildren(new Option("Load session…",""));
 for(const name of names)$("sessions").add(new Option(name,name))
}
function go(step){return task("Propagating…",async()=>{cursor=clamp(step,0,162);await view()})}
$("bin").onchange=$("continuation").onchange=$("scene").onchange=$("custom").onchange=toggle;
$("dense").onchange=toggle;
$("optimize").onclick=()=>{
 stop();task("Testing 48 rule sets…",async()=>{
  const penalty=$("dense").checked?null:scalar("penalty");
  const report=await api("optimize",{...request(),penalty});
  applied={...applied,continuation:"lines",...report.winner.settings,cycles:report.cycles};
  controls(config,applied);cursor=2+4*report.cycles;$("map").value="orders";
  await view(true,true);
  const summary=q=>pct(q.coverage)+" / "+pct(q.precision);
  $("scores").textContent=(penalty===null?"Coverage only":"Wrong-cell penalty "+penalty+"×")+
   "\nFilled / provisional correct\nCalibration "+summary(report.winner.calibration)+
   "\nHeld out "+summary(report.withheld)+"\nFull field "+summary(report.full);
 })
};
$("rowExample").onclick=()=>{
 stop();task("Building detector lines…",async()=>{
  config={...defaults,scene:"cylinder"};applied={...rules,continuation:"lines"};
  controls(config,applied);cursor=0;ray=429;selected=-1;
  setRange("height",-46.25);setRange("depth",124);$("proj").value="mosaic";$("layer").value="assigned";
  $("map").value="orders";$("snap").checked=false;$("truth").checked=false;
  await view(true,true)
 })
};
$("six").onclick=()=>{
 stop();task("Enumerating orders…",async()=>{
  config={...defaults,scene:"cylinder"};applied={...rules,continuation:"orders",cycles:24};
  controls(config,applied);cursor=0;ray=2521;selected=-1;
  setRange("height",14.5);setRange("depth",80);$("proj").value="mosaic";$("layer").value="inclined";
  $("map").value="orders";$("snap").checked=false;$("truth").checked=false;
  await view(true,true)
 })
};
$("sceneForm").onsubmit=e=>{e.preventDefault();build()};
$("rulesForm").onsubmit=e=>{e.preventDefault();stop();task("Rebuilding links…",async()=>{applied=readControls(rules,true);cursor=0;await view(true)})};
$("defaults").onclick=()=>{$("proj").value="mosaic";$("layer").value="inclined";$("map").value="placements";$("truth").checked=false;$("snap").checked=false;setRange("thickness",.5);build(true)};
$("next").onclick=()=>{stop();go(cursor+1)};
$("finish").onclick=()=>{stop();go(162)};
$("undo").onclick=()=>{stop();go(cursor-1)};
$("round").onclick=()=>{stop();go(Math.max(2,cursor)+4)};
$("reset").onclick=()=>{stop();go(0)};
$("auto").onclick=async()=>{
 if(auto){stop();return}if(working)return;
 auto=true;$("auto").textContent="Ⅱ Pause";
 while(auto&&!state.done){await go(cursor+1);await new Promise(resolve=>setTimeout(resolve,550))}
 stop()
};
$("save").onclick=()=>{stop();task("Saving…",async()=>{
 const r=await api("save",request());await sessions();$("sessions").options[0].text="Saved · "+r.name.slice(9,15)+" UTC"
})};
$("sessions").onchange=()=>{stop();task("Replaying decisions…",async()=>{
 const id=$("sessions").value;if(!id)return;restore(await api("load",{name:id}));await view(true,true);$("sessions").value="";
})};
$("help").onclick=()=>$("guide").showModal();$("close").onclick=()=>$("guide").close();
$("truth").onchange=()=>task("Updating section…",()=>view());
$("showPlates").onchange=()=>drawVolume();
$("home").onclick=()=>{angle=-.62;elev=.42;drawVolume()};
for(const k of modes)$(k).onchange=()=>render();
function sheetChange(){
 if($("snap").checked)setRange("height",Math.round(scalar("height")/5)*5);
 if(["inclined","assigned","multiplicity"].includes($("layer").value))$("layer").value="mosaic";
 const hitD=(scalar("height")*scene.c-scene.v[py])/scene.s;
 if(Math.abs(hitD)<=50)setRange("depth",Math.round(hitD/.625+79.5));
 task("Scanning sheet…",()=>view(false,true))
}
$("height").onchange=$("snap").onchange=$("thickness").onchange=sheetChange;
$("depth").onchange=()=>task("Selecting depth…",()=>view());
function centerSheet(){
 const h=(scene.v[py]+scene.s*scene.d[scalar("depth")])/scene.c;
 setRange("height",clamp(h,-50,50));sheetChange()
}
$("follow").onclick=centerSheet;
function choose(x,y,follow=true){
 if(working)return;
 const [ny,nx]=scene.shape;stop();px=clamp(x,0,nx-1);py=clamp(y,0,ny-1);
 ray=py*nx+px;selected=-1;
 if(follow){
  let h=scene.v[py]/scene.c;if($("snap").checked)h=Math.round(h/5)*5;
  setRange("height",clamp(h,-50,50));
  const d=(scene.c*scalar("height")-scene.v[py])/scene.s;
  setRange("depth",clamp(Math.round(d/.625+79.5),0,159))
 }
 task("Inspecting ray…",()=>view(false,follow))
}
$("projection").onkeydown=e=>{
 const delta={ArrowUp:[0,1],ArrowDown:[0,-1],ArrowRight:[1,0],ArrowLeft:[-1,0]}[e.key];
 if(delta){e.preventDefault();choose(px+delta[0],py+delta[1])}
};
function pickPeak(id){selected=id;render()}
const peak=()=>info.peaks.find(p=>p.id===selected);
function color(phi,mu){
 if(!phi)return [16,35,56];
 const j=3*(clamp(Math.floor((phi-1.5)*255/4),0,255)*256+clamp(Math.floor((mu-10.45)*255/3.9),0,255));
 return [key[j],key[j+1],key[j+2]]
}
function parent(k){return k===-2?[16,35,56]:k===-1?[109,125,144]:color(...scene.centers[k])}
const palette=[[16,35,56],[43,77,125],[25,142,152],[97,209,170],[255,219,128]];
function heat(t){
 const z=clamp(t,0,1)*4,i=Math.min(3,Math.floor(z));
 return palette[i].map((v,k)=>v+(palette[i+1][k]-v)*(z-i))
}
function ctx(id){
 const c=$(id),d=window.devicePixelRatio||1,w=c.clientWidth,h=c.clientHeight;
 c.width=Math.round(w*d);c.height=Math.round(h*d);
 const g=c.getContext("2d");g.scale(d,d);g.font="11px Segoe UI";g.textBaseline="middle";
 return {c,g,w,h}
}
function line(g,x,y,a,b,col,weight=1){
 g.strokeStyle=col;g.lineWidth=weight;g.beginPath();g.moveTo(x,y);g.lineTo(a,b);g.stroke()
}
function text(g,x,y,msg,col=pale,align="center"){
 g.fillStyle=col;g.textAlign=align;g.fillText(msg,x,y)
}
function plot(id,nx,ny,rgb,limits,xname,yname,click,square=false){
 const {c,g,w,h}=ctx(id),[x0,x1,y0,y1]=limits;
 let width=w-47,height=h-43;
 if(square){let scale=Math.min(width/(x1-x0),height/(y1-y0));width=(x1-x0)*scale;height=(y1-y0)*scale}
 const left=34+(w-45-width)/2,top=14+(h-43-height)/2;
 const cv=document.createElement("canvas");cv.width=nx;cv.height=ny;
 const temp=cv.getContext("2d"),img=temp.createImageData(nx,ny);
 for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
  const k=4*((ny-1-j)*nx+i),p=rgb(i,j,j*nx+i);
  img.data[k]=p[0];img.data[k+1]=p[1];img.data[k+2]=p[2];img.data[k+3]=255
 }
 temp.putImageData(img,0,0);g.imageSmoothingEnabled=false;g.drawImage(cv,left,top,width,height);
 const X=x=>left+width*(x-x0)/(x1-x0),Y=y=>top+height-height*(y-y0)/(y1-y0);
 g.strokeStyle="#658096";g.strokeRect(left,top,width,height);
 const label=x=>Number(x.toFixed(1));
 for(const q of [.1,.5,.9]){
  const nice=(a,b)=>Math.round((a+q*(b-a))/(b-a>=90?10:b-a>=20?5:.1))*(b-a>=90?10:b-a>=20?5:.1);
  const x=nice(x0,x1),y=nice(y0,y1);
  text(g,X(x),top+height+10,label(x));text(g,left-4,Y(y),label(y),pale,"right")
 }
 text(g,left+width/2,h-7,xname);text(g,5,7,yname,pale,"left");
 c.onclick=click?e=>{
  const a=(e.offsetX-left)/width,b=1-(e.offsetY-top)/height;
  if(a>=0&&a<1&&b>=0&&b<1&&!working)click(Math.floor(a*nx),Math.floor(b*ny),x0+a*(x1-x0),y0+b*(y1-y0))
 }:null;
 return {g,X,Y,left,top,width,height}
}
function cross(p,x,y){
 const {g,X,Y,left,top,width,height}=p;
 if(Y(y)<top||Y(y)>top+height)return;
 line(g,X(x),top,X(x),top+height,"#ffbc63a1");line(g,left,Y(y),left+width,Y(y),"#ffbc63a1");
 g.strokeStyle=orange;g.lineWidth=2;g.beginPath();g.arc(X(x),Y(y),5,0,Math.PI*2);g.stroke()
}
function max(a){return a.reduce((m,v)=>Math.max(m,v),0)}
function drawMaps(){
 const {u,v,d,pitch,shape:[ny,nx],c,s}=scene, U=u[px],V=v[py],H=scalar("height"),D=d[scalar("depth")];
 const limits=[u[0]-pitch/2,u[nx-1]+pitch/2,v[0]-pitch/2,v[ny-1]+pitch/2];
 const which=$("proj").value, a=scene[which],members=peak()?.members?new Set(decode(peak().members,Uint32Array)):new Set();
 const upper=a?max(a):1;
 const p=plot("projection",nx,ny,(x,y,i)=>which==="track"?(members.has(i)?[55,225,196]:[16,35,56]):
  ["mosaic","com"].includes(which)?color(a[2*i],a[2*i+1]):heat(a[i]/(upper||1)),limits,"U (µm)","v (µm)",(x,y)=>choose(x,y),true);
 cross(p,U,V);
 $("coord").textContent="U "+U.toFixed(2)+"  ·  v "+V.toFixed(2)+" µm"+(["intensity","count"].includes(which)?" · "+Math.round(a[ray]):"");
 const mode=$("layer").value,di=(H*c-V)/s,ii=Math.round(di/.625+79.5);
 const intersects=ii>=0&&ii<160&&info.inclined[px*160+ii]!==-2;
 $("heightHint").textContent="H "+H.toFixed(2)+" µm";
 if(["inclined","assigned","multiplicity"].includes(mode)){
  const hi=max(info.multiplicity)||1;
  const q=plot("layerMap",nx,160,(x,y)=>{
   const idx=x*160+y,t=info.inclined[idx];
   if(mode==="inclined"||t<0)return parent(t);
   if(mode==="multiplicity")return heat(info.multiplicity[idx]/hi);
   return info.assigned[idx*2]?color(info.assigned[idx*2],info.assigned[idx*2+1]):[26,50,72]
  },[...limits.slice(0,2),-50,50],"U (µm)","D (µm)",(x,y)=>{
   setRange("depth",y);px=x;ray=py*nx+px;selected=-1;
   let h=(V+scene.s*d[y])/scene.c;if($("snap").checked)h=5*Math.round(h/5);
   setRange("height",clamp(h,-50,50));task("Updating gauge…",()=>view(false,true))
  },true);
  cross(q,U,D);
  const L=q.X(U-pitch/2),R=q.X(U+pitch/2);
  for(const xx of [L,R])line(q.g,xx,q.top,xx,q.top+q.height,orange,1.4);
  if(Math.abs(di)<50)line(q.g,q.left,q.Y(di),q.left+q.width,q.Y(di),cyan,2);
  const title=mode==="inclined"?"True section":mode==="assigned"?"Provisional":"0–"+hi+" candidates";
  $("hit").textContent=title+" · "+(intersects?"sheet at D "+di.toFixed(1)+" µm":"sheet misses center ray")
 }else{
  const data=sheet[mode],limit=max(data)||1;
  const q=plot("layerMap",nx,ny,(x,y,i)=>mode==="mosaic"?color(data[2*i],data[2*i+1]):heat(data[i]/limit),
   limits,"U (µm)","v (µm)",(x,y)=>choose(x,y,false),true);
  cross(q,U,V);
  $("hit").textContent=(intersects?"D "+di.toFixed(1)+" µm":"Outside center ray")+" · "+sheet.count[ray]+" eligible";
 }
 const k=$("map").value,m=state.maps[k],hi=max(m);
 const z=plot("candidate",nx,ny,(x,y,i)=>state.maps.conflict[i]?[255,117,92]:heat(m[i]/(hi||1)),
  limits,"U (µm)","v (µm)",(x,y)=>choose(x,y),true);
 cross(z,U,V);
 $("range").innerHTML="0 <span style='width:34%;height:8px;border-radius:3px;background:linear-gradient(90deg,#102338,#2b4d7d,#198e98,#61d1aa,#ffdb80)'></span> "+hi+" · selected "+m[ray];
 const toRow=(z,depth)=>Math.round((z*c-depth*s-v[0])/pitch);
 const sec=plot("section",160,200,(x,y)=>{
  const row=toRow(-50+(y+.5)/2,d[x]);
  if(row<0||row>=ny)return [16,35,56];
  const l=info.section[row*160+x];
  return l<0||$("truth").checked?parent(l):[36,97,118]
 },[-50,50,-50,50],"D (µm)","H (µm)",(x,y,depth,z)=>{
  const row=toRow(z,d[x]);if(row<0||row>=ny)return;
  setRange("depth",x);choose(px,row,false)
 });
 const {g,X,Y}=sec,yg=depth=>Y((V+depth*s)/c);
 g.save();g.beginPath();g.rect(sec.left,sec.top,sec.width,sec.height);g.clip();
 line(g,X(-50),yg(-50),X(50),yg(50),orange,2);
 for(let j=0;j<160;j++)if(peak()?.live[j])line(g,X(d[j]-.32),yg(d[j]-.32),X(d[j]+.32),yg(d[j]+.32),"white",4);
 line(g,X(-50),Y(H),X(50),Y(H),cyan,Math.max(2,sec.height*scalar("thickness")/100));
 line(g,X(D),sec.top,X(D),sec.top+sec.height,orange);g.restore();
 const strip=ctx("strips"),x0=73,w=strip.w-x0-9;
 const candidates=info.peaks.filter(o=>o.track>=0);
 ["Material","Peak","Count"].forEach((name,i)=>text(strip.g,6,15+i*25,name,pale,"left"));
 let here=0;
 for(let j=0;j<160;j++){
  const t=info.inclined[px*160+j],count=candidates.filter(o=>o.live[j]).length;
  if(j===scalar("depth"))here=count;
  [t===-2?dark:t<0?"#8696a8":"#289d98",peak()?.live[j]?"white":"#1b3449","rgb("+heat(count/Math.max(1,candidates.length))+")"].forEach((col,i)=>{
   strip.g.fillStyle=col;strip.g.fillRect(x0+w*j/160,8+i*25,w/160+.4,14)
  })
 }
 const dx=x0+w*(scalar("depth")+.5)/160;line(strip.g,dx,3,dx,79,orange,2);
 $("depthHint").textContent="H "+((V+s*D)/c).toFixed(2)+" µm · "+here+" candidates here · teal β / gray α";
}
function observations(){
 const list=info.peaks,sel=peak(),maxI=max(info.signal)||1;
 const lim=[10.4,14.4,1.45,5.55];
 const p=plot("profile",40,41,(x,y,i)=>heat(Math.sqrt(Math.max(0,info.signal[i])/maxI)),lim,"µ (°)","φ (°)",(x,y,mu,phi)=>{
  if(!list.length)return;
  const nearest=[...list].sort((a,b)=>dist(a)-dist(b))[0];function dist(a){return Math.hypot(a.center[0]-phi,a.center[1]-mu)}
  pickPeak(nearest.id)
 });
 for(const o of list){
  const [phi,mu]=o.center,g=p.g;
  g.strokeStyle=o===sel?orange:o.track<0?"#94a3b8":"white";g.lineWidth=o===sel?2:1;
  g.beginPath();g.arc(p.X(mu),p.Y(phi),o===sel?7:o.track<0?2:4,0,7);g.stroke()
 }
 const k=plot("key",100,100,(x,y)=>color(1.5+y/99*4,10.45+x/99*3.9),[10.45,14.35,1.5,5.5],"µ°","φ°");
 if(sel)cross(k,sel.center[1],sel.center[0]);
 $("profileInfo").textContent="0–"+maxI.toFixed(1)+" counts · √ scale";
 $("peaks").replaceChildren();
 for(const o of list){
  const tr=document.createElement("tr"),[phi,mu]=o.center;
  tr.className=(o===sel?"on ":"")+(o.track<0?"dim":"");
  tr.innerHTML="<td><i style='background:rgb("+color(phi,mu)+")'></i>"+o.id+"</td>"+
    [mu.toFixed(3),phi.toFixed(3),Math.round(o.integral),Math.round(o.lower),o.track<0?"—":o.track,o.size].map(x=>"<td>"+x+"</td>").join("");
  tr.onclick=()=>pickPeak(o.id);$("peaks").append(tr)
 }
 const dirs=["+U","−U","+v","−v"].filter((x,i)=>sel?.provenance&(1<<i)).join(" ");
 $("peakInfo").textContent=!sel?"No above-threshold domains here.":sel.track<0?"Ineligible · small domain or angular boundary":
  (sel.seed?"Seed candidate · ":"")+(sel.reached?"Reached "+dirs:"Unreached")+" · "+sel.live.reduce((a,b)=>a+b,0)+" possible depth cells"+(info.conflict?" · conflict protected":"");
 $("site").textContent="Pixel "+px+", "+py+" · "+scene.count[ray]+" eligible";
}
function drawVolume(){
 if(!scene)return;
 const {g,w,h}=ctx("volume"),c=Math.cos(angle),s=Math.sin(angle),a=Math.cos(elev),b=Math.sin(elev),scale=Math.min(w,h)/159;
 const H=scalar("height"),U=scene.u[px],V=scene.v[py],slab=["slab","weak"].includes(config.scene);
 function project([d,u,z]){
  return [w/2+scale*(u*c+d*s),h/2-scale*(z*a-(d*c-u*s)*b)]
 }
 function path(points,stroke,width=1,fill=null){
  g.beginPath();points.map(project).forEach(([x,y],i)=>i?g.lineTo(x,y):g.moveTo(x,y));
  if(fill){g.fillStyle=fill;g.fill()}
  if(stroke){g.strokeStyle=stroke;g.lineWidth=width;g.stroke()}
 }
 function outline(z){
  return slab?[[-45,-50,z],[-45,50,z],[45,50,z],[45,-50,z],[-45,-50,z]]:
   Array.from({length:81},(_,j)=>[50*Math.cos(j*Math.PI/40),50*Math.sin(j*Math.PI/40),z])
 }
 for(const z of [-50,50])path(outline(z),"#85acbd",1,"#42668328");
 const edge=outline(0);
 for(let j=0;j<edge.length-1;j+=slab?1:10){
  const [d,u]=edge[j];path([[d,u,-50],[d,u,50]],"#7393a566")
 }
 if($("showPlates").checked&&scene.axes.length){
  const [n,t,l]=scene.axes;
  for(const [lo,hi,start,end] of scene.plates){
   if(lo>71||hi< -71)continue;
   for(let q=lo;q<hi;q+=Math.max(1.5,(hi-lo)/4)){
    g.fillStyle="#b5cde335";
    for(let x=start;x<end;x+=2.5)for(let y=-70;y<70;y+=2.5){
     const d=q*n[0]+x*t[0]+y*l[0],u=q*n[1]+x*t[1]+y*l[1],z=q*n[2]+x*t[2]+y*l[2];
     if(d*d+u*u>2500||Math.abs(z)>50)continue;
     const [X,Y]=project([d,u,z]);g.fillRect(X,Y,scale*1.55,scale*1.55)
    }
   }
  }
 }
 path(outline(H),cyan,1.2,"#27c8ba38");
 const point=d=>[d,U,(V+d*scene.s)/scene.c];
 path([point(-56),point(56)],orange,1);
 for(let i=0;i<160;i++)if(info.inclined[px*160+i]!==-2){
  path([point(scene.d[i]-.32),point(scene.d[i]+.32)],peak()?.live[i]?"white":orange,4)
 }
 const [x,y]=project(point(scene.d[scalar("depth")]));
 g.beginPath();g.arc(x,y,4,0,7);g.fillStyle=orange;g.fill();
 for(const [p,label] of [[[60,0,0],"D"],[[0,60,0],"U"],[[0,0,62],"H"]]){
  const [i,j]=project(p);text(g,i,j,label,"#fff")
 }
 text(g,9,h-12,slab?"90 µm slab · schematic ends":"Ø 100 µm",pale,"left")
}
$("volume").onpointerdown=e=>{
 let x=e.clientX,y=e.clientY;
 e.target.setPointerCapture(e.pointerId);
 e.target.onpointermove=t=>{angle+=(t.clientX-x)/110;elev=clamp(elev+(t.clientY-y)/110,-1.4,1.4);x=t.clientX;y=t.clientY;drawVolume()};
 e.target.onlostpointercapture=()=>{e.target.onpointermove=null}
};
function drawOrders(){
 const o=info.order;
 $("orderPanel").hidden=!o;$("map").options[0].hidden=!o;
 if(!o){if($("map").value==="orders")$("map").value="placements";return}
 $("orderCount").textContent=o.skipped?"Outside model":o.count+" orders · pixel "+px+", "+py+(info.conflict?" · excluded from sweeps":"");
 $("lineInfo").hidden=!o.costs;
 if(o.costs){
  const ranks=o.options.slice(0,3).map((v,i)=>"#"+v.join(" → #")+"  (+"+o.costs[i].toFixed(2)+")");
  $("lineInfo").textContent="Lowest costs · µm equivalent · retain ≤ "+o.margin+"\n"+ranks.join("   /   ")+
   (o.trace.length?"\nRetained after each pass · "+o.trace.join(" → "):"");
 }
 $("bars").replaceChildren();$("legend").replaceChildren();
 if(!o.count)return;
 const lookup=new Map();
 o.ids.forEach((id,i)=>{
  const p=info.peaks.find(t=>t.id===id),rgb="rgb("+color(...p.center)+")";
  lookup.set(id,{rgb,length:o.lengths[i]});
  const label=document.createElement("span");label.style.borderColor=rgb;
  label.textContent="#"+id+" · "+o.lengths[i].toFixed(2)+" µm";$("legend").append(label)
 });
 for(const example of o.examples){
  const row=document.createElement("div");
  for(const id of example){
   const p=lookup.get(id),el=document.createElement("button");
   el.style.background=p.rgb;el.style.flex=p.length+" 1 0";el.textContent=id;el.title="#"+id+" · "+p.length.toFixed(2)+" µm";
   if(selected===id)el.className="chosen";
   el.onclick=()=>{if(!working){const pos=$("bars").scrollTop;pickPeak(id);$("bars").scrollTop=pos}};
   row.append(el)
  }
  $("bars").append(row)
 }
}
function render(){
 if(!scene)return;
 px=ray%scene.shape[1];py=Math.floor(ray/scene.shape[1]);
 $("dims").textContent=scene.shape[1]+" × "+scene.shape[0];$("step").textContent="Step "+cursor;
 $("remaining").textContent=fmt(state.remaining);$("reached").textContent=fmt(state.reached)+" / "+fmt(scene.total);$("conflicts").textContent=fmt(state.conflicts);
 const q=state.quality;
 $("filled").textContent=pct(q.coverage);$("precision").textContent=pct(q.precision);
 $("precision").title=fmt(q.correct)+" correct of "+fmt(q.filled)+" filled · "+pct(q.recovery)+" of all β cells";
 $("conflicts").title=applied.continuation==="lines"?"Soft costs allow disagreement. No hard exclusions.":"Excluded rays";
 $("rounds").textContent=state.done?"Stopped":"Round "+Math.max(0,Math.ceil((cursor-2)/4));
 $("last").textContent=state.history.at(-1)?.label||(info.order?"All orders visible. Step to initialize or Finish to propagate.":"Ready. Step to identify provisional seeds.");
 $("deductions").textContent=fmt(state.provisional)+" / "+fmt(state.material)+" β cells provisional";
 $("log").replaceChildren();
 for(const [i,r] of state.history.entries()){
  const el=document.createElement("div");
  const change=info.order?fmt(Math.abs(r.removed))+(r.removed<0?" net orders restored":" net orders removed"):"+"+r.added+" reached · −"+fmt(r.removed)+" pairs";
  const detail=r.reopened===undefined?change+" · "+r.rollback+" conflicts":fmt(r.dropped)+" dropped · "+fmt(r.reopened)+" reopened";
  el.innerHTML=(i+1)+". "+r.label+"<small>"+detail+"</small>";
  $("log").prepend(el)
 }
 $("origin").textContent=(scene.frozen?"Archived B observation":"Custom preview · 2 × 2 subrays")+" · "+scene.tracks+" tracks · σ "+scene.sigma.toFixed(2);
 $("caption").textContent="2θ "+scene.beta.toFixed(5)+"°  /  pitch "+scene.pitch.toFixed(3)+" µm  /  D step 0.625 µm  /  ideal horizontal sheet · "+sheet.exposure.toFixed(2)+"× detection exposure  /  orange gauge · teal sheet · white selected support";
 drawOrders();drawMaps();drawVolume();observations()
}
window.addEventListener("resize",()=>{if(scene)render()});
task("Loading calibrated grid…",async()=>{
 const init=await api("init");defaults=init.defaults;rules=init.rules;key=decode(init.key);
 config=defaults;applied=rules;controls(config,applied);ray=35*58+33;
 setRange("height",0);setRange("thickness",.5);setRange("depth",80);await sessions();await view(true,true)
});
