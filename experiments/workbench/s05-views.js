"use strict";
function createInspector(startRun){
 const el=id=>document.getElementById(id), num=id=>+el(id).value, val=id=>el(id).value;
 const text=(id,t)=>el(id).textContent=t, fmt=x=>x.toLocaleString("en-US");
 const dec=(s,T=Uint8Array)=>new T(Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer);
 const clamp=(x,a,b)=>Math.max(a,Math.min(b,x)),seq=n=>Array.from({length:n},(_,k)=>k);
 const dark="#11253a",gray="#687c91",amber="#ffb347",aqua="#56f3df",pale="#c3d2df";
 const rayAt=(x,y)=>(y-88)*252+x-2, xy=r=>[r%252+2,88+Math.floor(r/252)];
 const valid=r=>r>=0&&r<6300, count=r=>A.start[r+1]-A.start[r];
 const offset=(r,d)=>d<A.first[r]||d>=A.first[r]+A.length[r]?-1:A.offset[r]+d-A.first[r];
 const peak=()=>detail.peaks.find(p=>p.id===selectedPeak);
 let A,F,detail,log,run,ray=3147,step=12,selectedPeak=-1,choice=-1,sheetData,sheetNo;
 let pending=false,auto=false,yaw=-.62,elev=.44,restore=null,frameId="",serial=0;
 const modes=["proj","map","inclined","layerMap","filter","pctMap","sectionMode"];
 function prepare(a){
  A=a;for(const k of ["angle","total","com","grid","gray","edge"])A[k]=dec(a[k],Float32Array);
  for(const k of ["start","track","dominant"])A[k]=dec(a[k],Int32Array);
  for(const k of ["key","first","length"])A[k]=dec(a[k]);
  A.offset=new Int32Array(6301);
  for(let r=0;r<6300;r++)A.offset[r+1]=A.offset[r]+A.length[r];
 }
 function unpack(f){
  F=f;for(const k of ["counts","pairs","supported"])F[k]=dec(f[k],Uint16Array);
  F.owner=dec(f.owner,Int32Array);F.multi=dec(f.multi);F.available=dec(f.available);
  F.assigned=new Uint16Array(6300);F.places=new Uint16Array(6300);
  for(let r=0;r<6300;r++)for(let j=A.offset[r];j<A.offset[r+1];j++){
   F.assigned[r]+=F.owner[j]>=0;F.places[r]+=F.multi[j]
  }
 }
 function stop(){auto=false;text("auto","Play")}
 async function load(r=ray,k=step,sheet=num("sheet"),newRun=null){
  if(!valid(r)||!run&&!newRun)return;
  const token=++serial, experiment=newRun||run;
  const {layers,strength,cut}=experiment;
  const signature=JSON.stringify([layers,strength,k,cut]);
  pending=true;
  const request={layers,strength,cut,step:k,ray:r,sheet,overview:!A,scan:sheetNo!==sheet,frame:signature!==frameId};
  try{
   const res=await fetch("/s05/view",{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(request)});
   const data=await res.json();if(token!==serial)return;
   if(!res.ok)throw Error(data.error||"S05 view unavailable");
   if(data.overview)prepare(data.overview);
   if(data.frame){unpack(data.frame);frameId=signature}
   if(data.sheet){sheetData=data.sheet;sheetNo=sheet}
   if(ray!==r)selectedPeak=-1;
   detail=data.detail;log=data.log;step=data.step;ray=r;run=experiment;choice=detail.retained[0]??-1;
   el("sheet").value=sheet;el("pass").value=step;el("pass").max=log.length-1;
   if(restore){selectedPeak=restore.peak;choice=detail.orders[restore.order]?restore.order:choice;restore=null}
   if(!peak())selectedPeak=[...detail.peaks].sort((a,b)=>(b.index>=0)-(a.index>=0)||b.area-a.area)[0]?.id??-1;
   el("orderList").scrollTop=0;el("matchTable").scrollTop=0;
   text("note","");render()
  }catch(e){stop();text("note",e.message)}
  finally{if(token===serial)pending=false}
 }
 function open(result){
  stop();
  return load(restore?.ray??ray,restore?.step??12,restore?.sheet??num("sheet"),result)
 }
 function color(phi,mu){
  if(!phi)return dark;
  const i=3*(256*clamp(Math.floor((phi-1.5)*255/4),0,255)+clamp(Math.floor((mu-10.45)*255/3.9),0,255));
  return "rgb("+A.key[i]+","+A.key[i+1]+","+A.key[i+2]+")"
 }
 const angleColor=i=>i>=0?color(A.angle[i*2],A.angle[i*2+1]):dark;
 const ramp=seq(256).map(i=>{
  const c=[[17,37,58],[39,77,128],[14,139,151],[80,211,170],[255,221,119]];
  const t=i*4/255,k=Math.min(3,Math.floor(t));return "rgb("+c[k].map((x,j)=>Math.round(x+(c[k+1][j]-x)*(t-k))).join(",")+")"
 });
 const heat=(x,max)=>ramp[Math.round(255*Math.sqrt(clamp(x/(max||1),0,1)))];
 function canvas(id){
  const e=el(id),w=e.clientWidth,h=e.clientHeight,ratio=Math.min(2,window.devicePixelRatio||1);
  e.width=Math.round(w*ratio);e.height=Math.round(h*ratio);
  const g=e.getContext("2d");g.scale(ratio,ratio);g.fillStyle=dark;g.fillRect(0,0,w,h);
  return {g,w,h,e}
 }
 function line(g,x,y,X,Y,c=amber,width=1){
  g.beginPath();g.moveTo(x,y);g.lineTo(X,Y);g.strokeStyle=c;g.lineWidth=width;g.stroke()
 }
 function label(g,x,y,str,c=pale,align="center"){
  g.fillStyle=c;g.font="11px system-ui";g.textAlign=align;g.textBaseline="middle";g.fillText(str,x,y)
 }
 // Axes run between inclusive pixel centers. The same transform drives picking.
 function plot(id,x0,x1,y0,y1,draw,click,xname,yname){
  const {g,w,h,e}=canvas(id),l=36,t=9,r=w-9,b=h-27;
  const nx=x1-x0+1,ny=Math.abs(y1-y0)+1,sy=Math.sign(y1-y0);
  const dx=(r-l)/nx,dy=(b-t)/ny,X=x=>l+(x-x0+.5)*dx,Y=y=>t+((y-y0)*sy+.5)*dy;
  let prev="";
  for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
   const c=draw(x0+i,y0+sy*j);
   if(!c||c===dark)continue;
   if(c!==prev){g.fillStyle=c;prev=c}
   g.fillRect(l+i*dx,t+j*dy,dx+.35,dy+.35)
  }
  g.strokeStyle="#425c72";g.strokeRect(l,t,r-l,b-t);
  for(const x of [x0,x1])label(g,X(x),b+13,x,pale,x===x0?"left":"right");
  label(g,(r+l)/2,b+13,xname);
  for(const y of [y0,y1])label(g,l-5,Y(y),y,pale,"right");
  g.save();g.translate(10,(t+b)/2);g.rotate(-Math.PI/2);label(g,0,0,yname);g.restore();
  e.onclick=click?ev=>{
   if(pending)return;
   const x=Math.floor((ev.offsetX-l)/dx),y=Math.floor((ev.offsetY-t)/dy);
   if(x>=0&&x<nx&&y>=0&&y<ny){stop();click(x0+x,y0+y*sy)}
  }:null;
  return {g,X,Y,l,t,r,b,dx,dy}
 }
 function cross(q,x,y,c=amber){
  const {g,X,Y,l,t,r,b}=q,u=X(x),v=Y(y);
  if(u<l||u>r||v<t||v>b)return;
  line(g,l,v,r,v,c,.9);line(g,u,t,u,b,c,.9);
  g.lineWidth=1.5;g.strokeStyle="#fff";g.strokeRect(u-4,v-4,8,8)
 }
 const pos=()=>xy(ray), depth=()=>num("depth");
 function visit(x,y,d){
  if(x<2||x>253||y<88||y>112)return;
  if(d!=null)el("depth").value=d;
  if(x<69||x>178)el("full").checked=true;
  const r=rayAt(x,y);
  if(r===ray)render();else load(r)
 }
 function tracked(r){
  const track=peak()?.track;
  if(!(track>=0))return false;
  for(let i=A.start[r];i<A.start[r+1];i++)if(A.track[i]===track)return true;
  return false
 }
 function maps(){
  const [x,y]=pos(),mode=val("proj"),kind=val("map"),[x0,x1]=el("full").checked?[2,253]:[69,178];
  const mx=mode==="total"?Math.max(...A.total):11;
  const p=plot("projection",x0,x1,88,112,(u,v)=>{
   const r=rayAt(u,v);
   if(mode==="track")return tracked(r)?aqua:count(r)?"#33465b":dark;
   if(mode==="dom")return angleColor(A.dominant[r]);
   if(mode==="com")return color(A.com[r*2],A.com[r*2+1]);
   return heat(mode==="total"?A.total[r]:count(r),mx)
  },(x,y)=>visit(x,y),"TF57 column","Row");
  cross(p,x,y);
  text("projectionInfo",count(ray)+" eligible · "+detail.peaks.length+" observed · "+fmt(Math.round(A.total[ray]))+" counts · click or use arrow keys");
  const data=kind==="candidates"?seq(6300).map(r=>F.multi[offset(r,depth())]??0):
   kind==="fraction"?seq(6300).map(r=>A.length[r]?100*F.assigned[r]/A.length[r]:0):F[kind];
  const hi=kind==="fraction"?100:Math.max(...data);
  const q=plot("candidate",x0,x1,88,112,(u,v)=>{
   const r=rayAt(u,v);
   return data[r]?heat(data[r],hi):count(r)?"#172f46":dark
  },(x,y)=>visit(x,y),"TF57 column","Row");
  cross(q,x,y);
  el("mapInfo").innerHTML='<span style="display:inline-block;width:78px;height:8px;background:linear-gradient(90deg,#11253a,#2788a0,#50d3aa,#ffdd77)"></span> 0–'+hi+' · √ scale · selected <b>'+Number(data[ray].toFixed(1))+(kind==="fraction"?"%":"")+'</b> · '+F.assigned[ray]+'/'+A.length[ray]+' bins filled';
 }
 // Invert registered TF57 coordinates at fixed native depth. H is relative to L30.
 function height(x,y,d){
  const [cx,cy,sx,sy,dx,dy,tilt,skew]=A.cc,v=(2*d+549-1.5)/4-127.5;
  return (y-cy-v*sy-skew*(x-cx-v*tilt)/sx)/(dy-skew*dx/sx)-A.heights[30]
 }
 function atHeight(x,y,h){
  const [cx,cy,sx,sy,dx,dy,tilt,skew]=A.cc,z=h+A.heights[30];
  const v=(y-cy-z*dy-skew*(x-cx-z*dx)/sx)/(sy-skew*tilt/sx);
  return [127.5+(x-cx-v*tilt-z*dx)/sx,127.5+v]
 }
 const sheetH=()=>A.heights[sheetNo]-A.heights[30];
 const rowAt=(x,d,h)=>Math.round(100+(h-height(x,100,d))/(height(x,101,d)-height(x,100,d)));
 const excluded="#854c43",grayRamp=seq(256).map(i=>"rgb("+i+","+i+","+i+")");
 const pctCut=()=>run.cut>0?run.cut:.5;
 function tomography(j,mode){
  if(j<0)return dark;
  if(mode==="score")return ramp[Math.round(clamp(A.edge[j],0,1)*255)];
  if(mode==="mask")return A.edge[j]>=pctCut()?"#61d7c4":excluded;
  const intensity=clamp(Math.round((A.gray[j]-17.25)*255/35.5),0,255);
  if(mode==="overlay"&&F.owner[j]>=0)return angleColor(F.owner[j]);
  return grayRamp[intensity]
 }
 function binColor(r,d,mode){
  const j=offset(r,d);
  if(j<0)return dark;
  if(["gray","overlay","score"].includes(mode))return tomography(j,mode);
  if(!F.available[j])return excluded;
  if(mode==="multi")return heat(F.multi[j],11);
  if(mode==="track")return peak()?.track>=0&&F.owner[j]>=0&&A.track[F.owner[j]]===peak().track?aqua:"#314660";
  return F.owner[j]>=0?angleColor(F.owner[j]):gray
 }
 function sections(){
  const [x,y]=pos(),d=depth(),h=sheetH(),[lx,ly]=atHeight(x,y,h),level=(4*ly+1.5-549)/2;
  const [x0,x1]=el("full").checked?[2,253]:[69,178];
  const q=plot("gauge",x0,x1,0,100,(u,v)=>binColor(rayAt(u,y),v,val("inclined")),
   (u,v)=>visit(u,y,v),"TF57 column","D bin");
  if(level>=0&&level<=100)line(q.g,q.l,q.Y(level),q.r,q.Y(level),aqua,1.6);
  cross(q,x,d);
  q.g.fillStyle="white";
  for(const v of peak()?.live||[])q.g.fillRect(q.X(x)-1.5,q.Y(v)-q.dy/2,3,q.dy+.4);
  text("dLabel",d+" / 100");
  text("gaugeInfo","Row "+y+" · "+(F.multi[offset(ray,d)]??0)+" peaks at D · white = selected peak · teal = sheet");
  const mode=val("pctMap"),threshold=pctCut();
  const grid=plot("pctSlice",x0,x1,0,100,(u,v)=>tomography(offset(rayAt(u,y),v),mode),
   (u,v)=>visit(u,y,v),"TF57 column","D bin");
  if(level>=0&&level<=100)line(grid.g,grid.l,grid.Y(level),grid.r,grid.Y(level),aqua,1.5);
  cross(grid,x,d);
  const ix=offset(ray,d);
  text("pctPoint",ix<0?"Outside envelope":"D "+d+" · gray "+A.gray[ix].toFixed(2)+" · β "+A.edge[ix].toFixed(3)+(F.available[ix]?"":" · excluded"));
  const legend={gray:"17.25 to 52.75 · clipped",score:"Low to high β score",mask:"Teal ≥ "+threshold.toFixed(2)+" · rust below",overlay:"Mosaic on grayscale"};
  const gradient={gray:"#000,#fff",score:"#11253a,#274d80,#0e8b97,#50d3aa,#ffdd77",mask:excluded+" 50%,#61d7c4 50%",overlay:"#000,#fff"};
  el("pctLegend").innerHTML='<span style="display:inline-block;width:62px;height:10px;background:linear-gradient(90deg,'+gradient[mode]+')"></span> '+legend[mode];
  let bins=0,runs=0,previous=false;
  for(let j=A.offset[ray];j<A.offset[ray+1];j++){
   const current=A.edge[j]>=threshold;if(current){bins++;if(!previous)runs++}previous=current
  }
  text("pctInfo",bins+"/"+A.length[ray]+" bins in "+runs+" candidate β runs at "+threshold.toFixed(2)+" · corrected edge score · "+
   (run.cut>0?"mask active":run.cut<0?"weighted path active":"display only inside envelope"));
  const sites=new Map();
  for(const [u,v,phi,mu,area,r,k] of sheetData){
   const i=256*v+u,a=sites.get(i)||{n:0,sum:0,max:0,r,k};
   a.n++;a.sum+=area;if(area>a.max){a.max=area;a.color=color(phi,mu)}
   sites.set(i,a)
  }
  const hi=Math.max(0,...Array.from(sites.values(),a=>a.sum));
  function layerBin(u,v){
   const [cx,cy,sx,sy,dx,dy,tilt,skew]=A.cc,z=A.heights[sheetNo];
   return [Math.round(cx+dx*z+(u-127.5)*sx+(v-127.5)*tilt),
           Math.round(cy+dy*z+(u-127.5)*skew+(v-127.5)*sy),Math.round((4*v+1.5-549)/2)]
  }
  const sheetMode=val("layerMap");
  const m=plot("measured",50,174,137,186,(u,v)=>{
   const a=sites.get(256*v+u);
   if(sheetMode.startsWith("sheet")){
    const [X,Y,D]=layerBin(u,v);
    if(Y<88||Y>112||X<2||X>253)return dark;
    const j=offset(rayAt(X,Y),D);
    if(sheetMode==="sheetConflict")return j<0?dark:a?(A.edge[j]>=threshold?aqua:excluded):"#364b63";
    return tomography(j,sheetMode==="sheetPCT"?"gray":"score")
   }
   if(!a)return dark;
   return sheetMode==="count"?heat(a.n,5):sheetMode==="intensity"?heat(a.sum,hi):a.color
  },(u,v)=>{
   const [X,Y,D]=layerBin(u,v);
   if(Y<88||Y>112){text("note","This layer pixel projects outside rows 88–112.");return}
   visit(X,Y,D)
  },"Layer column","Layer row");
  for(const edge of [87.5,112.5]){
   const v=atHeight(x,edge,h)[1];
   if(v>=137&&v<=186)line(m.g,m.l,m.Y(v),m.r,m.Y(v),aqua)
  }
  cross(m,lx,ly);
  text("sheetLabel",sheetNo+" · "+(sheetNo%2?run.layers.includes(sheetNo)?"prior":"unused":"test"));
  text("sheetInfo","samz "+A.z[sheetNo].toFixed(2)+" µm · "+(level>=0&&level<=100?"ray at D "+level.toFixed(1):"ray outside crop")+(sheetMode==="sheetConflict"?" · layer signal at "+threshold.toFixed(2)+" · teal inside / rust excluded":sheetMode.startsWith("sheet")?" · nearest S05 bins only":" · teal edges bound S05"));
  const s=plot("section",0,100,50,-45,(u,v)=>{
   const row=rowAt(x,u,v);return row>=88&&row<=112?binColor(rayAt(x,row),u,val("sectionMode")):dark
  },(u,v)=>visit(x,rowAt(x,u,v),u),"Depth bin D","H µm");
  line(s.g,s.l,s.Y(h),s.r,s.Y(h),aqua,1.5);
  for(let k=0;k<100;k++){
   const z=height(x,y,k);if(z>49||z< -44)continue;
   line(s.g,s.X(k),s.Y(z),s.X(k+1),s.Y(height(x,y,k+1)),peak()?.live.includes(k)?"#fff":amber,2)
  }
  for(const obs of detail.observations){
   const group=detail.observations.filter(o=>o.sheet===obs.sheet&&o.depth===obs.depth);
   const u=s.X(obs.depth),v=s.Y(A.heights[obs.sheet]-A.heights[30])+8*(group.indexOf(obs)-(group.length-1)/2);
   s.g.fillStyle=color(...obs.angle);s.g.strokeStyle="#fff";s.g.beginPath();s.g.arc(u,v,3.5,0,Math.PI*2);s.g.fill();s.g.stroke()
  }
  cross(s,d,height(x,y,d));
  text("sectionInfo","Column "+x+" · H relative to layer 30 · registered nearest row · dots show measured angles (overlaps offset). Gray = unresolved.");
 }
 function volume(){
  const {g,w,h}=canvas("volume"),[x,y]=pos();
  const a=Math.cos(yaw),b=Math.sin(yaw),c=Math.cos(elev),s=Math.sin(elev);
  const scale=Math.min((w-36)/300,(h-26)/(100+220*Math.abs(s)));
  function project(u,d,z){
   const xx=(u-124)*4*A.dx,dd=(d-50)*2*A.dy;
   return [w/2+scale*(a*xx+b*dd),h/2-scale*(c*z-s*(a*dd-b*xx))]
  }
  const pt=(u,v,d)=>project(u,d,height(u,v,d));
  function edge(p,q,ink,width=1){line(g,...p,...q,ink,width)}
  function polygon(points,stroke,fill){
   g.beginPath();points.forEach(([u,v],i)=>i?g.lineTo(u,v):g.moveTo(u,v));g.closePath();
   g.fillStyle=fill;g.fill();g.strokeStyle=stroke;g.lineWidth=1;g.stroke()
  }
  const box=[[74,17],[174,17],[174,83],[74,83]];
  for(let r=0;r<6300;r++){
   if(!A.length[r])continue;
   const [u,v]=xy(r);
   for(const d of [A.first[r],A.first[r]+A.length[r]-1]){
    const [j,k]=pt(u,v,d);g.fillStyle="#97bdda66";g.fillRect(j,k,1.6,1.6)
   }
  }
  polygon(box.map(([u,d])=>pt(u,y,d)),"#ffb34799","#ffb3471c");
  polygon(box.map(([u,d])=>project(u,d,sheetH())),aqua,"#56f3df27");
  edge(pt(x,y,0),pt(x,y,100),amber);
  for(let i=A.first[ray];i<A.first[ray]+A.length[ray];i++)
   edge(pt(x,y,i-.5),pt(x,y,i+.5),peak()?.live.includes(i)?"#fff":amber,4);
  const [u,v]=pt(x,y,depth());g.fillStyle=amber;g.beginPath();g.arc(u,v,4,0,Math.PI*2);g.fill();
  const org=project(74,17,-38);
  for(const [p,t] of [[project(92,17,-38),"U"],[project(74,28,-38),"D"],[project(74,17,-8),"H"]]){
   edge(org,p,pale);label(g,...p,t,"white")
  }
  label(g,10,13,"Row "+y+"   /   L"+sheetNo,aqua,"left")
 }
 const swatch=a=>'<span style="display:inline-block;width:13px;height:13px;border:1px solid #526779;vertical-align:middle;background:'+color(...a)+'"></span>';
 function profile(){
  const curr=peak(),pixels=new Float32Array(1640);
  for(const p of detail.peaks)p.support.forEach((i,j)=>pixels[i]+=p.values[j]);
  const hi=Math.max(...pixels);
  function angular(id,fn,click){
   const q=plot(id,0,39,40,0,fn,click,"µ °","φ °");
   const {g,l,t,r,b}=q;
   g.fillStyle=dark;
   for(const k of [l,r])g.fillRect(k===l?l:r-33,b+2,33,20);
   for(const k of [t,b])g.fillRect(0,k===t?0:b-14,l-1,21);
   label(g,l,b+13,"10.45",pale,"left");label(g,r,b+13,"14.35",pale,"right");
   label(g,l-3,t+4,"5.5",pale,"right");label(g,l-3,b-4,"1.5",pale,"right");
   return q
  }
  const q=angular("profile",(u,v)=>heat(pixels[v*40+u],hi),(u,v)=>{
   const k=v*40+u,dist=p=>Math.hypot(p.angle[0]-A.grid[k],p.angle[1]-A.grid[1640+k]);
   const p=detail.peaks.find(p=>p.support.includes(k))||[...detail.peaks].sort((a,b)=>dist(a)-dist(b))[0];
   if(p)pick(p.id)
  });
  for(const p of detail.peaks){
   const [phi,mu]=p.angle;
   q.g.beginPath();q.g.arc(q.X((mu-10.45)*10),q.Y((phi-1.5)*10),p===curr?6:p.index>=0?4:2,0,Math.PI*2);
   q.g.lineWidth=p===curr?2:1;q.g.strokeStyle=p===curr?amber:p.index<0?"#97a7b7":"white";q.g.stroke()
  }
  const k=angular("colorKey",(u,v)=>color(1.5+v/10,10.45+u/10));
  if(curr)cross(k,(curr.angle[1]-10.45)*10,(curr.angle[0]-1.5)*10,"#142837");
  text("peakLabel",curr?"Peak "+curr.id:"No peak");
  el("peakTable").replaceChildren();
  for(const p of [...detail.peaks].sort((a,b)=>(b.index>=0)-(a.index>=0)||b.area-a.area)){
   const tr=document.createElement("tr");
   if(curr===p)tr.className="current";
   tr.innerHTML="<td>"+swatch(p.angle)+" "+p.id+"</td><td>"+p.angle[1].toFixed(3)+"</td><td>"+p.angle[0].toFixed(3)+"</td><td>"+p.area.toFixed(1)+"</td><td>"+p.support.length+"</td><td>"+(p.index<0?"—":p.track)+"</td>";
   tr.onclick=()=>pick(p.id);tr.title="UID "+p.uid+(p.index<0?" · ineligible":"");el("peakTable").append(tr)
  }
  text("peakInfo",curr?"Peak "+curr.id+" · "+(curr.index<0?(curr.edge?"angular border":"under three cells")+" · excluded":curr.length.toFixed(2)+(run.cut<0?" µm weighted path · ":run.cut>0?" µm candidate β · ":" µm fitted length · ")+curr.live.length+" possible bins")+" · √ counts · 12-count cut":"No catalog domains here.")
 }
 function pick(id){
  selectedPeak=id;render()
 }
 function strips(){
  const labels=["PCT gray","β score","Order","Peak","Candidates"],active=peak()?.live||[];
  const q=plot("stripView",0,100,0,4,(u,v)=>{
   const j=offset(ray,u);
   if(j<0)return dark;
   if(v<2)return tomography(j,v?"score":"gray");
   if(!F.available[j])return excluded;
   if(v===2){
    const spans=detail.spans[choice];
    if(!spans)return gray;
    const ids=spans.flatMap(([lo,hi],i)=>lo<u+1-1e-7&&hi>u+1e-7?[i]:[]);
    return ids.length===1?angleColor(A.start[ray]+ids[0]):gray
   }
   return v===3?(active.includes(u)?amber:dark):heat(F.multi[j],count(ray))
  },u=>{el("depth").value=u;drawSpatial()},"Depth bin D","");
  line(q.g,q.X(depth()),q.t,q.X(depth()),q.b,"white",1.4);
  const possible=detail.peaks.filter(p=>p.live.includes(depth())).map(p=>p.id);
  text("stripInfo",labels.join(" / ")+" · D "+depth()+" admits "+(possible.length?"#"+possible.join(", #"):"no peak"))
 }
 function orders(){
  const p=detail,live=new Set(p.retained),paired=i=>i!==p.reverse[i]&&live.has(i)&&live.has(p.reverse[i]);
  const list=val("filter")==="live"?p.retained:val("filter")==="paired"?p.retained.filter(paired):
   val("filter")==="supported"?p.retained.filter(i=>p.supported[i]):
   p.orders.map((_,i)=>i).sort((a,b)=>p.costs[a]-p.costs[b]);
  const names=new Map(p.peaks.map(a=>[a.id,a]));
  text("proposal",p.retained.length+" / "+p.orders.length+" orders · "+F.pairs[ray]+" reverse pair"+(F.pairs[ray]===1?"":"s")+(p.shell>0?" · shell "+p.shell:""));
  const target=el("orderList"),top=target.scrollTop;
  target.replaceChildren();
  if(!list.length)target.textContent=count(ray)&&!p.orders.length?"Observations preserved · no available β bin.":val("filter")==="supported"?"No pair supported on every usable face.":val("filter")==="paired"?"No retained reverse pair.":"No eligible order.";
  if(!list.includes(choice))choice=list[0]??p.retained[0]??-1;
  for(const i of list){
   const row=document.createElement("div");row.className="orderRow";
   const score=document.createElement("button");score.textContent="+"+p.costs[i].toFixed(2)+(paired(i)?" †":"");
   if(i===choice)score.className="chosen";
   score.onclick=()=>{choice=i;orders();strips()};row.append(score);
   for(const id of p.orders[i]){
    const o=names.get(id),b=document.createElement("button");b.style.background=color(...o.angle);
    b.style.flex=o.length+" 1 0";b.textContent=id;
    b.title="Peak "+id+" · "+o.length.toFixed(2)+(run.cut<0?" µm weighted path":" µm");
    if(id===selectedPeak)b.className="picked";
    b.onclick=()=>{choice=i;pick(id)};row.append(b)
   }
   target.append(row)
  }
  target.scrollTop=top;
  el("neighbors").replaceChildren();
  for(const n of detail.neighbors){
   const tr=document.createElement("tr"),at=i=>i>=0&&n.compatible?n.compatible[i]+"/"+n.total:"—";
   tr.innerHTML="<td><button>"+n.direction+" ("+xy(n.source).join(", ")+")</button></td><td>"+n.links.length+"</td><td>"+at(choice)+"</td><td>"+(count(ray)>1?at(p.reverse[choice]):"—")+"</td>";
   tr.title=n.links.map(([a,b])=>"Neighbor #"+a+" → here #"+b).join("\n")||"No accepted angular links";
   tr.onclick=()=>{if(pending)return;stop();const [x,y]=xy(n.source);visit(x,y)};
   el("neighbors").append(tr)
  }
  if(choice<0||count(ray)<2){
   text("comparison",choice<0?"":"A single segment has no distinct reverse.");text("terms","");return
  }
  const rev=p.reverse[choice],delta=p.costs[rev]-p.costs[choice];
  text("comparison","Reverse "+p.orders[rev].join(" → ")+" · cost +"+p.costs[rev].toFixed(2)+" · "+(live.has(rev)?"retained":"outside margin"));
  const signed=x=>(x>0?"+":"")+x.toFixed(2);
  text("terms","Reverse minus selection "+signed(delta)+" µm equivalent. "+["Prior","+U","−U","+v","−v"].map((name,i)=>name+" "+signed(p.terms[rev][i]-p.terms[choice][i])).join(" · "))
 }
 function logTable(){
  const now=log[step];
  text("pairLabel",fmt(now.paired)+" paired rays");
  text("passInfo",fmt(now.pairs)+" exact reverse pairs on "+now.paired+" of "+fmt(now.multi)+" multi-peak rays. "+F.supported.filter(x=>x>0).length+" rays have a pair supported on all usable faces. "+now.ambiguous+" rays have multiple orders. "+now.tied+" tied best reversals (rays). Local counts refer to the selected pixel.");
  el("passes").replaceChildren();
  for(const p of log){
   const tr=document.createElement("tr");
   if(step===p.step)tr.className="current";
   tr.innerHTML="<td>"+(p.step?p.step+" "+p.label:"Start")+"</td><td>"+detail.trace[p.step]+"</td><td>"+p.paired+"</td><td>"+fmt(p.dropped)+"</td><td>"+fmt(p.reopened)+"</td>";
   tr.onclick=()=>go(p.step);el("passes").append(tr)
  }
 }
 function evidence(){
  const [x,y]=pos();
  text("obsTitle","Measured evidence · ("+x+", "+y+")");
  el("evidence").replaceChildren();
  for(const e of detail.observations){
   const tr=document.createElement("tr");
   if(e.sheet===sheetNo)tr.className="current";
   const tag=!e.inside?"outside":!e.available?"masked":e.sheet%2?run.layers.includes(e.sheet)?"prior":"unused":"test";
   tr.innerHTML="<td>"+e.sheet+" · "+tag+"</td><td>"+e.depth+"</td><td>"+swatch(e.angle)+" "+e.angle.map(x=>x.toFixed(3)).join(", ")+"</td><td>"+e.score.toFixed(2)+"</td><td>"+(e.rank??"—")+"</td><td class='"+(e.error==null?"":e.error<=.1?"good":"miss")+"'>"+(e.error?.toFixed(3)??"—")+"</td><td>"+(e.best?.toFixed(3)??"—")+"</td>";
   tr.onclick=()=>{el("depth").value=e.depth;load(ray,step,e.sheet)};el("evidence").append(tr)
  }
  if(!detail.observations.length)el("evidence").innerHTML="<tr><td colspan='7'>No eligible sheet observation at this pixel.</td></tr>";
  for(const row of el("sheets").children)row.onclick=()=>load(ray,step,+row.cells[0].textContent)
 }
 function drawSpatial(){if(!A)return;maps();sections();volume();strips()}
 function render(){
  if(!A)return;
  const [x,y]=pos();
  text("step","Pass "+step+" / "+(log.length-1)+(step?" · "+log[step].label:""));
  text("loc","("+x+", "+y+") · "+F.counts[ray]+" order"+(F.counts[ray]===1?"":"s")+" · "+F.pairs[ray]+" reverse pair"+(F.pairs[ray]===1?"":"s"));
  text("fill",pct(F.filled/F.total));
  for(const k of ["coverage","agree","recovery"])text(k,pct(F.held[k]));
  text("status","Pass "+step+" · PCT "+pctName(run.cut)+" · "+(run.layers.length?"layers "+run.layers.join(", ")+" at "+run.strength+"×":"no priors")+" · "+fmt(F.held.hits)+" matches / "+fmt(F.held.filled)+" predicted / "+fmt(F.held.total)+" held out · "+fmt(F.masked)+" masked · "+fmt(F.placements)+" peak–depth pairs");
  orders();drawSpatial();profile();logTable();evidence()
 }
 function go(k){stop();if(!pending&&A)return load(ray,clamp(k,0,log.length-1))}
 el("pass").onchange=()=>go(num("pass"));
 el("next").onclick=()=>go(step+1);el("undo").onclick=()=>go(step-1);
 el("round").onclick=()=>go(4*(Math.floor(step/4)+1));el("finish").onclick=()=>go(12);el("reset").onclick=()=>go(0);
 el("auto").onclick=async()=>{
  if(auto){stop();return}
  if(pending||!A)return;
  auto=true;text("auto","Pause");
  if(step===log.length-1)await load(ray,0);
  while(auto&&step<log.length-1){await new Promise(r=>setTimeout(r,480));if(auto)await load(ray,step+1)}
  stop()
 };
 el("homeRay").onclick=()=>{stop();el("depth").value=38;el("filter").value="live";load(3147,step,30)};
 el("pairRay").onclick=()=>{
  if(!F||pending)return;stop();
  for(let i=1;i<=6300;i++){
   const r=(ray+i)%6300;
   const strict=val("map")==="supported";
   if(strict?F.supported[r]:F.pairs[r]){el("filter").value=strict?"supported":"paired";load(r);return}
  }
  text("note","No reverse pairs meet this filter on the current pass.")
 };
 for(const id of ["projection","candidate"])el(id).onkeydown=e=>{
  const dir={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
  if(!dir||!A||pending)return;
  stop();e.preventDefault();const [x,y]=pos();visit(x+dir[0],y+dir[1])
 };
 for(const id of [...modes,"full"])el(id).onchange=()=>{if(!A)return;
   if(id==="full"&&!el(id).checked&&(pos()[0]<69||pos()[0]>178))return load(3147);
   if(id==="map"&&val("map")==="supported")el("filter").value="supported";
   else if(id==="map"&&val("filter")==="supported")el("filter").value="live";
   if(id==="filter")el("orderList").scrollTop=0;render()
 };
 el("depth").oninput=drawSpatial;
 el("sheet").onchange=()=>{stop();if(A)load(ray,step,num("sheet"))};
 el("follow").onclick=()=>{
  if(!A)return;
  const h=height(...pos(),depth()),dist=i=>Math.abs(A.heights[i]-A.heights[30]-h);
  load(ray,step,seq(18).map(i=>i+22).sort((a,b)=>dist(a)-dist(b))[0])
 };
 el("volume").onpointerdown=e=>{
  if(!A)return;let x=e.clientX,y=e.clientY;e.target.setPointerCapture(e.pointerId);
  e.target.onpointermove=t=>{yaw+=(t.clientX-x)/110;elev=clamp(elev+(t.clientY-y)/110,-1.4,1.4);x=t.clientX;y=t.clientY;volume()};
  e.target.onlostpointercapture=()=>{e.target.onpointermove=null}
 };
 el("recenter").onclick=()=>{yaw=-.62;elev=.44;if(A)volume()};
 el("guide").onclick=()=>el("instructions").showModal();el("close").onclick=()=>el("instructions").close();
 const slot="s05-experimental-view-v1";
 el("saveView").onclick=()=>{
  if(!run||pending)return;
  localStorage.setItem(slot,JSON.stringify({layers:run.layers,strength:run.strength,cut:run.cut,ray,step,sheet:sheetNo,peak:selectedPeak,order:choice,depth:depth(),full:el("full").checked,modes:modes.map(val),yaw,elev}));
  text("note","Saved this view in this browser.")
 };
 el("restoreView").onclick=async()=>{
  stop();const saved=localStorage.getItem(slot);if(!saved){text("note","No saved S05 view in this browser.");return}
  restore=JSON.parse(saved);el("pctMode").value=restore.cut??0;el("strength").value=restore.strength;el("depth").value=restore.depth;el("full").checked=restore.full;
  yaw=restore.yaw;elev=restore.elev;modes.forEach((id,i)=>el(id).value=restore.modes[i]);
  await startRun(restore.layers)
 };
 window.addEventListener("resize",()=>{if(A){drawSpatial();profile()}});
 return {open,stop}
}
