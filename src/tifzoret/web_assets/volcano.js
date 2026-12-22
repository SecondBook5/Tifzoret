import { expressionPanel } from "./gene-expression.js";
(function(){
  const canvas=document.querySelector("#volcano");
  if(!canvas) return;
  const ctx=canvas.getContext("2d"), colors={up_in_numerator:"#b85a36",down_in_numerator:"#247686"};
  const view=document.getElementById("geneView");
  const contrast=()=>view.dataset.contrast || $("#activeContrast").val();
  const panel=expressionPanel(view.dataset.base,contrast);
  let points=[], coords=[], active=-1, loaded=false;
  let fullX=1, fullY=1, focusX=1, focusY=1, xmax=1, ymax=1;
  function select(index){
    $("#unplottedGene").remove();
    active=index;
    xmax=Math.max(xmax,Math.abs(points[index][2])); ymax=Math.max(ymax,points[index][3]);
    draw();
    const url=new URL(location.href);
    url.searchParams.set("gene",points[index][0]);
    history.replaceState(null,"",url);
    panel.select(points[index][0]);
  }
  function draw(){
    ctx.clearRect(0,0,640,410);

    const x=v=>65+(v/xmax+1)*275, y=v=>354-v/ymax*325;
    coords=points.map(p=>Math.abs(p[2])<=xmax && p[3]<=ymax ? [x(p[2]),y(p[3])] : null);
    const outside=coords.filter(p=>!p).length;
    $("#zoomInfo").text(outside.toLocaleString()+" genes outside this view");
    ctx.strokeStyle="#c6d4ce";ctx.strokeRect(65,29,550,325);ctx.fillStyle="#243b35";ctx.font="14px sans-serif";
    ctx.textAlign="center";
    for(let i=-2;i<=2;i++)ctx.fillText((i*xmax/2).toFixed(1),x(i*xmax/2),375);
    for(let i=0;i<=4;i++)ctx.fillText((i*ymax/4).toFixed(1),44,y(i*ymax/4)+4);
    ctx.fillText("log₂ fold change",340,402);ctx.save();ctx.translate(13,190);ctx.rotate(-Math.PI/2);ctx.fillText("−log₁₀ P value",0,0);ctx.restore();
    coords.forEach((pos,i)=>{if(!pos)return;const [px,py]=pos;ctx.fillStyle=colors[points[i][4]]||"#9eafa9";ctx.fillRect(px-1,py-1,2.5,2.5);});
    if(active>=0 && coords[active]){
      const [px,py]=coords[active], label=points[active][1]||points[active][0];
      ctx.beginPath();ctx.arc(px,py,5,0,2*Math.PI);ctx.strokeStyle="#183B56";ctx.stroke();
      ctx.font="bold 13px sans-serif";ctx.textAlign="left";
      const w=ctx.measureText(label).width, left=Math.max(65,Math.min(610-w,px+8)), top=Math.max(46,py-7);
      ctx.fillStyle="rgba(255,255,255,0.93)";ctx.fillRect(left-2,top-13,w+5,16);
      ctx.fillStyle="#183B56";ctx.fillText(label,left,top);
    }
  }
  function setRange(x,y){
    xmax=Math.min(fullX,Math.max(0.25,x));
    ymax=Math.min(fullY,Math.max(0.25,y));
    draw();
  }
  $("#zoomIn").on("click",()=>setRange(xmax/1.5,ymax/1.5));
  $("#zoomOut").on("click",()=>setRange(xmax*1.5,ymax*1.5));
  $("#zoomFocus").on("click",()=>setRange(focusX,focusY));
  $("#zoomFull").on("click",()=>setRange(fullX,fullY));
  function nearest(e){
    const r=canvas.getBoundingClientRect(),px=(e.clientX-r.left)*640/r.width,py=(e.clientY-r.top)*410/r.height;
    let best=-1,dist=100;
    coords.forEach((pos,i)=>{if(!pos)return;const [x,y]=pos;const d=(x-px)**2+(y-py)**2;if(d<dist){best=i;dist=d;}});
    return best;
  }
  canvas.onclick=e=>{const i=nearest(e);if(i>=0)select(i);};
  canvas.onmousemove=e=>{const i=nearest(e);canvas.title=i>=0?points[i][1]+" · "+points[i][0]:"";};
  $("#geneSearch").on("input",function(){
    const q=this.value.toLowerCase().trim(),list=$("#geneMatches").empty();
    if(!q)return;
    const exact=[], partial=[];
    points.forEach(([id,symbol],index)=>{
      const names=[id.toLowerCase(),symbol.toLowerCase()];
      if(names.includes(q)) exact.push(index);
      else if(partial.length<12 && names.some(name=>name.includes(q))) partial.push(index);
    });
    for(const i of [...exact,...partial].slice(0,12)){
      list.append($("<button>").text(points[i][1]+" · "+points[i][0]).on("click",()=>select(i)));
    }
  });
  function load(){
    if(loaded||$("#results").prop("hidden"))return;
    loaded=true;
    $.getJSON(view.dataset.base+"/volcano",{contrast:contrast()}).done(d=>{
      points=d.points;
      const xs=points.map(p=>Math.abs(p[2])).sort((a,b)=>a-b);
      const ys=points.map(p=>p[3]).sort((a,b)=>a-b);
      const q=Math.max(0, Math.ceil(points.length*.99)-1);
      fullX=Math.max(1,xs.at(-1)||0); fullY=Math.max(1,ys.at(-1)||0);
      focusX=Math.max(1,xs[q]||0); focusY=Math.max(1,ys[q]||0);
      setRange(focusX,focusY);$("#geneSearch").trigger("input");
      const pair=d.groups.length===2 && d.groups[0].weight===-1 && d.groups[1].weight===1;
      const group=g=>g.label+" ("+g.n+" "+(g.n===1?(d.unit==="mice"?"mouse":"sample"):d.unit)+")";
      $("#contrastInfo").text(pair ? [d.context,group(d.groups[1])+" versus "+group(d.groups[0])].filter(Boolean).join(" · ") : d.denominator?d.numerator+" relative to "+d.denominator:d.numerator);
      const requested=new URLSearchParams(location.search).get("gene");
      const selected=points.findIndex(p=>p[0]===requested);
      if(selected>=0) select(selected);
      else if(requested) panel.select(requested);
      $("#volcanoNote").text(points.length.toLocaleString()+" genes with finite coordinates. "+(d.omitted?d.omitted+" omitted. ":"")+
        (pair?"Orange marks upregulated genes in "+d.groups[1].label+". Teal marks downregulated genes.":"Orange and teal mark significant positive and negative effects."));
      if(requested && selected<0) $("#volcanoNote").append($("<span>",{id:"unplottedGene",text:" The linked gene has no point on this plot."}));
    }).fail(()=>$("#volcanoNote").text("The saved volcano data could not be loaded. Reload the page to retry."));
  }
  const results=document.querySelector("#results");
  if(results)new MutationObserver(load).observe(results,{attributes:true,attributeFilter:["hidden"]});load();
})();
