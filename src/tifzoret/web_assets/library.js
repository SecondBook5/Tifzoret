"use strict";
const contrastMenu=$("#activeContrast"), params=new URLSearchParams(location.search);
if(params.has("contrast") && [...contrastMenu.find("option")].some(o=>o.value===params.get("contrast"))) contrastMenu.val(params.get("contrast"));
contrastMenu.on("change",()=>{params.set("contrast",contrastMenu.val());location.search=params.toString();});
function changeLibrary(key,action){$.ajax({url:"/library/"+key+"/"+action,method:"POST",headers:{"X-Tifzoret":"workspace"}}).done(()=>location.assign("/library")).fail(failure);}
$("#removeStudy").on("click",()=>{if(confirm("Remove this study from the library? Its files and figures will be kept and you can restore it.")) changeLibrary($("body").data("study"),"remove");});
$(".restore").on("click",function(){changeLibrary($(this).data("id"),"restore");});
$("#otherStudy").on("change",function(){
  const id=$(this).val();$("#otherContrast").empty();
  $.getJSON("/study/"+id+"/contrasts").done(d=>{if(id===$("#otherStudy").val())options($("#otherContrast"),d.map(c=>c.contrast_id));}).fail(failure);
}).trigger("change");
$("#compare").on("click",async function(){
  const gene=$("#compareGene").val().trim();if(!gene)return;
  const sources=[[base,contrastMenu.val(),$("h1").text()],["/study/"+$("#otherStudy").val(),$("#otherContrast").val(),$("#otherStudy option:selected").text()]];
  try {
    const results=await Promise.all(sources.map(([url,contrast])=>$.getJSON(url+"/effect",{contrast,gene})));
    const rows=results.flatMap((matches,i)=>(matches.length?matches:[{}]).map(m=>[sources[i][2],sources[i][1],m.gene_symbol||"No match",m.gene_id,m.log2_fold_change,m.adjusted_p_value]));
    grid($("#comparison"),["Study","Contrast","Symbol","ID","log₂ fold change","Adjusted P"],rows);
  }catch(xhr){failure(xhr);}
});
let recipes=[];
function saved(){
  const id=$("#savedFigures").val(),area=$("#customPreview").empty();if(!id)return;
  const r=recipes.find(x=>x.id===id),url=base+"/figure/"+id+"/";
  $("#figTitle").val(r.title);$("#figGenes").val(r.genes.join("\n"));$("#figSamples").val(r.samples.join("\n"));$("#figPalette").val(r.palette);$("#figScale").val(r.scale);
  area.append($("<img>").attr({src:url+"png",alt:r.title}));
  ["pdf","png","tsv"].forEach(fmt=>area.append($("<a>").attr("href",url+fmt+"?download=1").text("Export "+fmt.toUpperCase()+"　")));
}
function loadBuilder(id){
 $.getJSON(base+"/builder").done(d=>{
   recipes=d.saved;$("#figSamples").val(d.samples.join("\n"));
   const list=$("#savedFigures").empty();
   recipes.forEach(r=>list.append(new Option(r.title+" · "+r.id.slice(0,6),r.id)));
   if(id)list.val(id);saved();
 }).fail(failure);
}
$("#builder").on("toggle",function(){if(this.open)loadBuilder();});
$("#savedFigures").on("change",saved);
$("#figSave").on("click",()=>{
 const lines=id=>$(id).val().split(/\r?\n/).map(s=>s.trim()).filter(Boolean);
 $.ajax({url:base+"/figures",method:"POST",contentType:"application/json",headers:{"X-Tifzoret":"workspace"},
 data:JSON.stringify({title:$("#figTitle").val(),genes:lines("#figGenes"),samples:lines("#figSamples"),scale:$("#figScale").val(),palette:$("#figPalette").val()})}).done(d=>loadBuilder(d.id)).fail(failure);
});
let visibleTable,order=[];
function orderKey(){return "tifzoret:columns:"+base+":"+$("#tables").val();}
function arrangeTable(data,selected){
  visibleTable=data;
  const saved=JSON.parse(localStorage.getItem(orderKey())||"[]");
  order=[...new Set([...saved,...data.headers])].filter(c=>data.headers.includes(c));
  options($("#orderColumn"),order);
  if(selected)$("#orderColumn").val(selected);
  const indices=order.map(c=>data.headers.indexOf(c));
  grid($("#data"),order,data.rows.map(row=>indices.map(i=>row[i])));
}
function moveColumn(step){
  const name=$("#orderColumn").val(),i=order.indexOf(name),j=i+step;
  if(j<0||j>=order.length)return;
  [order[i],order[j]]=[order[j],order[i]];
  localStorage.setItem(orderKey(),JSON.stringify(order));arrangeTable(visibleTable,name);
}
$("#earlier").on("click",()=>moveColumn(-1));$("#later").on("click",()=>moveColumn(1));
$("#resetOrder").on("click",()=>{localStorage.removeItem(orderKey());arrangeTable(visibleTable);});
