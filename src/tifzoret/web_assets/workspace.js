"use strict";
const field = name => $('[name="' + name + '"]');
function options(select, values) {
  select.empty();
  values.forEach(value => select.append(new Option(value || "None", value)));
}
$("[data-analysis-choices]").each(function () {
  const choices = $(this), organism = choices.find('[name="organism"]');
  organism.on("change", () => {
    const builds = organism.find(":selected").attr("data-builds");
    options(choices.find('[name="build"]'), ["unspecified", ...(builds ? builds.split(",") : [])]);
  });
});
function grid(target, headers, rows) {
  const table = $("<table>"), head = $("<tr>");
  headers.forEach(s => head.append($("<th>").text(s)));
  table.append($("<thead>").append(head));
  const body = $("<tbody>");
  rows.forEach(row => {const tr = $("<tr>"); row.forEach(s => tr.append($("<td>").text(s))); body.append(tr);});
  target.empty().append(table.append(body));
}
function failure(xhr) {
  $("#error").text(xhr.responseJSON?.error || "Request failed (" + xhr.status + ").").prop("hidden", false);
}
function post(path) {
  $("#error").prop("hidden", true);
  return $.ajax({url:path, method:"POST", data:new FormData($("#setup")[0]), contentType:false,
    processData:false, headers:{"X-Tifzoret":"workspace"}}).fail(failure);
}
let sheet;
function review() {
  const group = field("group").val(), a = field("reference").val(), b = field("test").val();
  const rows = sheet.rows.filter(r => [a,b].includes(r[group]));
  $("#direction").text("Positive fold change: " + b + " relative to " + a + " · " + rows.length + " included samples");
  grid($("#samples"), sheet.headers, rows.map(r => sheet.headers.map(c => r[c])));
}
function groups() {
  const levels = [...new Set(sheet.rows.map(r => r[field("group").val()]))];
  options(field("reference"), levels);
  options(field("block"), ["", ...sheet.headers.filter(c => ![field("sample").val(),field("group").val()].includes(c))]);
  field("reference").trigger("change");
}
function factors() {
  options(field("group"), sheet.headers.filter(c => c !== field("sample").val()));
  if (sheet.headers.includes("condition")) field("group").val("condition");
  groups();
}
$("#inspect").on("click", function(){
  const btn=$(this).prop("disabled",true);
  post("/inspect").done(data => {
    sheet=data; options(field("gene"),data.genes); options(field("sample"),data.headers);
    if(data.headers.includes("sample_id")) field("sample").val("sample_id");
    if (!field("title").val()) field("title").val(field("counts")[0]?.files[0]?.name.replace(/\.[^.]+$/,"") || "");
    factors(); $("#design").prop("hidden",false);
  }).always(()=>btn.prop("disabled",false));
});
field("counts").add(field("samples")).on("change",()=>$("#design").prop("hidden",true));
field("group").on("change",groups); field("sample").on("change",factors);
field("reference").on("change",()=>{
  options(field("test"), [...new Set(sheet.rows.map(r=>r[field("group").val()]))].filter(x=>x!==field("reference").val()));
  review();
});
field("test").on("change",review);
field("identifiers").on("change",()=>$("#mapping").prop("hidden",field("identifiers").val()!=="mapping"));
$("#setup").on("submit",e=>{
  e.preventDefault(); const btn=$("#setup button[type=submit]").prop("disabled",true);
  post("/study").done(data=>location.assign(data.url)).always(()=>btn.prop("disabled",false));
});
const base="/study/"+$("body").data("study");
let offset=0, paths=[], current, timer;
function rows(){
  if(current) current.abort();
  current=$.getJSON(base+"/table",{path:$("#tables").val(),q:$("#search").val(),offset}).done(d=>{
    arrangeTable(d);
    $("#range").text(d.total ? (offset+1)+"–"+(offset+d.rows.length)+" of "+d.total : "No matches");
    $("#prev").prop("disabled",offset===0); $("#next").prop("disabled",offset+d.rows.length>=d.total);
  }).fail(xhr=>{if(xhr.statusText!=="abort") failure(xhr);});
}
const file=(path,download=false)=>base+"/file?"+new URLSearchParams({path,download:download?"1":"0"});
$("#tables").on("change",()=>{offset=0;$("#tsv").attr("href",file($("#tables").val(),true));rows();});
$("#search").on("input",()=>{clearTimeout(timer);timer=setTimeout(()=>{offset=0;rows();},180);});
$("#prev").on("click",()=>{offset=Math.max(0,offset-50);rows();});
$("#next").on("click",()=>{offset+=50;rows();});
const figureGroups=new Map();
const collectionNames={figures:"Publication figures",publication:"Publication panels",de:"Differential expression",qc:"Quality control",pathways:"Pathways",factorial:"Factorial effects",families:"Model fits",composition:"Cell composition",regulators:"Regulators",ontology:"Ontology",networks:"Networks"};
function figureLabel(path){
  const parts=path.replace(/\.(png|pdf)$/,"").split("/");
  const stem=parts.pop();
  return (stem==="panel" ? parts.slice(-3).join(" ") : stem).replace(/_+/g," ");
}
function displayFigure(path){
  const stem=path.replace(/\.(png|pdf)$/,""), png=stem+".png", pdf=stem+".pdf";
  $("#figureTitle").text(figureLabel(path));
  $("#preview").prop("hidden",!paths.includes(png)).attr("src",paths.includes(png)?file(png):null);
  $("#png").prop("hidden",!paths.includes(png)).attr("href",file(png,true));
  $("#pdf").prop("hidden",!paths.includes(pdf)).attr("href",file(pdf,true));
  $("#figureCards button").each(function(){this.setAttribute("aria-pressed",String(this.dataset.path===path));});
}
function showCollection(){
  const cards=$("#figureCards").empty(), group=figureGroups.get($("#collection").val())||[];
  group.forEach(path=>{
    const card=$("<button>").attr("data-path",path).on("click",()=>displayFigure(path));
    if(path.endsWith(".png"))card.append($("<img>").attr({src:file(path),alt:"",loading:"lazy"}));
    cards.append(card.append($("<span>").text(figureLabel(path))));
  });
  if(group.length)displayFigure(group[0]);
}
$("#collection").on("change",showCollection);
function indexFigures(){
  figureGroups.clear();
  for(const path of paths){
    if(!path.endsWith(".png") && !(path.endsWith(".pdf")&&!paths.includes(path.replace(/\.pdf$/,".png"))))continue;
    const parts=path.split("/");
    const key=parts[0]==="contrasts" ? parts[3] : parts[0];
    if(!figureGroups.has(key))figureGroups.set(key,[]);
    figureGroups.get(key).push(path);
  }
  const menu=$("#collection").empty();
  const keys=[...figureGroups.keys()].sort((a,b)=>(a==="figures"?-1:b==="figures"?1:a.localeCompare(b)));
  for(const key of keys)menu.append(new Option((collectionNames[key]||key)+" ("+figureGroups.get(key).length+")",key));
  if(keys.length)showCollection(); else $("#figureTitle").text("No saved figures in this contrast.");
}
function statusUpdate(){
  $.getJSON(base+"/status").done(d=>{
    $("#state").text(d.state);$("#log").text(d.log);
    $("#resumeExpression").prop("hidden",d.state!=="Interrupted");
    if(d.state==="Running") setTimeout(statusUpdate,2500);
    if(d.state==="Completed"&&!$("#activeContrast option").length){location.reload();return;}
    if(d.state==="Completed") $.getJSON(base+"/outputs").done(data=>{
      paths=data.filter(p=>!p.startsWith("contrasts/")||p.split("/")[1]===$("#activeContrast").val());const tables=paths.filter(p=>p.endsWith(".tsv"));
      options($("#tables"),tables);indexFigures();
      $("#results").prop("hidden",false);if(tables.length) $("#tables").trigger("change");

    }).fail(failure);
  }).fail(failure);
}
$("#resumeExpression").on("click", function () {
  const button = $(this).prop("disabled",true);
  $.ajax({url:base+"/resume",method:"POST",headers:{"X-Tifzoret":"workspace"}})
    .done(statusUpdate).fail(failure).always(()=>button.prop("disabled",false));
});
if($("body").data("study")) statusUpdate();
