"use strict";
(function(){
 const form=$("#cross"), f=k=>form.find("[name="+k+"]");let samples,columns;
 const send=path=>$.ajax({url:path,method:"POST",data:new FormData(form[0]),processData:false,contentType:false,headers:{"X-Tifzoret":"workspace"}}).fail(failure);
 function review(){
   const a=f("a").val(),b=f("b").val(),rows=[];
   for(const bv of [f("b0").val(),f("b1").val()])for(const av of [f("a0").val(),f("a1").val()]){
     const cell=samples.filter(s=>s[a]===av&&s[b]===bv);
     rows.push([av,bv,cell.length,cell.map(s=>s.sample_id).join(", ")]);
   }
   grid($("#crossCells"),[a,b,"Replicates","Samples"],rows);
   $("#crossDirection").text("Interaction: "+f("a1").val()+" minus "+f("a0").val()+" within "+f("b1").val()+", minus the same effect within "+f("b0").val()+".");
 }
 function levels(k){
   const vals=[...new Set(samples.map(s=>s[f(k).val()]))];options(f(k+"0"),vals);
   if(vals.includes("WT"))f(k+"0").val("WT");if(vals.includes("no"))f(k+"0").val("no");
   f(k+"0").trigger("change");
 }
 for(const k of ["a","b"]){
   f(k).on("change",()=>levels(k));f(k+"0").on("change",()=>{
     options(f(k+"1"),[...new Set(samples.map(s=>s[f(k).val()]))].filter(x=>x!==f(k+"0").val()));review();
   });
 }
 f("source").on("change",()=>{$("#crossFiles").prop("hidden",f("source").val()!=="upload");$("#crossDesign").prop("hidden",true);});
 form.find("input[type=file]").on("change",()=>$("#crossDesign").prop("hidden",true));
 $("#inspectCross").click(()=>send("/factorial/inspect").done(d=>{
   samples=d.rows;columns=d.columns.filter(c=>new Set(samples.map(s=>s[c])).size===2&&samples.every(s=>s[c]!==""));
   if(columns.length<2){$("#error").prop("hidden",false).text("The sample sheet needs two factors with two levels each.");return;}
   options(f("a"),columns);options(f("b"),columns);f("a").val(columns.includes("tumor")?"tumor":columns[0]);f("b").val(columns.includes("genotype")?"genotype":columns[1]);
   levels("a");levels("b");
   const chosen=f("source").find(":selected");const preset=!!chosen.data("preset");
   form.find("[data-analysis-choices]").prop("hidden",preset).find(":input").prop("disabled",preset);
   $("#presetResources").prop("hidden",!preset);
   $("#presetResources").text(preset?chosen.data("resources")||chosen.text():"");
   if(!f("delivery").length)f("title").val(preset?chosen.data("title")||chosen.text():"");
   $("#crossDesign").prop("hidden",false);
 }));
 form.on("submit",e=>{e.preventDefault();const button=$("#crossDesign button").prop("disabled",true);send("/factorial/run").done(d=>location.assign(d.url)).always(()=>button.prop("disabled",false));});
})();
