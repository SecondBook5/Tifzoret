"use strict";
(function(){
 const root=document.querySelector("#results");if(!root)return;
 let initialized=false, pending;
 function init(){
   if(initialized||root.hidden)return;initialized=true;
   const synth=paths.find(p=>p.endsWith("/interaction_synthesis.tsv"));
   const tabs=[["genes","Genes","#geneView"],["tables","Results tables","#tableView"],["figures","Figures","#galleryView"],["compare","Compare studies","#compareView"],["builder","Figure builder","#builder"]];
   tabs.push(["audit","Genetics audit","#auditView"]);
   if(synth)tabs.unshift(["interaction","Interaction","#factorialView"]);
   const contrast=contrastMenu.val(), studyParams={contrast};
   const hasPathways=paths.some(p=>p.endsWith("/fgsea.tsv"));
   if(hasPathways)tabs.splice(1,0,["pathways","Pathways","#pathwaysView"]);
   function activate(){
     const key=location.hash.slice(1),active=tabs.find(t=>t[0]===key)||tabs[0];
     tabs.forEach(([id,,sel])=>{
       const panel=$(sel).prop("hidden",id!==active[0]);
       if(panel.is("details"))panel.prop("open",id===active[0]);
       $("#studyViews a[href='#"+id+"']").attr("aria-current",id===active[0]?"page":null);
     });
   }
   tabs.forEach(([id,label])=>$("#studyViews").append($("<a>").attr("href","#"+id).text(label)));
   if(synth){
     $("#interactionLabel").text($("#activeContrast option[value=interaction]").length?"The interaction is the response effect in the comparison modifier level (arm B) minus the response effect in the reference modifier level (arm A). The table shows fitted effects for each gene.":"Saved difference-of-differences results");
     $("#interactionDownload").attr("href",file(synth,true));
     const plots=paths.filter(p=>p.includes("factorial/")&&p.endsWith(".png"));options($("#interactionPlot"),plots);
     $("#interactionPlot").on("change",function(){const p=this.value;$("#interactionPreview").attr("src",file(p));$("#interactionPdf").attr("href",file(p.replace(/\.png$/,".pdf"),true));}).trigger("change");
     function fetchRows(){
       if(pending)pending.abort();
       pending=$.getJSON(base+"/table",{path:synth,q:$("#interactionQuery").val()}).done(d=>grid($("#interactionData"),d.headers,d.rows)).fail(xhr=>{if(xhr.statusText!=="abort")failure(xhr);});
     }
     $("#interactionQuery").on("input",fetchRows);fetchRows();
   }
   $.getJSON(base+"/audit",studyParams).done(d=>{
     $("#editSafety").prop("hidden",!d.source);
     if(!d.verdict)return;
     const v=d.verdict;$("#auditVerdict").prop("hidden",false).text("Tifzoret genetics audit · "+v.contrast+" · "+v.recommendation+". Worst pair: "+v.worst_pair_fixed+" fixed differences; "+v.worst_pair_presence_absence+" presence/absence intervals.");
     if(d.bam_run){
       $("#completedBamAudit").attr("href","/genetics/"+d.bam_run).prop("hidden",false);
       return;
     }
     $("#bamStudyAudits").attr("href","/genetics?source="+encodeURIComponent(d.profile||"")+"&study="+document.body.dataset.study);
     $("#savedAudit").prop("hidden",false).trigger("audit-ready");
     $("#auditSource").text("Contrast verdict source: "+d.source.split(/[\\/]/).pop()+" · SHA-256 "+d.sha256);options($("#auditFigures"),d.figures);
     $("#auditFigures").on("change",function(){$("#openAudit").attr("href",base+"/audit-figure?"+new URLSearchParams({figure:this.value}));}).trigger("change");
     if(location.hash==="#audit")activate();
   }).fail(failure);
   $(window).on("hashchange",activate);activate();
 }
 new MutationObserver(init).observe(root,{attributes:true,attributeFilter:["hidden"]});init();
})();
