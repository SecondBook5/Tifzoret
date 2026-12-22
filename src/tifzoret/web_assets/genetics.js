"use strict";
(function () {
  const panel=document.querySelector("#auditView");
  if(!panel)return;
  const url=base+"/genetics";
  function message(text){$("#geneticsFeedback").text(text);}
  function post(action){return $.ajax({url:url+"/"+action,method:"POST",headers:{"X-Tifzoret":"workspace"}});}
  $("#checkGenetics").on("click",function(){
    const button=$(this).prop("disabled",true);message("Checking files and cohort membership…");
    post("check").done(d=>{
      $("#geneticsCheck").prop("hidden",false).prop("open",true).find("pre").text([d.config,d.cells,d.evidence,...d.files,d.report].join("\n"));
      message("Input check passed for "+d.samples+" samples and "+d.files.length+" ancestry evidence files.");
    }).fail(x=>message(x.responseJSON?.error||"Input check failed.")).always(()=>button.prop("disabled",false));
  });
  $("#runGenetics").on("click",function(){
    $(this).prop("disabled",true);message("Submitting genetics audit…");
    post("run").done(()=>{message("Audit submitted. You can leave this page.");refresh();})
      .fail(x=>{message(x.responseJSON?.error||"Submission failed.");refresh();});
  });
  let timer;
  function refresh(){
    clearTimeout(timer);
    $.getJSON(url+"/jobs").done(d=>{
      grid($("#allVerdicts"),["Expression contrast","Genetics comparison","Interpretation"],Object.entries(d.verdicts).map(([k,v])=>[k,v.contrast,v.recommendation]));
      const list=$("#auditJobs").empty();
      if(!d.jobs.length)list.text("Showing the previously attached verdict. No browser-submitted run yet.");
      d.jobs.forEach(j=>{
        const line=$("<p>").text(j.started+" · "+j.status+" ").appendTo(list);
        if(j.error)line.append(document.createTextNode(j.error+" "));
        const files=j.status==="completed"?["contrast_safety.tsv","ancestry_verdict.tsv","receipt.json","job.log"]:["job.log"];
        files.forEach(f=>line.append($("<a>").attr({href:url+"/jobs/"+j.id+"/"+f,target:"_blank"}).text(f)," "));
      });
      const running=d.jobs.some(j=>j.status==="running");
      $("#runGenetics").prop("disabled",running);
      if(running)timer=setTimeout(refresh,1500);
    }).fail(failure);
  }
  function visibility(){if(!panel.hidden && !$("#savedAudit").prop("hidden"))refresh();else clearTimeout(timer);}
  $("#savedAudit").on("audit-ready",visibility);
  new MutationObserver(visibility).observe(panel,{attributes:true,attributeFilter:["hidden"]});
})();
