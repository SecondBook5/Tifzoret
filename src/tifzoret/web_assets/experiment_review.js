"use strict";
(function () {
    const data=JSON.parse($("#reviewData").text());
    const fields=Object.keys(data.levels);
    function axis(field){
        const levels=data.levels[field];
        return {field,name:field,reference:levels[0],labels:Object.fromEntries(levels.map(v=>[v,v]))};
    }
    let design=JSON.parse($("#savedDesign").text())||{rows:axis(fields[0]),columns:axis(fields[1])};
    let question="interaction", selected=[0,0];

    function setMode(){
        const advanced=location.hash==="#advanced";
        $("#advanced").prop("hidden",!advanced);
        $("#overview").prop("hidden",advanced);
        $(".review-modes a").removeAttr("aria-current").filter(advanced?'[href="#advanced"]':'[href="#overview"]').attr("aria-current","page");
    }
    $(window).on("hashchange",setMode);
    $("input[name=scope], #simpleGroup").on("change",function(){
        question=$("input[name=scope]:checked").val()==="both"?"interaction":"within"+$("#simpleGroup").val();
        if(question!=="interaction")selected=[Number($("#simpleGroup").val()),0];
        panel();
    });

    function levels(a){
        return [a.reference,data.levels[a.field].find(v=>v!==a.reference)];
    }
    function addText(parent,tag,text){
        return $("<"+tag+">").text(text).appendTo(parent);
    }
    function panel(){
        const row=design.rows,col=design.columns;
        const rv=levels(row),cv=levels(col);
        const rl=rv.map(v=>row.labels[v]),cl=cv.map(v=>col.labels[v]);
        const cells=rv.map(r=>cv.map(c=>data.samples.filter(s=>s[row.field]===r&&s[col.field]===c)));
        const interaction=question==="interaction";
        const arm=question==="within0"?0:1;
        const cellName=(r,c)=>rl[r]+" · "+cl[c];
        $("#designSubtitle").text("Rows: "+row.name+"  ·  Columns: "+col.name);
        const table=$("#designMatrix").empty(), head=$("<thead>").appendTo(table), tr=$("<tr>").appendTo(head);
        addText(tr,"th",row.name);
        cl.forEach(name=>addText(tr,"th",name).attr("scope","col"));
        const body=$("<tbody>").appendTo(table);
        rv.forEach((v,r)=>{
            const line=$("<tr>").appendTo(body);
            addText(line,"th",rl[r]).attr("scope","row");
            cv.forEach((v,c)=>{
                const included=interaction||r===arm;
                const n=cells[r][c].length;
                const tile=$("<button>").addClass("mouse-cell").toggleClass("included",included)
                    .attr({"aria-pressed":String(selected[0]===r&&selected[1]===c),
                           "aria-label":cellName(r,c)+", "+n+" mice",type:"button"})
                    .appendTo($("<td>").appendTo(line));
                addText(tile,"strong",n+(n===1?" mouse":" mice"));
                const role=c===0?"Reference":"Comparison";
                addText(tile,"span",included?((interaction?(r===1?"A · ":"B · "):"")+role):"Outside comparison");
                tile.on("click",()=>{
                    selected=[r,c];
                    $(".mouse-cell").attr("aria-pressed","false");tile.attr("aria-pressed","true");
                    showMembers();
                });
            });
        });
        function showMembers(){
            const [r,c]=selected;
            const detail=$("#cellDetail").empty();
            addText(detail,"h3",cellName(r,c));
            addText(detail,"p",row.field+" = "+rv[r]+" · "+col.field+" = "+cv[c]);
            const list=$("<ul>").addClass("mouse-list").appendTo(detail);
            for(const s of cells[r][c])addText(list,"li",s[data.id_field]);
            if(!cells[r][c].length)addText(detail,"p","No included samples in this cell.");
        }
        showMembers();
        const questions=$("#questions").empty();
        const choices=[["interaction","Does the "+col.name+" effect differ by "+row.name+"?"],
            ...rl.map((name,r)=>["within"+r,"What is the "+col.name+" effect within "+name+"?"])];
        choices.forEach(([id,text])=>{
            const label=$("<label>").addClass("question-option").appendTo(questions);
            $("<input>").attr({type:"radio",name:"question",value:id}).prop("checked",id===question)
                .appendTo(label).on("change",()=>{
                    question=id;
                    if(id!=="interaction")selected=[id==="within0"?0:1,selected[1]];
                    panel();$("#questions input:checked").trigger("focus");
                });
            addText(label,"span",text);
        });
        $("#effectType").text(interaction?"Interaction · difference of differences":"Simple effect · within one group");
        const steps=$("#comparisonSteps").empty();
        const response=r=>cl[1]+" (n="+cells[r][1].length+") minus "+cl[0]+" (n="+cells[r][0].length+")";
        if(interaction){
            for(const r of [1,0]){
                const line=$("<p>").appendTo(steps);
                addText(line,"strong",(r===1?"A · ":"B · ")+rl[r]);
                line.append($("<br>"),document.createTextNode(response(r)));
            }
            addText(steps,"strong","Interaction = A minus B");
        }else addText(steps,"p",rl[arm]+" · "+response(arm));
        const used=(interaction?cells:[cells[arm]]).flat();
        const count=used.reduce((total,group)=>total+group.length,0);
        const groupMenu=$("#simpleGroup");
        const previousGroup=groupMenu.val();
        groupMenu.empty();
        rl.forEach((name,i)=>groupMenu.append(new Option(name,String(i))));
        groupMenu.val(interaction?(previousGroup||"0"):String(arm));
        $("#groupChoice").prop("hidden",interaction);
        $("input[name=scope]").filter(interaction?'[value="both"]':'[value="one"]').prop("checked",true);
        $("#cohortSummary").text(data.samples.length+" mice · "+row.name+" ("+rl.join(", ")+") · "+col.name+" ("+cl.join(", ")+")");
        const change=cl[0]+" to "+cl[1];
        let answer=interaction
            ? "Compare the change from "+change+" in "+rl[1]+" with the same change in "+rl[0]+"."
            : "Compare "+cl[1]+" ("+cells[arm][1].length+" mice) with "+cl[0]+" ("+cells[arm][0].length+" mice) in the "+rl[arm]+" group.";
        if(used.some(group=>!group.length))answer+=" A group is missing samples. Open Advanced design to see which one.";
        else if(used.some(group=>group.length<2))answer+=" One group has a single mouse. Check the design before analysis.";
        $("#simpleAnswer").text(answer);
        let support=count+" of "+data.samples.length+" included mice contribute to this comparison.";
        if(used.some(group=>!group.length))support+=" A required cell is empty; this comparison cannot be estimated.";
        else if(used.some(group=>group.length<2))support+=" At least one cell has only one mouse.";
        $("#support").text(support);
    }

    function controls(){
        const root=$("#axisControls").empty();
        for(const [side,caption] of [["rows","Row factor"],["columns","Column factor"]]){
            const box=$("<div>").attr("data-side",side).appendTo(root);
            const select=$("<select>").addClass("field");
            for(const field of fields)select.append(new Option(field,field));
            $("<label>").text(caption+" · sheet column").append(select).appendTo(box);
            function fill(a){
                box.find(".axis-fields").remove();
                const group=$("<div>").addClass("axis-fields").appendTo(box);
                $("<label>").text("Factor display name").append($("<input required maxlength='100'>").addClass("name").val(a.name)).appendTo(group);
                const reference=$("<select>").addClass("reference");
                for(const v of data.levels[a.field]){
                    reference.append(new Option(v,v));
                    $("<label>").text("Display label for "+v).append($("<input required maxlength='100'>")
                        .addClass("level").attr("data-level",v).val(a.labels[v])).appendTo(group);
                }
                reference.val(a.reference);
                $("<label>").text("Reference level").append(reference).appendTo(group);
            }
            select.val(design[side].field).on("change",()=>fill(axis(select.val())));
            fill(design[side]);
        }
    }
    $("#editAxes").on("submit",async function(event){
        event.preventDefault();
        const draft={};
        $("#axisControls [data-side]").each(function(){
            const box=$(this), labels=Object.create(null);
            box.find(".level").each(function(){labels[this.dataset.level]=this.value;});
            draft[this.dataset.side]={field:box.find(".field").val(),name:box.find(".name").val(),
                                      reference:box.find(".reference").val(),labels};
        });
        const button=$(this).find("button").prop("disabled",true);
        try{
            const res=await fetch(location.pathname+"/design",{method:"POST",headers:{"Content-Type":"application/json","X-Tifzoret":"workspace"},body:JSON.stringify(draft)});
            const result=await res.json();
            if(!res.ok)throw Error(result.error);
            design=result;selected=[0,0];question="interaction";panel();
            $("#factorSettings").prop("open",false);$("#editMessage").empty();
        }catch(e){$("#editMessage").text(e.message);}
        finally{button.prop("disabled",false);}
    });
    panel();controls();setMode();
})();
