"use strict";
(function(){
    const form=document.querySelector("#reviewUpload"), match=$("#matchIds"), notice=$("#uploadNotice");
    $(form).find(":file").on("change",()=>{match.empty().prop("hidden",true);notice.empty();});
    $(form).on("submit",async event=>{
        event.preventDefault();
        const data=new FormData(form), mapping=Object.create(null);
        match.find("select").each(function(){mapping[this.dataset.column]=this.value;});
        data.set("mapping",JSON.stringify(mapping));
        const controls=$(form).find(":input").prop("disabled",true);
        notice.text("Checking counts and matching samples…");
        try{
            const res=await fetch("/experiment-review",{method:"POST",headers:{"X-Tifzoret":"workspace"},body:data});
            if(res.status===413)throw Error("The selected files exceed the workspace upload limit.");
            const body=await res.json();
            if(res.ok){location.assign(body.url);return;}
            if(res.status===422){
                match.empty().prop("hidden",false).append($("<h3>").text("Match sample IDs"),
                    $("<p>").text("Only in matrix: "+(body.unexpected.join(", ")||"none")),
                    $("<p>").text("Only in sheet: "+(body.missing.join(", ")||"none")));
                if(body.missing.length===body.unexpected.length){
                    for(const name of body.unexpected){
                        const select=$("<select required>").attr("data-column",name).append(new Option("Select the matching sample",""));
                        for(const id of body.missing)select.append(new Option(id,id));
                        match.append($("<label>").text("Matrix column "+name).append(select));
                    }
                    notice.text("Confirm each match using your core’s records, then review again.");
                }else notice.text("Choose a corrected file so each mouse has one matrix column and one sheet row.");
            }else throw Error(body.error||"Could not review this upload.");
        }catch(error){notice.text(error.message);}
        finally{controls.prop("disabled",false);}
    });
})();
