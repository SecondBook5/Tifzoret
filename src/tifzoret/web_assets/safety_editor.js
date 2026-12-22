"use strict";
const defaults=JSON.parse($("#defaults").text());
const source=document.body.dataset.source;
const storageKey="figure-style-v1:"+location.pathname+":"+source;
let style=structuredClone(defaults), timer, revision=0, previousUrl;
try {
    const saved=JSON.parse(localStorage.getItem(storageKey));
    if(saved && saved.rows?.length===defaults.rows.length && saved.colors)style=saved;
} catch {}
function populate(){
    $("#panelTitle").val(style.title);
    $("[data-color]").each(function(){this.value=style.colors[this.dataset.color];});
    const rows=$("#rowSettings").empty();
    style.rows.forEach((r,i)=>{
        const line=$("<div>").addClass("editor-row").appendTo(rows);
        $("<label>").text(r.id).append($("<input>").attr("maxlength",100).val(r.label)
            .on("input",function(){r.label=this.value;update();})).appendTo(line);
        for(const [direction,offset] of [["Up",-1],["Down",1]]){
            $("<button>").text(direction).attr("aria-label","Move "+r.id+" "+direction.toLowerCase())
                .prop("disabled",i+offset<0||i+offset>=style.rows.length).on("click",()=>{
                    style.rows.splice(i,1);style.rows.splice(i+offset,0,r);populate();update();
                }).appendTo(line);
        }
    });
}
async function renderImage(fmt){
    const response=await fetch(location.pathname+"/"+fmt,{method:"POST",
        headers:{"Content-Type":"application/json","X-Tifzoret":"workspace"},body:JSON.stringify({...style,source})});
    if(!response.ok)throw new Error((await response.json()).error||"Rendering failed.");
    return URL.createObjectURL(await response.blob());
}
function update(){
    const version=++revision;
    clearTimeout(timer);$("#renderState").text("Rendering…");$("[data-format]").prop("disabled",true);
    timer=setTimeout(async()=>{
        try{
            const url=await renderImage("svg");
            if(version!==revision){URL.revokeObjectURL(url);return;}
            $("#panelPreview").attr("src",url);
            if(previousUrl)URL.revokeObjectURL(previousUrl);
            previousUrl=url;$("[data-format]").prop("disabled",false);
            try{localStorage.setItem(storageKey,JSON.stringify(style));$("#renderState").text("Edits saved in this browser.");}
            catch{$("#renderState").text("Preview ready.");}
        }catch(error){if(version===revision)$("#renderState").text(error.message);}
    },200);
}
$("#panelTitle").on("input",function(){style.title=this.value;update();});
$("[data-color]").on("input",function(){style.colors[this.dataset.color]=this.value;update();});
$("#resetStyle").on("click",()=>{style=structuredClone(defaults);populate();update();});
$("[data-format]").on("click",async function(){
    const fmt=this.dataset.format;
    try{
        const url=await renderImage(fmt), link=document.createElement("a");
        link.href=url;link.download="Fig4_contrast_safety."+fmt;link.click();
        setTimeout(()=>URL.revokeObjectURL(url),15000);
    }catch(error){$("#renderState").text(error.message);}
});
populate();update();
