"use strict";

const runKey = document.body.dataset.run;
const base = "/genetics/" + runKey;
const headers = {"X-Tifzoret": "workspace"};

function showError(xhr) {
    $("#notice").text(xhr.responseJSON?.error || "Request failed (" + xhr.status + ").");
}

$("[name=source]").on("change", function () {
    const preset = this.value !== "custom";
    $("#custom").prop("hidden", preset).find(":input").prop("disabled", preset);
}).trigger("change");

$("#bamForm").on("submit", function (event) {
    event.preventDefault();
    const button = $(this).find("button").prop("disabled", true);
    $("#notice").text("Checking alignments, indexes and study design…");
    $.ajax({
        url: "/genetics/prepare", method: "POST", data: new FormData(this),
        contentType: false, processData: false, headers
    }).done(data => location.assign(data.url)).fail(showError).always(() => button.prop("disabled", false));
});

function refresh() {
    $.getJSON(base + "/status").done(data => {
        $("#status").text(data.status + (data.progress ? " · " + data.progress.done + " of " +
            data.progress.total + " steps complete" : ""));
        $("#runProgress").prop("hidden", !data.progress);
        if (data.progress) $("#runProgress").prop({max:data.progress.total, value:data.progress.done});
        $("#notice").empty();
        $("#log").text(data.log);
        $("#run").prop("hidden", !["ready", "failed", "interrupted"].includes(data.status));
        const links = $("#links").empty();
        const files = ["preflight.txt", "samples.tsv", "analysis.yaml"];
        if (data.source_sheet) files.push("core_samples.tsv");
        if (data.log) files.push("run.log");
        if (data.verdicts) files.push("contrast_safety.tsv", "ancestry_verdict.tsv", "divergence_summary.tsv", "presence_absence_summary.tsv", "per_sample_qc.tsv", "contig_concordance.tsv");
        for (const file of files) links.append($("<a>").attr("href", base + "/files/" + file).text(file), " ");
        if (data.verdicts) {
            const section = $("#verdicts").prop("hidden", false);
            section.find("article").remove();
            for (const row of data.verdicts) {
                $("<article>").append($("<h3>").text(row.contrast), $("<p>").text(row.cells),
                    $("<p>").text(row.recommendation),
                    $("<small>").text("Worst pair · " + row.worst_pair_fixed + " fixed differences · " +
                        row.worst_pair_presence_absence + " presence/absence intervals")).appendTo(section);
            }
        }
        if (data.status === "running") setTimeout(refresh, 5000);
    }).fail(xhr => {
        showError(xhr);
        if (xhr.status !== 404) setTimeout(refresh, 10000);
    });
}

$("#run").on("click", function () {
    const button = $(this).prop("disabled", true);
    $.ajax({url: base + "/run", method: "POST", headers})
        .done(refresh).fail(showError).always(() => button.prop("disabled", false));
});
if (runKey) refresh();
