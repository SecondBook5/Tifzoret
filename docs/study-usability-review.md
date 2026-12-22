# A study home for Tifzoret

The first screen should let a scientist start a study or resume one by name. After a delivery, open that study. Give its primary button to the next decision the scientist can make with the available data. Keep file receipts, running jobs, and the model specification accessible from the study.

## What happens with a real delivery

The PTEN BAM receipt contains 18 BAMs and 18 indexes totaling 82,792,049,376 bytes. Its separate table delivery contains 18 distinct sample IDs. All 18 appear as count-matrix columns, and all 18 BAM filenames recorded in the sheet match the delivered BAMs. Today the BAM receipt's setup screen asks the scientist to add a matrix and sheet to analyze expression, even with that table delivery already in the workspace.

Let the scientist explicitly attach a delivery to a named study. Show the number of exact matches, missing files, and ambiguous matches. Common identifiers such as `WT_2` can recur in other experiments. A matching filename helps verify membership *after* the scientist chooses the study. It does not establish that two studies should be merged. For an interrupted transfer, resume the outstanding files inside the same study.

## What other tools do

| Tool | What the tool documents | Design decision for Tifzoret |
|---|---|---|
| ROSALIND | Comparison groups show qualifying sample counts and expand to individual samples. [Comparison walkthrough with screenshots](https://www.rosalind.bio/en/knowledge/how-do-i-set-up-comparisons-for-my-experiment) | Make every group count clickable and show the mice on each side before running. |
| Omics Playground | Scientists can supply counts and sample annotations, define contrasts in the interface, or upload prepared comparisons. [Vendor walkthrough with videos](https://bigomics.ch/blog/how-to-upload-your-data-to-omics-playground/) | Let a lab member choose a question and let an analyst reuse a reviewed design. Both should lead to the same sample and contrast preview. |
| QIAGEN CLC Genomics Workbench | Expression tracks are associated with sample metadata. Its design panel distinguishes the tested factor from adjustment factors. [Differential expression manual](https://resources.qiagenbioinformatics.com/manuals/clcgenomicsworkbench/current/index.php?manual=Differential_Expression_RNA_Seq.html) | Verify file-to-sample associations. Expose pairing, covariates, exclusions, and reference levels in the design review. |
| iDEP | A genotype-by-treatment example explains the interaction and the role of reference levels. [Design and contrasts](https://idepsite.wordpress.com/degs/) | Show which two changes are being compared, their direction, and all four groups. |
| Partek Flow | The available actions depend on the selected data type and its stage of processing. [Task menu](https://help.partek.illumina.com/partek-flow/user-manual/task-menu) | Let a BAM-only study collect metadata, attach existing counts, or prepare an eligible audit. Let counts and matched metadata proceed to expression review independently. |
| Degust | A user can start with counts or open existing differential-expression data. [Product and real-data demo](https://degust.erc.monash.edu/) | Give a returning scientist a direct route into saved results. Distinguish an existing result from a request to fit a new model. |
| DEBrowser | Selecting genes in a summary plot reveals per-sample expression or a heatmap of the selected genes. [Interactive results walkthrough](https://www.bioconductor.org/packages/devel/bioc/vignettes/debrowser/inst/doc/DEBrowser.html) | Keep gene, contrast, groups and study version together when moving between a volcano plot, expression figure and export. |
| Galaxy | A result exposes its generating job and related input datasets through its history. [Dataset controls](https://training.galaxyproject.org/training-material/faqs/galaxy/histories_dataset_item.html) | Give every saved figure a way back to its displayed values, contrast, sample set, and analysis version. |

## The first screen to test

Start with a single PTEN study page. Show the study name, transfer or sample-matching status, and one primary action. Put file-level detail behind **View files**. After matching, show the factorial design as a two-by-two table. Use the sample sheet’s original labels and show reviewed genotype descriptions alongside them.

| Sample-sheet genotype | Baseline | B16F10 |
|---|---:|---:|
| WT (floxed control) | 4 | 5 |
| PTEN (ΔLEC) | 4 | 5 |

Record two facts independently for each question: whether a matching result exists and what the study evidence supports. A previous run can contain a perfectly browsable result for a confounded comparison. A study without an audit should say **Genetic background not assessed** when that information is relevant.

| PTEN question | Proposed action when the matching result and evidence are present |
|---|---|
| How do draining nodes respond to B16F10 within ΔLEC mice? | **Open result**. The original genetics audit supports this comparison of four baseline and five challenged mice. |
| How do draining nodes respond within floxed controls? | **Review H2 exclusion**. The unmasked comparison was flagged. The study separately verified a masked analysis. Link the qualified interpretation to that specific analysis. |
| Does the B16F10 response differ by genotype? | **See why the interaction is confounded**. The four groups contribute to the numerical interaction, but genetic background prevents attribution to PTEN. Label the historical result as exploratory wherever it is opened. |

During a run, show its current stage and action if it fails. On return, open a matching saved result directly. A color, label, or group-order change updates the figure. Changing samples or the fitted design creates a new analysis version. A direct link to a saved figure should recover the displayed data and style.

## Deciding whether the screen works

Give wet-lab colleagues the actual PTEN task without a demonstration. Ask them to attach the second delivery, identify the mice in the within-ΔLEC comparison, explain whether the interaction supports a PTEN claim, and reopen and export one existing per-mouse figure. Record where they hesitate, any help they need, wrong scientific interpretations, and unintended uploads or reruns. Repeat with a real, simpler two-group study to check whether the interface works for labs without a factorial design or BAMs. A wrong conclusion about the PTEN interaction warrants a redesign even if the user finishes quickly. [Moderated usability testing guidance](https://www.gov.uk/service-manual/user-research/using-moderated-usability-testing)

<details>
<summary>Logo source</summary>

Three RNA strands connect the crossbars of the **f** and the final **t**. Short tabs represent nucleotides, and the upper strand folds into a paired stem-loop. The portal uses the [scalable SVG](../src/tifzoret/web_assets/tifzoret-rna.svg). A [transparent PNG](brand/tifzoret-rna.png) is available for slides. Visual references included [scDiffEq](https://www.scdiffeq.com/), [CellRank](https://cellrank.readthedocs.io/en/stable/), and [MultiQC](https://seqera.io/multiqc/).

The built-in image generation tool produced the artwork. The web asset traces the four ink colors as vector paths. Final edit prompt:

> Edit the supplied Tifzoret wordmark. Keep the single word, exact spelling Tifzoret, midnight-indigo geometric sans letterforms, spacing and baseline. Keep the graceful arcs joining ONLY the crossbars of the f and final t. Change those arcs themselves into unmistakable illustrated RNA single strands. Each colored line is a continuous single-stranded RNA backbone with a few short nucleotide tabs projecting from just one side at irregular staggered intervals. Give the upper cobalt strand one elegant, biologically recognizable RNA stem-loop at the crest over the o/r: the strand folds back on itself for a short stem, with three perpendicular paired-base rungs and a rounded open loop at the tip, then continues along its arc. Orient the tapered stem-loop diagonally along the flow, not sticking up like an antenna. The other two indigo/teal arcs stay largely unpaired, articulate 5-7 neat base tabs on each, use generous negative space between strands. Make the three strands legible at 170px header width; slightly simplify the overlaps and use optically substantial strokes. The broad wavelike silhouette stays. One word only, no base letters or labels, no free-standing icon, DNA double helix, decorative orbit, serif, tile, gradient, noise or shadows. Clean flat vector-like artwork, transparent background, wide composition, all lettering and arcs fully inside the frame.

</details>
