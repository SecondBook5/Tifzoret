# Study workspace

## Receive a core delivery

Receiving a delivery is four steps in the browser.

1. Open **Studies**, choose **New study**, then **Choose folder** to select the
   delivery from your core, including its subfolders. **Choose files** adds
   individual files to the same selection. A delivery may be a count matrix,
   BAMs with optional BAI or CSI indexes, or both, plus one optional sample
   sheet. Add more folders or files before uploading.
2. Review the detected tables and choose **Count matrix**, **Sample sheet** or
   **Skip file** for each. A table whose name is not recognized starts on
   **Skip file**, so nothing is imported by guess. Expand the BAM list to
   include or exclude individual alignments and indexes. The folder picker
   skips hidden entries and unrelated file types.
3. Confirm or enter the study name and select **Create study and upload**. When
   adding files to a study that already exists, name the delivery and select
   **Upload files** instead.
4. On the completed receipt, select **Open study**.

**Workspace tools → File receipts** lists completed and interrupted deliveries.
Each receipt shows relative paths, file types, exact sizes and transfer status.

For a large transfer, **Pause upload** stops after the current chunk. After closing the browser or losing the connection, reopen the receipt, reselect the original folders or unfinished files and choose **Resume upload**. Choosing the original folder preserves the identity of files with identical names in different subfolders. The browser checks previously received chunks against the selected file before sending the remainder.

Expand **Files and analyses** in an open study to attach a complementary delivery already in the workspace or to upload more files to this study. SQLite records the association and the original bytes stay with each receipt. Choose **Verify and link** to reuse an existing analysis. Tifzoret checks the count table and the original sample annotations against its saved inputs. An analysis without the necessary input files can still be opened independently under **Saved analyses**.

Select a group count in **Study design** to see its sample IDs. Select a title under **Study questions** to see the exact groups in that saved contrast, its direction, and its genetics verdict. **Explore gene expression** and **View audit evidence** keep that contrast selected. Membership comes from the run’s saved samples and its factor levels or nonzero model-cell weights. Missing membership or audit evidence is shown explicitly. A study may install a `study-guide.json` under its run ID to supply group labels and question wording. Optional guides supply wording only; the audit record supplies the verdict.

For new mouse or human counts, open **Compare two groups** or **Review a two-factor design**. Select the organism and the genome build used by the core. Choose one or more pathway collections (Hallmark, Reactome or Gene Ontology biological process). The engine resolves those collections for the selected organism and records them in the run configuration and resource receipt. If the core supplied an ID-to-symbol mapping, you can upload it with the design.

In the factorial form, choose a response factor, a modifying factor, and the reference level for each. Check the sample IDs in each of the four cells. Tifzoret estimates the response within both modifier levels from one model, then subtracts the reference-level response from the comparison-level response. The Pathways view opens the saved engine panel. **Download original PDF** and **Download original PNG** retrieve that file directly. An interrupted native expression run can be reopened and continued with **Resume interrupted analysis**.

For an alignment delivery, expand **Files and analyses** and select **Set up BAM audit** or **Open BAM audit**.

The Flask uploads blueprint writes original file bytes in 8 MiB chunks under `uploaded-studies/<delivery-id>/` beside the study root. SQLite in the study root records the manifest, verified chunk hashes and committed byte offsets. Back up the file directory and database together.


## Open a study

Open **Tifzoret** from the desktop or visit [Studies](http://localhost:8531/). Search by name across your studies and saved analyses. Select a study title for its overview, or use its action to resume a transfer, review samples, check analysis progress, or go to saved study questions. **Saved analyses** also opens older runs independently. **Workspace tools** provides direct access to file receipts, the expression library and genetics audits. On small screens, use **Menu** to reach these destinations.

**Job tracker** shows running analyses first, followed by runs needing attention, checked inputs ready to run, and completed analyses. It refreshes every five seconds while visible. Progress measures completed workflow steps and appears when the engine reports a total. Select a study name to open its run. Submitted analyses continue after the browser closes. File transfers require their upload tab to stay open.

Use **Active contrast** to change the comparison. **Genes** shows differential expression and per-sample CPM. **Results tables** exposes the underlying engine tables. **Figures** offers existing exports and **Figure builder** saves heatmap recipes. **Pathways** and **Interaction** appear when the run has their required outputs. A report-only release can have effect estimates and figures without per-sample counts. A run attached to an audit profile also exposes the saved genetics verdict for its selected contrast.

## Explore pathways for a study question

Open a study question and choose **Explore pathways**. The cohort at the top is the cohort for that question. Search by pathway name, collection or ID, then select a result. The normalized enrichment score (NES) and false discovery rate (FDR) come from the saved analysis. The leading edge is the subset of ranked genes contributing most to the score; it does not identify causal genes.

Choose a saved question, then a pathway and a gene within it, for example **Hallmark E2F targets → Cdk1**. The expression panel opens on the same page, showing one point per sample and a table of raw counts and counts per million (CPM) for the samples in that contrast. Selecting a different pathway clears the previous gene. Copy the page URL to reopen the same pathway and gene.

In a factorial run, selecting a pathway also shows both within-group responses and the fitted interaction together. Each contrast has its own ranked enrichment result, change in sample-level pathway scores, FDR for each test, and genetics verdict. **Audit evidence** shows the counts behind that verdict. **Open plot and genes** keeps the pathway selected when switching contrasts. A positive interaction means a larger comparison-versus-reference change in the modified group than in the control group. Contrasts the audit flags for genetic background confounding are marked as such.

**Pathway activity heatmap** opens the interaction’s original Tifzoret panel (`gsva_heatmap`). Download its saved PDF or PNG directly. The panel lists the pathways chosen when the study ran. A pathway can be scored by the run and still fall outside the pathways that figure displays.

Choose **Selected pathway · 18 mice** to display E2F with the engine’s Figure 1F heatmap renderer. Each column represents one mouse, with baseline and B16F10 side by side within each genotype. Cell labels give the saved pathway scores. Cell colors show each score relative to the study mice (row z-score, saturated at ±1.5). The printed caption gives the fitted score interaction, its FDR and the genetics verdict. Open **See all 18 scores** to download the full-precision values. **Edit figure style** changes the title, condition-strip colors and mouse labels. Export the selection as PDF, 600-dpi PNG or editable SVG. SVG export uses MuPDF’s `mutool` to preserve text from the engine PDF.

**Export PDF** saves the vector figure; **PNG · 600 dpi** saves its raster counterpart. Both use the engine’s four-track publication panel: running enrichment score, gene hits, rank color strip, and signed ranking statistic. Under **Edit publication style**, change the title or either effect color and select **Apply style** before exporting. **Download leading-edge genes (TSV)** includes the stable gene IDs, contrast statistics, and any recorded genetics flags.

The pathway list reads the contrast’s `fgsea.tsv`. Rendering requires its matching `curve_inputs.rds`; gene expression requires the run’s count matrix and sample membership. A release missing those inputs can still display its saved pathway results. Browsing and exporting do not refit the model or rerun enrichment.

## Runtime and storage

The configured workstation serves a loopback Apache listener, which proxies to Gunicorn over a Unix socket. The [local launcher](../deploy/local/start) selects the workstation’s provisioned Python and R tools. Its paths are installation-specific. [Gunicorn’s entry point](../src/tifzoret/study_ui.py) creates the Flask application. For a different deployment, install the package with its UI and workflow extras, configure the analysis runtime, and point the WSGI server at the same entry point. The current web app is designed for a trusted local workstation; shared hosting requires an access-control design.

| Data | Location and lifecycle |
|---|---|
| Native studies | Under `TIFZORET_STUDIES`, defaulting to `~/.local/share/tifzoret/studies`. Each run has its own input snapshot, project configuration, log, status, and engine outputs. |
| Linked studies | The library records the source result directory. Keep that drive mounted to browse or export. |
| Library and heatmap recipes | `library.sqlite3` in the study root. Removing a study changes its library visibility. Restore it from **Removed studies**. Back up the database along with native study directories and linked sources. |
| Pathway previews | Engine curve exports are cached under `pathway-previews` and selected pathway heatmaps under `pathway-heatmaps`, both beside the study root. The original heatmap is served directly from the run. |
| Table column order | Browser local storage, scoped by study and table. Original TSV exports retain the engine’s column order. |

## Follow a request through the code

The [app factory](../src/tifzoret/web/__init__.py) sets configuration, registers the blueprints, and installs common request checks. Each blueprint owns a user-facing capability.

| Capability | Owner |
|---|---|
| Open, remove, or restore a study; read job status | [studies.py](../src/tifzoret/web/studies.py) and [SQLite metadata](../src/tifzoret/library.py) |
| Preview inputs and submit a two-group or factorial run | [setup.py](../src/tifzoret/web/setup.py) delegates configuration and process launch to [workspace.py](../src/tifzoret/workspace.py) |
| Resolve local or registered outputs, manifests, and contrasts | [store.py](../src/tifzoret/web/store.py) |
| Filter result tables, download saved artifacts, or compare effects | [results.py](../src/tifzoret/web/results.py) |
| Select a volcano point and export gene expression | [genes.py](../src/tifzoret/web/genes.py) and [volcano.js](../src/tifzoret/web_assets/volcano.js) |
| Build, save, and render a heatmap | [figures.py](../src/tifzoret/web/figures.py) |
| Inspect enrichment and export the selected pathway | [pathways.py](../src/tifzoret/web/pathways.py) and [export_curve.R](../src/tifzoret/workflow/scripts/04_enrichment/export_curve.R) |
| Display contrast safety and cohort evidence | [audits.py](../src/tifzoret/web/audits.py) reads the record prepared by the [audit adapter](../src/tifzoret/contrast_audit.py). See [the genetics execution path](architecture.md#following-a-genetics-run) for how the evidence is produced. |

From a study question, choose **Explore gene expression** and click a volcano point or search by symbol or stable ID. The panel shows each included sample’s raw count and counts per million (CPM). The model log₂ fold change and adjusted P come from the saved differential expression table. **Edit publication style** changes the title, group labels, colors, and display order. Applied group settings are saved in this browser for the contrast and titles are saved per gene. **Restore defaults** recovers the run’s publication palette.

**Export PDF**, **Editable SVG**, and **PNG · 600 dpi** use the same renderer as the preview. **Download TSV** includes sample IDs, model groups, displayed labels, raw counts, library sizes, CPM, gene ID, and contrast. A within-group preset follows the per-sample panels the study's own figure script defines, and the study guide maps its colours to saved model cell keys. Reordering the groups keeps their identities and fitted effect direction.

The [workspace template](../src/tifzoret/web/templates/workspace.html) includes a named partial for each view. [study_views.js](../src/tifzoret/web_assets/study_views.js) selects tabs and wires up interaction, audit, and pathway browsing. [factorial.js](../src/tifzoret/web_assets/factorial.js) handles factorial setup. Static URLs remain under `/web_assets/`.

## Verify a change

Use `create_app(study_root=tmp_path)` and Flask’s test client for isolated HTTP tests. Run `pytest -q tests/test_study_ui.py tests/test_docs_nav.py` with the UI extras installed. For changes to gene or pathway export, also exercise a completed study: select a contrast and gene or term, inspect the source values, download the figure, and verify the file opens. The general [architecture guide](architecture.md) describes the engine contracts that these views consume.

## Run the contrast-safety audit

Open a factorial study attached to an audit profile and select **Genetics audit**. **Check inputs** runs genetics validation and preflight, checks the expression sample IDs and both factor assignments against the genetics sheet, and checks for the four upstream ancestry evidence files. Expand the input report to see module availability and the design cells.

**Run contrast audit** repeats those checks and executes the packaged Snakemake ancestry-report rule in a new job directory. It uses a copy of the existing divergence windows, haplotype blocks, divergence summary, and presence/absence summary. Variant calling and upstream genotype processing remain available through the [genetics CLI](cli.md#cohort-genetics). The job can finish after the browser closes. Open its log or download its verdicts and receipt from **Audit runs**.

Each successful run publishes its verdict for the current study. The gene and pathway views use that published contrast mapping. A failed run retains its log and the previous successful verdict. Job files live under the native study directory in `genetics-jobs/<job-id>/`. The receipt records the input check, upstream evidence hashes, and the hash of the resulting safety table.

The browser worker is implemented in [genetics_jobs.py](../src/tifzoret/genetics_jobs.py), with HTTP routes in [audits.py](../src/tifzoret/web/audits.py). An audit expects the integrated genetics dependencies, the study's own genetics repository, and the provisioned Snakemake and R executables on the workstation. Profiles are read from `TIFZORET_AUDIT_PROFILES` or `~/.config/tifzoret/audit-profiles`; each names its repository, working directory and evidence paths, and may set the variables its genetics config expands. `TIFZORET_GENETICS_WORK` overrides the working directory and `TIFZORET_AUDIT_INPUTS` the preset's input directory.

## Start a genetics audit from core BAMs

Open **BAM genetics audits** in the study library. Choose a registered cohort, or choose **My core’s BAMs** and upload a tab-delimited sample sheet. Each row needs a unique sample ID and a value for each design factor. For a folder containing `<sample>.bam` files, enter the folder once. For other layouts, provide a `bam` column. Standard `.bam.bai` and `.bai` indexes are detected automatically. Provide a `bai` column for other names or ambiguous matches. Windows drive paths and Linux paths are supported on the local WSL workstation. Select the species, expected heterozygosity and BAM chromosome naming convention. Supply the uncompressed reference FASTA used for alignment and a matching plain or gzipped GTF.

1. Select **Check inputs**. Tifzoret checks BAM integrity, indexed access, cohort header compatibility, the sample sheet and the engine configuration. Open the preflight report to review group sizes and design warnings.
2. Select **Run from BAMs**. The worker prepares a reference, calls variants jointly across samples, runs genotype QC, measures allele-frequency and coverage differences between groups, and generates the contrast-safety report. Genome-wide runs can take hours. The run continues after you close the browser while the workstation and WSL remain running.
3. Reopen the run from **Genetics runs**. Each contrast shows the participating cells and the engine’s interpretation. Download the safety table and the supporting divergence and presence/absence summaries. The calls concern expressed, covered loci and the supplied study design.

From an expression study, use **Genetics audit → Set up or reopen a BAM audit for this study**. Tifzoret checks that its sample IDs match the uploaded cohort and lists linked runs together. Review the design columns in the BAM sheet when comparing the resulting verdict with an expression contrast.

The [BAM workflow adapter](../src/tifzoret/bam_genetics.py) launches the integrated genetics CLI. The [Flask blueprint](../src/tifzoret/web/bam_genetics.py) manages setup, status and downloads. New runs live in a dedicated `bam-genetics/<run-id>/` directory beside the study root. Each directory contains the configuration, sample sheet, links to primary inputs, reference products, results and logs. Keep the original inputs at their recorded locations. This workflow can start independently of an expression study or a prior genetics run. Its report is available on the genetics run page. Optional analyses such as VEP, ASE and QTL mapping are configured separately through the genetics CLI.

The UI service needs the genetics Python dependencies and the genetics executables on its PATH. Set `TIFZORET_GENETICS_BIN` to the directory containing samtools, bcftools, bgzip, tabix, bedtools and PLINK 2 if these tools are provisioned separately. Register reusable local cohorts in `~/.config/tifzoret/genetics-presets.yaml` or set `TIFZORET_GENETICS_PRESETS` to an alternative registry. Key each entry by a short ID and give it a `title`, a `config` path to the study’s genetics YAML, and a `variables` mapping for any path placeholders in the config and sample sheet. Each run reads the primary inputs and writes its own outputs.

### Edit the contrast-safety publication panel

In an audited study’s **Figures** tab, select **Edit contrast-safety figure**. The editor is also linked beside Figure 4 in the BAM audit’s published genetics figures. Change the title, heat and verdict colors, or the displayed contrast labels. Use **Up** and **Down** to reorder the rows. Each row keeps its original contrast ID, evidence counts and verdict.

Preview and export use the same renderer. SVG keeps text editable, PDF embeds fonts, and PNG exports at 300 dpi. The exported metadata records the source safety table’s SHA-256. Valid edits are saved in this browser for the study and evidence version. **Restore publication defaults** resets the local design. The source table and original PDF remain available.

## Review a factorial experiment before analysis

From the study library, open **Review my experiment** and upload the raw count matrix and sample sheet. The first matrix column contains unique gene IDs. Each remaining column must match one sample in the sheet. If IDs differ, the review lists both sets and lets you confirm a one-to-one mapping or replace the file. A 2 × 2 review needs two complete, two-level factors. Rows explicitly marked for exclusion are reported in the file summary.

Click a design cell to see the exact sample IDs. Choose a within-group question to highlight the reference and comparison for one row, or the interaction to compare the two row effects. Use **Factor labels and reference levels** to select the sheet columns, adjust the displayed names and change the direction. Missing or singly represented cells appear in the comparison preview.

Uploaded originals, the validated review and any saved factor labels live under `experiment-reviews/<id>/` inside the study root. Reopen the review from the library or its URL. This screen previews the design before model fitting.
