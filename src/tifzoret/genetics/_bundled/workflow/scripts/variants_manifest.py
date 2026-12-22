"""Module 02a — the alignment manifest and sample-name map for joint calling.

WHY THIS EXISTS AS A FILE RATHER THAN AS INLINE LOGIC. bcftools takes sample names
from each alignment's @RG SM tag, which is set by whatever produced the BAM and
frequently differs from the analysis-facing name — sequencing cores emit identifiers
like ``WT_2_IGO_18572_C_1``. If those names reach the VCF, every downstream join
against the sample sheet or the expression matrix fails, or worse silently matches
nothing.

So the manifest fixes two things at once: the ORDER alignments are passed in, and the
names they should carry afterwards. ``bcftools reheader`` replaces sample names
POSITIONALLY, so the two files must agree line for line — which is exactly the kind
of invariant that belongs in one place with an assertion on it, rather than spread
across a shell pipeline.

NOTE ON STYLE. No ``from __future__ import annotations`` here, and none in any
Snakemake ``script:`` written in Python: Snakemake prepends a preamble that defines
``snakemake``, which pushes a future import off the first line and makes the file a
SyntaxError. The failure surfaces as an empty log and ``message: None``, so it is
worth stating rather than rediscovering.
"""

import sys
import traceback
from pathlib import Path

snakemake = globals()["snakemake"]  # injected by Snakemake's preamble


def main() -> str:
    """Write the alignment list and the matching sample-name map, and summarise it."""
    bams = [str(p) for p in snakemake.input.bams]
    names = [str(n) for n in snakemake.params.names]

    if len(bams) != len(names):
        raise SystemExit(
            f"{len(bams)} alignments but {len(names)} sample names.\n"
            "  fix: bcftools reheader replaces names positionally, so these must "
            "correspond one to one; the mismatch means the sample sheet and the "
            "resolved BAM list have diverged."
        )
    duplicated = sorted({n for n in names if names.count(n) > 1})
    if duplicated:
        raise SystemExit(
            f"duplicate sample names: {', '.join(duplicated)}.\n"
            "  fix: VCF sample names must be unique or every per-sample field "
            "becomes ambiguous. Give each row of the sample sheet a distinct name."
        )

    bamlist = Path(snakemake.output.bamlist)
    bamlist.parent.mkdir(parents=True, exist_ok=True)
    bamlist.write_text("".join(f"{p}\n" for p in bams), encoding="utf-8")

    # Order must match the alignment list, for the positional reason above.
    Path(snakemake.output.names).write_text("".join(f"{n}\n" for n in names), encoding="utf-8")

    return f"{len(bams)} alignments, {len(names)} sample names\n" + "".join(
        f"{n}\t{p}\n" for n, p in zip(names, bams, strict=True)
    )


# Everything, including the traceback, goes to the declared log. A Snakemake script
# that dies with its diagnosis on stderr reports "message: None" against an empty log
# file, which is the least useful failure this project has produced.
log_path = Path(str(snakemake.log[0]))
log_path.parent.mkdir(parents=True, exist_ok=True)
try:
    summary = main()
except BaseException:
    log_path.write_text(traceback.format_exc(), encoding="utf-8")
    traceback.print_exc()
    sys.exit(1)
log_path.write_text(summary, encoding="utf-8")
