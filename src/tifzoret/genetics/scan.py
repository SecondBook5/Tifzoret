"""Build a sample sheet by scanning a directory of FASTQ files.

Sequencing deliveries arrive as a directory tree of per-lane, per-read files, and
turning that into a sample sheet by hand is both tedious and a common source of
silent error: a sample missing one lane, or an R2 quietly paired with the wrong
R1, produces a run that completes and is wrong.

This module infers the structure instead. It parses the Illumina convention

    <sample>_S<n>_L<lane>_R<read>_<chunk>.fastq.gz

and groups files into one row per sample, with lanes joined by commas in the
order they were sequenced. Anything it cannot parse is reported rather than
dropped, and structural asymmetries between samples — differing lane counts,
unpaired reads — are surfaced as warnings, because they are usually mistakes and
occasionally deliberate.
"""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from tifzoret.genetics.errors import SampleSheetError

#: Illumina file naming. The chunk suffix is optional because some deliveries
#: omit it, and the lane is optional because pre-demultiplexed files may not
#: carry one.
ILLUMINA = re.compile(
    r"^(?P<sample>.+?)"
    r"(?:_S(?P<snum>\d+))?"
    r"(?:_L(?P<lane>\d+))?"
    r"_R?(?P<read>[12])"
    r"(?:_(?P<chunk>\d+))?"
    r"\.(?:fastq|fq)\.gz$"
)

#: Extensions treated as read files.
SUFFIXES = (".fastq.gz", ".fq.gz")


@dataclass
class ScanResult:
    """Outcome of a FASTQ directory scan.

    Attributes
    ----------
    reads
        Sample name to read number to ordered list of paths.
    unparsed
        Files that matched a FASTQ extension but not the naming pattern.
    warnings
        Structural observations worth a human's attention.
    """

    reads: dict[str, dict[int, list[Path]]] = field(default_factory=dict)
    unparsed: list[Path] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def samples(self) -> list[str]:
        """Sample names, sorted."""
        return sorted(self.reads)

    @property
    def paired(self) -> bool:
        """Whether every sample has both read ends."""
        return all(2 in ends and ends[2] for ends in self.reads.values())


def scan_fastqs(
    directory: str | Path,
    *,
    pattern: str | None = None,
    strip: str | None = None,
) -> ScanResult:
    """Scan ``directory`` recursively and group FASTQ files by sample and read.

    Parameters
    ----------
    directory
        Root to search. Searched recursively, so a delivery of per-sample
        subdirectories works unchanged.
    pattern
        Optional regex replacing the Illumina convention. It must define named
        groups ``sample`` and ``read``, and may define ``lane``.
    strip
        Optional regex removed from each inferred sample name. Deliveries often
        prefix directories or filenames with a tracking identifier that should not
        become part of the analysis-facing name.

    Returns
    -------
    ScanResult
        Grouped reads, unparsed files, and warnings.

    Raises
    ------
    SampleSheetError
        If the directory is absent or contains no FASTQ files.
    """
    root = Path(directory)
    if not root.is_dir():
        raise SampleSheetError(f"not a directory: {root}")

    regex = re.compile(pattern) if pattern else ILLUMINA
    files = sorted(p for p in root.rglob("*") if p.name.endswith(SUFFIXES))
    if not files:
        raise SampleSheetError(
            f"no FASTQ files under {root}\n"
            f"  Fix: expected files ending in {' or '.join(SUFFIXES)}"
        )

    result = ScanResult()
    # (sample, read) -> list of (lane, path), so lanes can be ordered before joining
    staged: dict[tuple[str, int], list[tuple[int, Path]]] = defaultdict(list)

    for path in files:
        match = regex.match(path.name)
        if not match:
            result.unparsed.append(path)
            continue
        groups = match.groupdict()
        sample = groups["sample"]
        if strip:
            sample = re.sub(strip, "", sample)
        sample = sample.strip("_-. ")
        lane = int(groups["lane"]) if groups.get("lane") else 0
        staged[(sample, int(groups["read"]))].append((lane, path))

    for (sample, read), entries in staged.items():
        # Sort by lane then name so the R1 and R2 lists are always parallel; if
        # they were not, reads would be paired across lanes and every downstream
        # result would be quietly wrong.
        entries.sort(key=lambda t: (t[0], t[1].name))
        result.reads.setdefault(sample, {})[read] = [p for _, p in entries]

    _check_structure(result)
    return result


def _check_structure(result: ScanResult) -> None:
    """Populate warnings for structural asymmetries between samples."""
    if result.unparsed:
        names = ", ".join(p.name for p in result.unparsed[:5])
        result.warnings.append(
            f"{len(result.unparsed)} file(s) did not match the naming pattern and "
            f"were ignored: {names}"
        )

    lane_counts = {s: len(ends.get(1, [])) for s, ends in result.reads.items()}
    if len(set(lane_counts.values())) > 1:
        detail = ", ".join(f"{s}={n}" for s, n in sorted(lane_counts.items()))
        result.warnings.append(f"samples contribute differing numbers of read-1 files: {detail}")

    for sample, ends in sorted(result.reads.items()):
        n1, n2 = len(ends.get(1, [])), len(ends.get(2, []))
        if n2 and n1 != n2:
            result.warnings.append(
                f"{sample}: {n1} read-1 file(s) but {n2} read-2 file(s); "
                "paired files must correspond one to one"
            )
        if not n1:
            result.warnings.append(f"{sample}: no read-1 file found")


def write_sheet(
    result: ScanResult,
    path: str | Path,
    *,
    extra_columns: list[str] | None = None,
    header_comment: str | None = None,
) -> Path:
    """Write a sample sheet from a scan result.

    Metadata columns are emitted empty for the user to fill, since a directory
    listing cannot know the experimental design. Leaving them present but blank is
    deliberate: it is a prompt rather than a silent omission.

    Parameters
    ----------
    result
        A scan result.
    path
        Destination TSV.
    extra_columns
        Metadata column names to emit, empty.
    header_comment
        Optional comment lines placed above the header.

    Returns
    -------
    pathlib.Path
        The path written.
    """
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)

    columns = ["sample", *(extra_columns or []), "fastq_1"]
    if result.paired:
        columns.append("fastq_2")

    lines: list[str] = []
    if header_comment:
        lines += [f"# {line}" for line in header_comment.splitlines()]
    lines.append("\t".join(columns))

    for sample in result.samples:
        ends = result.reads[sample]
        row = [sample] + ["" for _ in (extra_columns or [])]
        row.append(",".join(str(p) for p in ends.get(1, [])))
        if result.paired:
            row.append(",".join(str(p) for p in ends.get(2, [])))
        lines.append("\t".join(row))

    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
