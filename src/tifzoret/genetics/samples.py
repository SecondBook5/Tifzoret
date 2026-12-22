"""Sample-sheet parsing and validation.

The sample sheet is a TSV. One column is mandatory (``sample``); which of the
remaining columns are mandatory depends on ``input_mode``. Every other column is
treated as sample metadata and becomes available as a design factor, so adding a
covariate to an analysis means adding a column, not editing code.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

import pandas as pd

from tifzoret.genetics.config import expand_vars
from tifzoret.genetics.errors import ConfigError, SampleSheetError

#: Columns holding filesystem paths, and so subject to ``${VAR}`` expansion.
_PATH_COLUMNS = ("fastq_1", "fastq_2", "bam", "bai")

#: Column naming the sample; must be unique and filesystem-safe.
ID_COLUMN = "sample"

#: Columns required for each entry point.
REQUIRED_BY_MODE: dict[str, tuple[str, ...]] = {
    "fastq": ("fastq_1",),
    "bam": ("bam",),
}

#: Columns that are structural rather than metadata, and so are not design factors.
_RESERVED = frozenset({ID_COLUMN, "fastq_1", "fastq_2", "bam", "bai", "strandedness", "unit"})


@dataclass(frozen=True, slots=True)
class SampleSheet:
    """A validated sample sheet.

    Attributes
    ----------
    table
        The sheet as a :class:`pandas.DataFrame`, indexed by sample name.
    input_mode
        Either ``"fastq"`` or ``"bam"``.
    path
        Where the sheet was read from.
    """

    table: pd.DataFrame
    input_mode: str
    path: Path

    def __len__(self) -> int:
        """Return the number of samples."""
        return int(self.table.shape[0])

    def __iter__(self) -> Iterator[str]:
        """Iterate over sample names in sheet order."""
        return iter(self.names)

    @property
    def names(self) -> list[str]:
        """Sample names, in the order given in the sheet."""
        return [str(x) for x in self.table.index]

    @property
    def factors(self) -> list[str]:
        """Metadata columns usable as design factors."""
        return [c for c in self.table.columns if c not in _RESERVED]

    @property
    def paired(self) -> bool:
        """Whether the sheet describes paired-end reads."""
        return "fastq_2" in self.table.columns and bool(self.table["fastq_2"].notna().any())

    def n_units(self, sample: str) -> int:
        """Return how many sequencing units (lanes) a sample contributes.

        Read as the number of comma-separated entries in ``fastq_1``. Reported so
        that a sample sequenced across a different number of lanes than its peers
        is visible in QC rather than silently absorbed.
        """
        if "fastq_1" not in self.table.columns:
            return 0
        return len(self.paths_for(sample, "fastq_1"))

    def path_for(self, sample: str, column: str) -> Path:
        """Return the file path recorded for ``sample`` in ``column``.

        Raises
        ------
        SampleSheetError
            If the column is absent, the cell is empty, or the cell holds more
            than one path. Use :meth:`paths_for` for multi-file columns.
        """
        paths = self.paths_for(sample, column)
        if len(paths) != 1:
            raise SampleSheetError(
                f"sample {sample!r} column {column!r} holds {len(paths)} paths; "
                "use paths_for() for multi-file columns"
            )
        return paths[0]

    def paths_for(self, sample: str, column: str) -> list[Path]:
        """Return every path recorded for ``sample`` in ``column``.

        A cell may list several files separated by commas. This is how sequencing
        runs split across lanes are represented: both STAR and HISAT2 accept a
        comma-separated read list natively, so one row per sample stays the unit
        of analysis and the lane split never enters the workflow DAG.

        Raises
        ------
        SampleSheetError
            If the column is absent or the cell is empty.
        """
        if column not in self.table.columns:
            raise SampleSheetError(f"sample sheet has no column {column!r}")
        value = self.table.at[sample, column]
        if pd.isna(value) or not str(value).strip():
            raise SampleSheetError(f"sample {sample!r} has no value for {column!r}")
        return [Path(p.strip()) for p in str(value).split(",") if p.strip()]

    def cells(self, group_by: Sequence[str]) -> pd.Series:
        """Return a per-sample design-cell label formed by joining ``group_by``.

        Design cells are what make a factorial analysis legible: they are the
        unit at which confounding with genetic background is assessed.

        Parameters
        ----------
        group_by
            Column names to concatenate, in order.

        Returns
        -------
        pandas.Series
            Cell label per sample, indexed by sample name.
        """
        missing = [c for c in group_by if c not in self.table.columns]
        if missing:
            raise SampleSheetError(f"group_by columns not in sample sheet: {missing}")
        joined = self.table[list(group_by)].astype(str).agg("_".join, axis=1)
        return cast("pd.Series[Any]", joined.rename("cell"))

    def group_sizes(self, group_by: Sequence[str]) -> pd.Series:
        """Return the number of samples per design cell."""
        return cast("pd.Series[Any]", self.cells(group_by).value_counts().sort_index())


def load_samples(
    path: str | Path,
    *,
    input_mode: str = "fastq",
    check_exists: bool = True,
) -> SampleSheet:
    """Read and validate a sample sheet.

    Parameters
    ----------
    path
        Path to the TSV.
    input_mode
        ``"fastq"`` or ``"bam"``; determines which columns are required.
    check_exists
        Whether to verify that referenced input files are present. Disabled in
        tests and when staging data that has not been fetched yet.

    Returns
    -------
    SampleSheet
        The validated sheet.

    Raises
    ------
    SampleSheetError
        On any structural problem: missing file, unknown ``input_mode``, missing
        or duplicated ``sample`` column, absent required columns, unsafe sample
        names, or (when ``check_exists``) missing input files.
    """
    sheet_path = Path(path)
    if not sheet_path.is_file():
        raise SampleSheetError(f"sample sheet not found: {sheet_path}")
    if input_mode not in REQUIRED_BY_MODE:
        raise SampleSheetError(
            f"unknown input_mode {input_mode!r}; expected one of {sorted(REQUIRED_BY_MODE)}"
        )

    table = pd.read_csv(sheet_path, sep="\t", dtype=str, comment="#")
    table.columns = [str(c).strip() for c in table.columns]

    if ID_COLUMN not in table.columns:
        raise SampleSheetError(f"{sheet_path}: missing required column {ID_COLUMN!r}")

    table[ID_COLUMN] = table[ID_COLUMN].astype(str).str.strip()
    if table[ID_COLUMN].eq("").any():
        raise SampleSheetError(f"{sheet_path}: empty value in {ID_COLUMN!r} column")

    duplicated = table[ID_COLUMN][table[ID_COLUMN].duplicated()].unique().tolist()
    if duplicated:
        raise SampleSheetError(f"{sheet_path}: duplicate sample names: {duplicated}")

    # Sample names become path components and Snakemake wildcards, so restrict
    # them to a conservative character set rather than discovering the problem
    # halfway through a run.
    unsafe = [s for s in table[ID_COLUMN] if not _is_safe_name(s)]
    if unsafe:
        raise SampleSheetError(
            f"{sheet_path}: sample names must match [A-Za-z0-9._-]+ ; offending: {unsafe}"
        )

    required = REQUIRED_BY_MODE[input_mode]
    absent = [c for c in required if c not in table.columns]
    if absent:
        raise SampleSheetError(
            f"{sheet_path}: input_mode={input_mode!r} requires column(s) {absent}"
        )
    for column in required:
        if table[column].isna().any() or table[column].astype(str).str.strip().eq("").any():
            raise SampleSheetError(f"{sheet_path}: column {column!r} has missing values")

    table = table.set_index(ID_COLUMN, drop=True)

    # Expand ${VAR} references in the path columns, for the same reason the config does
    # it: a sheet listing eighteen absolute paths under one person's mount point is not
    # shareable, so the alternative to expansion is committing those paths. Done here,
    # before check_exists, so the existence check tests the real location and no
    # consumer of paths_for() needs to know expansion happened at all.
    for column in _PATH_COLUMNS:
        if column not in table.columns:
            continue
        for sample, value in table[column].items():
            if pd.isna(value) or not str(value).strip():
                continue
            raw = str(value)
            if "${" not in raw and not raw.lstrip().startswith("~"):
                continue
            try:
                table.at[sample, column] = ",".join(
                    expand_vars(part.strip(), f"{sheet_path}: {sample}/{column}")
                    for part in raw.split(",")
                    if part.strip()
                )
            except ConfigError as exc:
                # An unresolvable reference is a defect in the sheet, so it is reported
                # as one; the message already names the file, sample and column.
                raise SampleSheetError(str(exc)) from exc

    if check_exists:
        missing_files: list[str] = []
        for column in ("fastq_1", "fastq_2", "bam"):
            if column not in table.columns:
                continue
            for sample, value in table[column].items():
                if pd.isna(value) or not str(value).strip():
                    continue
                # A cell may list several files (lane splits), comma-separated.
                for part in str(value).split(","):
                    part = part.strip()
                    if part and not Path(part).is_file():
                        missing_files.append(f"{sample}/{column}: {part}")
        if missing_files:
            listed = "\n  ".join(missing_files[:20])
            more = "" if len(missing_files) <= 20 else f"\n  ... and {len(missing_files) - 20} more"
            raise SampleSheetError(f"{sheet_path}: input files not found:\n  {listed}{more}")

    return SampleSheet(table=table, input_mode=input_mode, path=sheet_path)


def _is_safe_name(name: str) -> bool:
    """Return whether ``name`` is safe as a path component and Snakemake wildcard."""
    return bool(name) and all(c.isalnum() or c in "._-" for c in name)
