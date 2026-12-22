"""Command-line interface.

``tifzoret genetics`` wraps Snakemake rather than replacing it: ``run`` forwards unknown
arguments straight through, so any Snakemake flag remains available. The commands
that earn their place are the ones Snakemake cannot provide — configuration
validation, capability gating, and design diagnostics.
"""

from __future__ import annotations

import io
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

import click
from rich.console import Console
from rich.table import Table

from tifzoret.genetics import __version__
from tifzoret.genetics.config import _PKG_ROOT, Config, load_config
from tifzoret.genetics.errors import HachlafaError
from tifzoret.genetics.preflight import Capability, PreflightReport, preflight
from tifzoret.genetics.samples import SampleSheet, load_samples
from tifzoret.genetics.scan import scan_fastqs, write_sheet

#: Resolved by config._resource_root(), so this works from a clone and from a wheel.
SNAKEFILE = _PKG_ROOT / "workflow" / "Snakefile"

_STATUS_STYLE: dict[Capability, str] = {
    Capability.AVAILABLE: "green",
    Capability.CONDITIONAL: "yellow",
    Capability.UNAVAILABLE: "red",
    Capability.DISABLED: "dim",
}

console = Console(stderr=False)


def _parse_set(pairs: tuple[str, ...]) -> dict[str, Any]:
    """Turn ``--set a.b=c`` options into a nested override mapping.

    Values are parsed as YAML scalars so ``--set align.threads=16`` yields an
    integer and ``--set align.wasp=false`` a boolean.
    """
    import yaml

    out: dict[str, Any] = {}
    for pair in pairs:
        if "=" not in pair:
            raise click.BadParameter(f"expected key=value, got {pair!r}", param_hint="--set")
        key, raw = pair.split("=", 1)
        node = out
        parts = key.split(".")
        for part in parts[:-1]:
            node = node.setdefault(part, {})
        node[parts[-1]] = yaml.safe_load(raw)
    return out


def _load(
    configfile: Path | None,
    set_: tuple[str, ...],
    *,
    check_exists: bool = True,
) -> tuple[Config, SampleSheet | None]:
    """Load configuration and, when declared, the sample sheet."""
    config = load_config(configfile, overrides=_parse_set(set_))
    sheet_path = config.get("samples")
    if not sheet_path:
        return config, None
    samples = load_samples(
        sheet_path,
        input_mode=str(config.get("input_mode", "fastq")),
        check_exists=check_exists,
    )
    return config, samples


def render_text(report: PreflightReport, samples: SampleSheet | None, width: int = 100) -> str:
    """Render a preflight report to plain text.

    Rendered to a private, colourless console rather than by capturing the shared
    one, so the returned string is free of terminal escapes and safe to write to a
    log. The capability decisions that governed a run are worth keeping on disk:
    "which module was refused, and why" is the first question asked of a result
    months later, and it is not recoverable from the outputs themselves.
    """
    plain = Console(
        record=True,
        width=width,
        no_color=True,
        force_terminal=False,
        file=io.StringIO(),
    )
    _render(report, samples, console=plain)
    return plain.export_text()


def _render(
    report: PreflightReport,
    samples: SampleSheet | None,
    console: Console | None = None,
) -> None:
    """Print a preflight report as tables, to the shared console unless given one."""
    console = console if console is not None else globals()["console"]
    assert console is not None
    console.print()
    console.rule(f"[bold]Tifzoret genetics[/bold] · {report.analysis}")

    meta = Table.grid(padding=(0, 2))
    meta.add_column(style="dim")
    meta.add_column()
    meta.add_row("input mode", report.input_mode)
    if samples is not None:
        meta.add_row("samples", str(len(samples)))
        if samples.factors:
            meta.add_row("factors", ", ".join(samples.factors))
    console.print(meta)

    modules = Table(title="Modules", title_justify="left", header_style="bold")
    modules.add_column("module")
    modules.add_column("status")
    modules.add_column("reason", overflow="fold")
    for verdict in report.modules.values():
        modules.add_row(
            verdict.name,
            f"[{_STATUS_STYLE[verdict.status]}]{verdict.status.value}[/]",
            verdict.reason,
        )
    console.print(modules)

    design = report.design
    if design is not None:
        table = Table(title="Design", title_justify="left", header_style="bold")
        table.add_column("cell")
        table.add_column("n", justify="right")
        for cell, n in sorted(design.cell_sizes.items()):
            style = "red" if cell in design.undersized_cells else ""
            table.add_row(f"[{style}]{cell}[/]" if style else cell, str(n))
        if design.cell_sizes:
            console.print(table)

        facts = Table.grid(padding=(0, 2))
        facts.add_column(style="dim")
        facts.add_column()
        if design.mde_log2 is not None:
            facts.add_row(
                "minimum detectable effect",
                f"{design.mde_log2:.2f} log2 \u00b7 prior estimate at 80% power, alpha=0.05, "
                f"smallest two cells, assumed dispersion {design.mde_dispersion}",
            )
        facts.add_row("evidence vocabulary", design.evidence_word)
        console.print(facts)

    if report.notes:
        console.print()
        console.print("[bold]Derived settings[/bold]")
        for text in report.notes:
            console.print(f"  [cyan]~[/cyan] {text}")

    if report.warnings:
        console.print()
        console.print("[bold yellow]Warnings[/bold yellow]")
        for text in report.warnings:
            console.print(f"  [yellow]![/yellow] {text}")

    if report.blocked:
        console.print()
        console.print("[bold red]Blocked modules[/bold red]")
        for verdict in report.blocked:
            console.print(f"  [red]x[/red] {verdict.name}: {verdict.reason}")
    console.print()


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="Tifzoret genetics")
def main() -> None:
    """Tifzoret genetics: haplotype-aware genetics from sequencing alignments.

    Recovers genotype, haplotype structure, allele-specific regulation and
    molecular QTLs from the same libraries used to measure expression.
    """


@main.command(name="scan")
@click.argument("directory", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option(
    "--out",
    "out",
    type=click.Path(dir_okay=False, path_type=Path),
    required=True,
    help="Sample sheet to write.",
)
@click.option(
    "--pattern",
    default=None,
    help=(
        "Regex replacing the Illumina filename convention. Must define named groups "
        "'sample' and 'read'; may define 'lane'."
    ),
)
@click.option(
    "--strip",
    default=None,
    help="Regex removed from each inferred sample name, for delivery tracking prefixes.",
)
@click.option(
    "--column",
    "columns",
    multiple=True,
    metavar="NAME",
    help="Extra metadata column to emit empty, for the design. Repeatable.",
)
def scan_cmd(
    directory: Path,
    out: Path,
    pattern: str | None,
    strip: str | None,
    columns: tuple[str, ...],
) -> None:
    """Build a sample sheet from a directory of FASTQ files.

    The step between `init` and `validate`. `init` writes a sheet with a header and no rows,
    and a real cohort has tens of libraries whose paths nobody should be typing by hand -- so
    this walks a delivery directory, groups files by sample and read, and writes the rows.

    Metadata columns are emitted EMPTY rather than guessed: a directory listing cannot know
    which animal was treated, and inventing a design from filenames is exactly the kind of
    inference that produces a confounded contrast nobody notices.
    """
    result = scan_fastqs(directory, pattern=pattern, strip=strip)
    for warning in result.warnings:
        console.print(f"[yellow]warning[/yellow] {warning}")
    if result.unparsed:
        console.print(f"[yellow]unparsed[/yellow] {len(result.unparsed)} file(s) did not match:")
        for path in result.unparsed[:5]:
            console.print(f"  {path}")
        if len(result.unparsed) > 5:
            console.print(f"  ... and {len(result.unparsed) - 5} more")
        console.print("  [dim]supply --pattern if this delivery uses another convention[/dim]")
    written = write_sheet(
        result,
        out,
        extra_columns=list(columns) or None,
        header_comment="Written by `tifzoret genetics scan`. Fill the metadata columns before running.",
    )
    console.print(
        f"[green]ok[/green] {len(result.samples)} sample(s) written to {written}\n"
        "[dim]fill the empty metadata columns, then set design.group_by to name them[/dim]"
    )


def _runnability_problems(config: Any, samples: Any, *, check_files: bool) -> list[tuple[str, str]]:
    """Report reasons a schema-valid configuration still cannot run.

    WHY THIS EXISTS. `validate` used to report success whenever the config satisfied the JSON
    schema and every path named by the sample sheet existed. Run on an untouched `tifzoret genetics init`
    scaffold it printed "ok configuration and sample sheet are valid" -- for a config with
    `fasta: /path/to/genome.fa`, an empty sample sheet, and no design factors. Nothing there can
    run, and the first thing a new user does is exactly that.

    That is the failure this project's own design principles name: a gate that passes when it
    cannot check is not a gate. The schema checks SHAPE; these are the conditions that decide
    whether the shape refers to anything. Reported all at once rather than one per invocation,
    because a scaffold fails several and fixing them one run at a time is its own annoyance.
    """
    problems: list[tuple[str, str]] = []

    # len() on the sheet, which is defined as its row count. `names` exists too, but reaching
    # for an attribute that may not exist and defaulting to empty is how the group_by check
    # below first reported every column missing from a sheet that had them all.
    n = 0 if samples is None else len(samples)
    if n == 0:
        problems.append(
            (
                "samples",
                "the sample sheet has no rows. Add one row per library, with the columns the "
                "scaffold names for this input_mode.",
            )
        )

    # The reference is the one input Hachlafa never downloads, so a placeholder here is the
    # commonest way a scaffold reaches the workflow unmodified.
    if check_files:
        for key in ("reference.fasta", "reference.gtf"):
            value = config.get(key)
            if not value:
                problems.append((key, "not set. Tifzoret harmonises a reference you supply."))
            elif not Path(str(value)).exists():
                problems.append((key, f"does not exist: {value}"))

    group_by = list(config.get("design.group_by") or [])
    if not group_by:
        problems.append(
            (
                "design.group_by",
                "empty. Every contrast, divergence scan and QTL grouping is defined over "
                "design cells, and a design cell is a combination of these columns.",
            )
        )
    elif n:
        # The sheet's columns come from its DataFrame. Defaulting to an empty list when the
        # attribute is absent silently turns "cannot check" into "everything is missing", which
        # is the same class of error as the fail-open this function replaced, pointing the other
        # way: it rejected the bundled example config, whose sheet declares both columns.
        table = getattr(samples, "table", None)
        columns = None if table is None else list(table.columns)
        missing = [] if columns is None else [c for c in group_by if c not in columns]
        if missing:
            problems.append(
                (
                    "design.group_by",
                    f"names column(s) absent from the sample sheet: {', '.join(missing)}",
                )
            )
    return problems


@main.command()
@click.argument("configfile", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--set", "set_", multiple=True, metavar="KEY=VALUE", help="Override a config value.")
@click.option(
    "--no-check-files",
    is_flag=True,
    help="Do not verify that input files referenced by the sample sheet exist.",
)
def validate(configfile: Path, set_: tuple[str, ...], no_check_files: bool) -> None:
    """Validate a configuration and sample sheet, then exit."""
    config, samples = _load(configfile, set_, check_exists=not no_check_files)
    problems = _runnability_problems(config, samples, check_files=not no_check_files)
    if problems:
        console.print("[red]not runnable[/red] the configuration is schema-valid but cannot run:")
        for what, why in problems:
            console.print(f"  [yellow]{what}[/yellow]  {why}")
        raise SystemExit(1)
    console.print("[green]ok[/green] configuration and sample sheet are valid and runnable")


@main.command(name="preflight")
@click.argument("configfile", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--set", "set_", multiple=True, metavar="KEY=VALUE", help="Override a config value.")
@click.option(
    "--no-check-files",
    is_flag=True,
    help="Do not verify that input files referenced by the sample sheet exist.",
)
@click.option("--strict", is_flag=True, help="Exit non-zero if any requested module is blocked.")
def preflight_cmd(
    configfile: Path, set_: tuple[str, ...], no_check_files: bool, strict: bool
) -> None:
    """Report which modules can run, and the design's statistical limits."""
    config, samples = _load(configfile, set_, check_exists=not no_check_files)
    report = preflight(config, samples)
    _render(report, samples)
    # A COHORT WITH NO SAMPLES BLOCKS EVERYTHING, and the table said "available" beside every
    # module for an empty sheet. Module availability is a statement about the config; whether
    # anything can run is a statement about the data, and the two were being conflated at the
    # one moment a new user is deciding whether their setup is finished.
    problems = _runnability_problems(config, samples, check_files=not no_check_files)
    if problems:
        console.print()
        console.print("[red]nothing can run yet[/red] regardless of the module table above:")
        for what, why in problems:
            console.print(f"  [yellow]{what}[/yellow]  {why}")
    if strict and (report.blocked or problems):
        raise SystemExit(1)


@main.command(
    context_settings={"ignore_unknown_options": True, "allow_extra_args": True},
)
@click.argument("configfile", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("-c", "--cores", default=1, show_default=True, help="Cores available to Snakemake.")
@click.option("-n", "--dry-run", is_flag=True, help="Show what would run without running it.")
@click.option("--set", "set_", multiple=True, metavar="KEY=VALUE", help="Override a config value.")
@click.option("--use-conda/--no-use-conda", default=True, show_default=True)
@click.pass_context
def run(
    ctx: click.Context,
    configfile: Path,
    cores: int,
    dry_run: bool,
    set_: tuple[str, ...],
    use_conda: bool,
) -> None:
    """Run the workflow. Unrecognised options are forwarded to Snakemake."""
    config, samples = _load(configfile, set_)
    report = preflight(config, samples)
    _render(report, samples)

    if shutil.which("snakemake") is None:
        raise HachlafaError(
            "snakemake not found on PATH; install with: pip install 'tifzoret[genetics]'"
        )

    command = [
        "snakemake",
        "--snakefile",
        str(SNAKEFILE),
        "--configfile",
        str(configfile),
        "--cores",
        str(cores),
        "--printshellcmds",
        "--rerun-incomplete",
    ]
    if dry_run:
        command.append("--dry-run")
    if use_conda:
        command.append("--use-conda")
    env = {**os.environ, "TIFZORET_GENETICS_OVERRIDES": json.dumps(_parse_set(set_))}
    command += list(ctx.args)

    console.print(f"[dim]$ {' '.join(command)}[/dim]")
    # Keep the browser job lock alive if its supervising Python worker exits.
    lock_fd = env.pop("TIFZORET_GENETICS_JOB_LOCK_FD", None)
    kwargs = {"pass_fds": (int(lock_fd),)} if lock_fd is not None else {}
    raise SystemExit(subprocess.call(command, env=env, **kwargs))


@main.command()
@click.argument("name")
@click.option(
    "--directory",
    type=click.Path(file_okay=False, path_type=Path),
    default=Path.cwd,
    show_default="the current directory",
    help="Where to write the new analysis config.",
)
def init(name: str, directory: Path) -> None:
    """Scaffold a new analysis config and sample sheet under NAME."""
    directory.mkdir(parents=True, exist_ok=True)
    config_path = directory / f"{name}.yaml"
    sheet_path = directory / f"{name}.samples.tsv"
    if config_path.exists():
        raise HachlafaError(f"refusing to overwrite existing config: {config_path}")

    config_path.write_text(
        f"""# Tifzoret genetics analysis: {name}
# Values here are merged over config/config.yaml; state only what differs.
analysis: {name}
input_mode: bam
samples: {sheet_path.name}

design:
  factors: []
  group_by: []

reference:
  species: mus_musculus
  build: GRCm39
  # Required. Tifzoret harmonises a reference you supply rather than downloading
  # one, so that two runs are comparable by construction. The GTF must match the
  # FASTA assembly.
  fasta: /path/to/genome.fa
  gtf: /path/to/annotation.gtf
  # Naming convention of the ALIGNMENTS; the reference is harmonised to match.
  contig_style: ucsc

modules:
  reference: true
  align: false
  variants: true
  genotype_qc: true
  ancestry: true
  annotate: true
  ase: true
  qtl: true
  splicing: true
  coverage_segments: false
  external: true
  integrate: true
""",
        encoding="utf-8",
    )
    if not sheet_path.exists():
        sheet_path.write_text("sample\tbam\tbai\n", encoding="utf-8")
    console.print(f"[green]created[/green] {config_path}\n[green]created[/green] {sheet_path}")


def dispatch(argv: list[str]) -> int:
    """Expose the genetics command tree under Tifzoret and preserve exit status."""
    try:
        status = main.main(args=argv, prog_name="tifzoret genetics", standalone_mode=False)
        return int(status or 0)
    except HachlafaError as exc:
        console.print(f"[bold red]error:[/bold red] {exc}")
        return 2
    except click.ClickException as exc:
        exc.show()
        return exc.exit_code
    except click.exceptions.Abort:
        return 130
    except SystemExit as exc:
        return int(exc.code or 0)
