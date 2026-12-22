"""Capability gating and design diagnostics, evaluated before any rule runs.

Two failure modes motivate this module.

The first is silent degradation. Several analyses are impossible from certain
inputs — splice-junction quantification needs junction-aware alignments, and
allele-specific expression needs heterozygous sites. A pipeline that quietly
emits an empty table in those cases is worse than one that refuses, so every
module declares its requirements and Hachlafa reports the verdict up front.

The second is unearned confidence. A cohort of eighteen inbred mice can detect
large inherited blocks and large molecular effects; it cannot map QTLs. Preflight
therefore computes the design's minimum detectable effect and fixes the vocabulary
each association module is permitted to use in its output.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover
    from tifzoret.genetics.config import Config
    from tifzoret.genetics.samples import SampleSheet


class Capability(str, Enum):
    """Whether a module can run.

    Attributes
    ----------
    AVAILABLE
        Requirements met; the module will run.
    CONDITIONAL
        Requirements cannot be decided statically and are re-checked at runtime
        (for example, whether any heterozygous sites survive genotype QC).
    UNAVAILABLE
        Requirements not met. The module is skipped and the reason reported.
    DISABLED
        Switched off in the configuration.
    """

    AVAILABLE = "available"
    CONDITIONAL = "conditional"
    UNAVAILABLE = "unavailable"
    DISABLED = "disabled"


#: Modules that cannot be satisfied from pre-existing alignments, with the reason.
#: Keyed by module name; the value is shown verbatim to the user.
_NEEDS_FASTQ: dict[str, str] = {
    "align": (
        "alignment is the module that consumes reads; with input_mode='bam' the "
        "supplied alignments are used as-is"
    ),
    "splicing": (
        "junction, exon and transcript usage require junction-aware alignments. "
        "Supplied BAMs may lack N-CIGAR records entirely (DNA-mode alignment), in "
        "which case no junction can be recovered from them at any depth"
    ),
}

#: Modules that are strongly degraded, but not impossible, without reads.
_DEGRADED_WITHOUT_FASTQ: dict[str, str] = {
    "ase": (
        "allele-specific expression is measurable from BAMs, but reference-mapping "
        "bias cannot be removed without re-alignment (WASP). Results will be "
        "reported with an explicit bias caveat rather than as corrected estimates"
    ),
}


@dataclass(slots=True)
class ModuleVerdict:
    """The preflight decision for a single module."""

    name: str
    status: Capability
    reason: str = ""

    @property
    def ok(self) -> bool:
        """Whether the module will contribute output."""
        return self.status in (Capability.AVAILABLE, Capability.CONDITIONAL)


@dataclass(slots=True)
class DesignDiagnostics:
    """Structural facts about the design that downstream modules must respect."""

    n_samples: int
    factors: list[str] = field(default_factory=list)
    cell_sizes: dict[str, int] = field(default_factory=dict)
    #: Pairs of factors that are perfectly collinear and so cannot be separated.
    collinear: list[tuple[str, str]] = field(default_factory=list)
    #: Cells containing too few samples to contribute a within-cell estimate.
    undersized_cells: list[str] = field(default_factory=list)
    #: Prior minimum detectable effect in log2 units for the smallest two cells,
    #: computed from an assumed dispersion. Replaced by an observed-dispersion
    #: estimate once the variance model is fit.
    mde_log2: float | None = None
    #: Dispersion assumed when computing :attr:`mde_log2`.
    mde_dispersion: float = 0.5
    #: Whether results may be described as discoveries rather than candidates.
    discovery_scale: bool = False

    @property
    def evidence_word(self) -> str:
        """The noun association modules are permitted to use for their output."""
        return "discovery" if self.discovery_scale else "candidate"


@dataclass(slots=True)
class PreflightReport:
    """Aggregate preflight result."""

    analysis: str
    input_mode: str
    modules: dict[str, ModuleVerdict] = field(default_factory=dict)
    design: DesignDiagnostics | None = None
    warnings: list[str] = field(default_factory=list)
    #: Settings derived by :func:`hachlafa.config.normalize` rather than read as written.
    notes: list[str] = field(default_factory=list)

    @property
    def enabled(self) -> list[str]:
        """Names of modules that will contribute output, in declaration order."""
        return [name for name, verdict in self.modules.items() if verdict.ok]

    @property
    def blocked(self) -> list[ModuleVerdict]:
        """Modules that were requested but cannot run."""
        return [v for v in self.modules.values() if v.status is Capability.UNAVAILABLE]

    def is_enabled(self, module: str) -> bool:
        """Whether ``module`` will contribute output."""
        verdict = self.modules.get(module)
        return bool(verdict and verdict.ok)


def minimum_detectable_effect(
    n_per_group: Sequence[int],
    *,
    dispersion: float = 0.5,
    alpha: float = 0.05,
    power: float = 0.80,
) -> float | None:
    """Estimate the minimum detectable log2 effect for a two-group contrast.

    Uses the normal approximation to the two-sample t-test with a Student
    correction for the residual degrees of freedom, which is adequate for
    labelling purposes and avoids a SciPy dependency.

    Parameters
    ----------
    n_per_group
        Sample counts of the two groups being contrasted.
    dispersion
        Residual standard deviation on the log2 scale. The default of 0.5
        approximates a well-controlled bulk RNA-seq experiment; the workflow
        replaces it with the observed median once dispersions are estimated.
    alpha
        Two-sided significance level.
    power
        Desired power.

    Returns
    -------
    float or None
        The smallest detectable absolute log2 effect, or ``None`` when either
        group has fewer than two samples and no residual variance is estimable.

    Examples
    --------
    >>> round(minimum_detectable_effect([4, 5], dispersion=0.5), 2)
    1.21
    """
    if len(n_per_group) != 2:
        raise ValueError("a minimum detectable effect is defined for exactly two groups")
    n1, n2 = int(n_per_group[0]), int(n_per_group[1])
    if n1 < 2 or n2 < 2:
        return None

    df = n1 + n2 - 2
    se = dispersion * math.sqrt(1.0 / n1 + 1.0 / n2)
    # Normal quantiles, inflated to approximate the t distribution at small df.
    z_alpha = _norm_ppf(1.0 - alpha / 2.0)
    z_power = _norm_ppf(power)
    inflation = 1.0 + 2.0 / max(df, 1)
    return float((z_alpha + z_power) * se * inflation)


def _norm_ppf(p: float) -> float:
    """Standard-normal quantile via the Acklam rational approximation.

    Accurate to roughly 1e-9 over the open unit interval, which is far beyond
    what effect-size labelling requires, and keeps this module dependency-free.
    """
    if not 0.0 < p < 1.0:
        raise ValueError("p must lie strictly between 0 and 1")
    a = (
        -3.969683028665376e01,
        2.209460984245205e02,
        -2.759285104469687e02,
        1.383577518672690e02,
        -3.066479806614716e01,
        2.506628277459239e00,
    )
    b = (
        -5.447609879822406e01,
        1.615858368580409e02,
        -1.556989798598866e02,
        6.680131188771972e01,
        -1.328068155288572e01,
    )
    c = (
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e00,
        -2.549732539343734e00,
        4.374664141464968e00,
        2.938163982698783e00,
    )
    d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00, 3.754408661907416e00)
    p_low, p_high = 0.02425, 1.0 - 0.02425
    if p < p_low:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    if p > p_high:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    q = p - 0.5
    r = q * q
    return (
        (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5])
        * q
        / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
    )


def _diagnose_design(config: Config, samples: SampleSheet) -> tuple[DesignDiagnostics, list[str]]:
    """Compute design diagnostics and any warnings they imply."""
    warnings: list[str] = []
    group_by = list(config.get("design.group_by") or [])
    factors = list(config.get("design.factors") or samples.factors)

    diag = DesignDiagnostics(n_samples=len(samples), factors=factors)
    diag.discovery_scale = len(samples) >= int(config.get("qtl.discovery_min_n", 100))

    if group_by:
        sizes = samples.group_sizes(group_by)
        diag.cell_sizes = {str(k): int(v) for k, v in sizes.items()}
        min_cell = int(config.get("qtl.min_genotype_group_n", 3))
        diag.undersized_cells = [c for c, n in diag.cell_sizes.items() if n < min_cell]
        if diag.undersized_cells:
            warnings.append(
                f"design cells with fewer than {min_cell} samples cannot support a "
                f"within-cell estimate: {diag.undersized_cells}"
            )
        two_smallest = sorted(diag.cell_sizes.values())[:2]
        if len(two_smallest) == 2:
            diag.mde_log2 = minimum_detectable_effect(two_smallest, dispersion=diag.mde_dispersion)

    # Perfect collinearity between factors means their effects are not separable;
    # this is exactly the failure that motivated Hachlafa, so it is checked
    # explicitly rather than left to be discovered in a coefficient table.
    for i, first in enumerate(factors):
        for second in factors[i + 1 :]:
            if first not in samples.table.columns or second not in samples.table.columns:
                continue
            if _perfectly_collinear(samples, first, second):
                diag.collinear.append((first, second))
                warnings.append(
                    f"factors {first!r} and {second!r} are perfectly collinear across "
                    "samples; their effects cannot be separated by any model"
                )

    if not diag.discovery_scale:
        warnings.append(
            f"n={len(samples)} is below the discovery threshold "
            f"({config.get('qtl.discovery_min_n', 100)}); association output will be "
            "labelled 'candidate' and genome-wide scans are restricted to "
            "haplotype-level and cis tests"
        )
    return diag, warnings


def _perfectly_collinear(samples: SampleSheet, first: str, second: str) -> bool:
    """Return whether two categorical columns determine one another exactly."""
    pairs = samples.table[[first, second]].astype(str)
    forward = pairs.groupby(first, observed=True)[second].nunique().max()
    reverse = pairs.groupby(second, observed=True)[first].nunique().max()
    n_first = pairs[first].nunique()
    n_second = pairs[second].nunique()
    return bool(forward == 1 and reverse == 1 and n_first > 1 and n_second > 1)


def preflight(config: Config, samples: SampleSheet | None = None) -> PreflightReport:
    """Evaluate module availability and design diagnostics for an analysis.

    Parameters
    ----------
    config
        A validated configuration.
    samples
        The sample sheet. If omitted, design diagnostics are skipped and only
        module gating is reported.

    Returns
    -------
    PreflightReport
        The verdicts, diagnostics and warnings. Nothing is executed and nothing
        is written; this is a pure inspection of the requested analysis.
    """
    input_mode = str(config.get("input_mode", "fastq"))
    report = PreflightReport(analysis=config.analysis, input_mode=input_mode)

    for name, requested in dict(config.get("modules", {})).items():
        if not requested:
            report.modules[name] = ModuleVerdict(name, Capability.DISABLED, "disabled in config")
            continue

        if input_mode == "bam" and name in _NEEDS_FASTQ:
            report.modules[name] = ModuleVerdict(name, Capability.UNAVAILABLE, _NEEDS_FASTQ[name])
            continue

        if input_mode == "bam" and name in _DEGRADED_WITHOUT_FASTQ:
            report.modules[name] = ModuleVerdict(
                name, Capability.CONDITIONAL, _DEGRADED_WITHOUT_FASTQ[name]
            )
            continue

        if name == "ase":
            report.modules[name] = ModuleVerdict(
                name,
                Capability.CONDITIONAL,
                "requires heterozygous sites; re-checked after genotype QC against "
                f"genotype_qc.min_het_sites_for_ase="
                f"{config.get('genotype_qc.min_het_sites_for_ase', 1000)}",
            )
            continue

        if name == "qtl":
            report.modules[name] = ModuleVerdict(
                name,
                Capability.CONDITIONAL,
                "requires variants that segregate within a design cell; re-checked "
                "after genotype QC",
            )
            continue

        report.modules[name] = ModuleVerdict(name, Capability.AVAILABLE)

    # Settings the loader derived rather than read are reported, so a normalized
    # config never differs from the file on disk without the user being told.
    report.notes.extend(config.notes)

    if samples is not None:
        report.design, design_warnings = _diagnose_design(config, samples)
        report.warnings.extend(design_warnings)

    return report
