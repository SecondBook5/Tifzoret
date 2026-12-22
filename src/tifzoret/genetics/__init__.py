"""Tifzoret genetics for sequencing alignments.

Tifzoret recovers the genetic information latent inside RNA-seq (or DNA-seq)
alignments and relates it to expression: genotype, haplotype structure,
allele-specific regulation, molecular QTLs, and genotype-dependent
transcriptional response.

The public Python surface is deliberately small. Most use is either through the
``tifzoret genetics`` command. Its workflow lives under ``_bundled/workflow/``.
"""

from __future__ import annotations

from tifzoret.genetics.config import Config, load_config
from tifzoret.genetics.preflight import Capability, PreflightReport, preflight
from tifzoret.genetics.samples import SampleSheet, load_samples

__all__ = [
    "Capability",
    "Config",
    "PreflightReport",
    "SampleSheet",
    "__version__",
    "load_config",
    "load_samples",
    "preflight",
]

__version__ = "0.1.0"
