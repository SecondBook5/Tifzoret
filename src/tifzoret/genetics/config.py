"""Configuration loading, deep merging and schema validation.

An analysis is fully described by two files: a YAML config and a TSV sample
sheet. The YAML is merged *over* the packaged defaults in ``config/config.yaml``
so an analysis file need only state what differs. Validation is JSON Schema, so
errors name the offending key path rather than failing deep inside a rule.
"""

from __future__ import annotations

import copy
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from tifzoret.genetics.errors import ConfigError


def _resource_root() -> Path:
    """Locate the bundled ``config/`` and ``workflow/`` trees.

    A wheel carries them under ``hachlafa/_bundled/`` (see the ``force-include`` block
    in ``pyproject.toml``); a clone, or an editable install of one, has them at the
    repository root two levels above this file. The bundled copy is preferred, because
    without it every path in an installed package resolves relative to ``site-packages``
    and the CLI cannot find its own defaults -- ``hachlafa validate`` then fails with
    "config file not found: .../lib/python3.x/config/config.yaml" and ``hachlafa init``
    writes into the environment rather than the caller's directory.
    """
    bundled = Path(__file__).resolve().parent / "_bundled"
    if (bundled / "config" / "config.yaml").is_file():
        return bundled
    return Path(__file__).resolve().parents[2]


#: Root holding the packaged ``config/`` and ``workflow/`` trees, wherever they live.
_PKG_ROOT = _resource_root()
DEFAULT_CONFIG = _PKG_ROOT / "config" / "config.yaml"
SCHEMA_DIR = _PKG_ROOT / "config" / "schemas"


# Environment references in configuration values.
#
# WHY THIS EXISTS. A general-purpose engine cannot know where anybody's data lives, and
# without expansion the only way to write a runnable config is to hard-code absolute
# paths. That is not a cosmetic problem: it is how one study's `/mnt/e/...` paths, and a
# reference to a second repository's untracked output directory, came to be committed
# inside this package as its only worked example. A config that cannot express "wherever
# the caller put the data" cannot be shared, so it gets specialised to one machine.
#
# ONLY `${VAR}` IS RECOGNISED. Bare `$VAR` is deliberately left alone, because some
# values legitimately carry shell fragments -- `annotate.vep_extra` is passed through to
# a command line -- and silently rewriting those would be a worse failure than not
# supporting the shorthand.
_VAR_RE = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}")


def expand_vars(value: str, where: str = "value") -> str:
    """Expand ``${VAR}`` references and a leading ``~`` in one string.

    Parameters
    ----------
    value
        The raw string, which may contain any number of ``${VAR}`` references.
    where
        Dotted key path or column name, quoted back in errors so the caller knows
        which setting to fix.

    Returns
    -------
    str
        The expanded string.

    Raises
    ------
    ConfigError
        If a referenced variable is unset. An unset variable is an error rather than
        an empty substitution, because substituting nothing turns
        ``${RNA_SEQ_ROOT}/x.bam`` into ``/x.bam`` and defers the failure to a rule
        that can only report a missing file, naming neither the variable nor the key.

    Examples
    --------
    >>> import os
    >>> os.environ["HL_DOCTEST_ROOT"] = "/data"
    >>> expand_vars("${HL_DOCTEST_ROOT}/ref.fa", "reference.fasta")
    '/data/ref.fa'
    >>> expand_vars("no references here", "reference.fasta")
    'no references here'
    """
    missing = sorted({m.group(1) for m in _VAR_RE.finditer(value) if m.group(1) not in os.environ})
    if missing:
        raise ConfigError(
            f"{where}: environment variable(s) not set: {', '.join(missing)}\n"
            f"  value: {value}\n"
            f"  Fix: export {missing[0]}=/path/to/data before running, or replace the\n"
            f"  reference with a literal path."
        )
    expanded = _VAR_RE.sub(lambda m: os.environ[m.group(1)], value)
    if expanded.startswith("~"):
        expanded = str(Path(expanded).expanduser())
    return expanded


def _expand_tree(node: Any, where: str = "") -> Any:
    """Expand ``${VAR}`` references in every string leaf of a nested structure.

    Applied to the merged configuration before any path is resolved, so the sample
    sheet lookup and every downstream rule see real filesystem locations.
    """
    if isinstance(node, dict):
        return {k: _expand_tree(v, f"{where}.{k}" if where else str(k)) for k, v in node.items()}
    if isinstance(node, list):
        return [_expand_tree(v, f"{where}[{i}]") for i, v in enumerate(node)]
    if isinstance(node, str) and ("${" in node or node.startswith("~")):
        return expand_vars(node, where or "value")
    return node


def _deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge ``override`` into ``base``, returning a new mapping.

    Mappings are merged key-by-key; every other type (including lists) is
    replaced wholesale. Replacing lists rather than concatenating them is
    deliberate: a per-analysis list such as ``covariates`` should mean exactly
    what it says, not "the defaults plus these".

    Parameters
    ----------
    base
        Mapping supplying default values.
    override
        Mapping whose values take precedence.

    Returns
    -------
    dict
        Newly allocated merged mapping. Neither input is modified.
    """
    out = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


class _StrictLoader(yaml.SafeLoader):
    """A SafeLoader that refuses duplicate mapping keys.

    YAML's own rule is that a later key silently wins, which in a configuration file
    means an entire block can be discarded without a word. That is not hypothetical:
    a stale `splicing:` placeholder further down this project's own defaults silently
    overrode the real block above it, and the only symptom was a validation error
    naming keys the schema appeared not to know about. A duplicate key in a config is
    always a mistake, so it is an error.
    """


def _no_duplicate_keys(loader: yaml.SafeLoader, node: yaml.MappingNode) -> dict[str, Any]:
    """Construct a mapping, rejecting any key that appears more than once."""
    mapping: dict[Any, Any] = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=True)
        if key in mapping:
            mark = key_node.start_mark
            raise ConfigError(
                f"{mark.name}: duplicate key '{key}' at line {mark.line + 1}.\n"
                "  fix: YAML lets the later definition silently replace the earlier "
                "one, so the block you expected to take effect may be discarded "
                "entirely. Merge the two into one."
            )
        mapping[key] = loader.construct_object(value_node, deep=True)
    return mapping


_StrictLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _no_duplicate_keys)


def _read_yaml(path: Path) -> dict[str, Any]:
    """Read a YAML mapping from ``path``, raising :class:`ConfigError` on misuse."""
    if not path.is_file():
        raise ConfigError(f"config file not found: {path}")
    try:
        with path.open(encoding="utf-8") as handle:
            loaded = yaml.load(handle, Loader=_StrictLoader)  # noqa: S506 - strict subclass
    except yaml.YAMLError as exc:  # pragma: no cover - message pass-through
        raise ConfigError(f"{path}: invalid YAML: {exc}") from exc
    if loaded is None:
        return {}
    if not isinstance(loaded, dict):
        raise ConfigError(f"{path}: top level must be a mapping, got {type(loaded).__name__}")
    return loaded


def normalize(data: dict[str, Any]) -> tuple[dict[str, Any], list[str]]:
    """Resolve settings that are determined by other settings.

    Some options are not independent: WASP unbiased mapping presupposes access to
    reads, and modules that consume reads cannot run without them. Rather than
    making the user restate those implications in every config — and rather than
    failing validation on a contradiction the pipeline can resolve itself —
    they are derived here, and every change is reported so nothing happens
    silently.

    Parameters
    ----------
    data
        Merged configuration mapping. Not modified.

    Returns
    -------
    tuple
        The normalized mapping and a list of human-readable notes describing each
        adjustment that was applied.
    """
    out = copy.deepcopy(data)
    notes: list[str] = []

    if str(out.get("input_mode", "fastq")) == "bam":
        align = out.setdefault("align", {})
        if align.get("wasp"):
            align["wasp"] = False
            notes.append(
                "align.wasp set to false: WASP unbiased mapping requires re-alignment "
                "from reads, which input_mode='bam' does not provide"
            )

    # An empty candidate-strain list means "test every strain in the panel"; the
    # canonical spelling for that is null, so collapse it to avoid a downstream
    # branch that has to treat [] and null alike.
    ancestry = out.get("ancestry")
    if isinstance(ancestry, dict) and ancestry.get("candidate_strains") == []:
        ancestry["candidate_strains"] = None

    return out, notes


@dataclass(frozen=True, slots=True)
class Config:
    """A validated Hachlafa analysis configuration.

    Attributes
    ----------
    data : dict
        The merged, normalized configuration mapping.
    path : pathlib.Path or None
        The analysis config file this was loaded from, if any.
    notes : tuple of str
        Human-readable descriptions of any settings that ``normalize`` derived
        rather than took from the config as written.

    """

    data: dict[str, Any]
    path: Path | None = None
    notes: tuple[str, ...] = ()

    def __getitem__(self, key: str) -> Any:
        """Return a top-level configuration value."""
        return self.data[key]

    def get(self, dotted: str, default: Any = None) -> Any:
        """Look up a nested value by dotted path.

        Parameters
        ----------
        dotted
            Dot-separated key path, e.g. ``"variants.filter.min_qual"``.
        default
            Value returned when any component of the path is absent.

        Returns
        -------
        Any
            The value at ``dotted``, or ``default``.

        Examples
        --------
        >>> Config({"variants": {"filter": {"min_qual": 30}}}).get("variants.filter.min_qual")
        30
        """
        node: Any = self.data
        for part in dotted.split("."):
            if not isinstance(node, dict) or part not in node:
                return default
            node = node[part]
        return node

    @property
    def analysis(self) -> str:
        """Analysis name, used to namespace everything under ``results/``."""
        return str(self.data["analysis"])

    @property
    def results_dir(self) -> Path:
        """Root output directory for this analysis."""
        return Path(str(self.data.get("results_dir", "results"))) / self.analysis

    @property
    def resources_dir(self) -> Path:
        """Shared directory for downloaded references and caches."""
        return Path(str(self.data.get("resources_dir", "resources")))

    def module_enabled(self, name: str) -> bool:
        """Return whether module ``name`` is switched on in this config."""
        modules = self.data.get("modules", {})
        if name not in modules:
            raise ConfigError(f"unknown module {name!r}; known: {sorted(modules)}")
        return bool(modules[name])


def validate(
    data: dict[str, Any],
    schema_name: str = "config.schema.yaml",
    *,
    cross_field: bool = True,
) -> None:
    """Validate a configuration mapping against a packaged JSON Schema.

    Validation is skipped with a warning if ``jsonschema`` is unavailable, so
    that the workflow remains runnable in minimal environments.

    Parameters
    ----------
    data
        Merged configuration mapping.
    schema_name
        File name of the schema inside ``config/schemas``.
    cross_field
        Whether to apply the requirements that span several keys. Defaults on, and
        turned off for the packaged defaults alone: those describe a template rather
        than an analysis, so requiring them to name a reference would make
        introspection impossible.

    Raises
    ------
    ConfigError
        If the configuration violates the schema. The message names the failing
        key path.
    """
    # Before the schema, so a renamed key reports its replacement rather than being
    # rejected as an unknown property.
    _check_renamed(data)

    schema_path = SCHEMA_DIR / schema_name
    if not schema_path.is_file():
        raise ConfigError(f"schema not found: {schema_path}")

    try:
        import jsonschema
    except ImportError:  # pragma: no cover - optional dependency
        return

    schema = _read_yaml(schema_path)
    validator = jsonschema.Draft202012Validator(schema)
    errors = sorted(validator.iter_errors(data), key=lambda e: list(e.absolute_path))
    if errors:
        lines = []
        for err in errors:
            where = ".".join(str(p) for p in err.absolute_path) or "<root>"
            lines.append(f"  {where}: {err.message}")
        raise ConfigError("configuration failed validation:\n" + "\n".join(lines))

    if cross_field:
        _check_cross_field(data)


#: Keys that were renamed, with the reason. Checked BEFORE schema validation, because
#: `additionalProperties: false` would otherwise reject the old key with "additional
#: properties are not allowed" -- true, but it does not say what to write instead.
_RENAMED: dict[tuple[str, str], tuple[str, str]] = {
    ("modules", "cnv_sv"): (
        "coverage_segments",
        "the module segments coverage; it does not call copy number, because RNA "
        "coverage cannot separate copy number from transcription and the old name "
        "implied otherwise",
    ),
}


def _check_renamed(data: dict[str, Any]) -> None:
    """Reject keys that were renamed, naming the replacement."""
    for (section, old_key), (new_key, why) in _RENAMED.items():
        block = data.get(section)
        if isinstance(block, dict) and old_key in block:
            raise ConfigError(
                f"{section}.{old_key} was renamed to {section}.{new_key}.\n"
                f"  fix: rename the key. {why[0].upper()}{why[1:]}."
            )


def _check_cross_field(data: dict[str, Any]) -> None:
    """Enforce requirements that depend on more than one key.

    JSON Schema can say a value is nullable but not "nullable unless that module is
    switched on", and these are exactly the conditions whose violation produces an
    unreadable failure much later. A null ``reference.fasta`` with the reference
    module enabled surfaced as Snakemake's ``Function did not return str or iterable
    of str. Encountered: [None]`` from inside an input function -- a message that
    names neither the key nor the config.
    """
    modules = data.get("modules") or {}
    reference = data.get("reference") or {}

    if modules.get("reference"):
        missing = [k for k in ("fasta", "gtf") if not reference.get(k)]
        if missing:
            keys = ", ".join(f"reference.{k}" for k in missing)
            raise ConfigError(
                f"{keys} must be set when modules.reference is true.\n"
                "  fix: Tifzoret harmonises a reference you supply; it does not "
                "download one, because a silently fetched assembly is the kind of "
                "input difference that makes two runs incomparable. Point these at "
                "a genome FASTA and a matching GTF, or set modules.reference: false "
                "if the harmonised reference already exists."
            )

    if data.get("input_mode") == "fastq" and not modules.get("align"):
        raise ConfigError(
            "input_mode is 'fastq' but modules.align is false, so nothing would "
            "produce alignments.\n"
            "  fix: enable modules.align, or set input_mode: bam and give each "
            "sample a bam column."
        )


def load_config(
    analysis_config: str | Path | None = None,
    *,
    defaults: str | Path | None = None,
    overrides: dict[str, Any] | None = None,
    do_validate: bool = True,
) -> Config:
    """Load, merge and validate a Hachlafa configuration.

    Parameters
    ----------
    analysis_config
        Path to the per-analysis YAML. If ``None``, only defaults are used,
        which is useful for introspection and tests.
    defaults
        Override the packaged defaults file. Intended for tests.
    overrides
        Mapping applied last, above the analysis config. Used for CLI ``--set``.
    do_validate
        Whether to run schema validation.

    Returns
    -------
    Config
        The merged, validated configuration.

    Raises
    ------
    ConfigError
        On unreadable files or schema violations.
    """
    base = _read_yaml(Path(defaults) if defaults else DEFAULT_CONFIG)

    path: Path | None = None
    if analysis_config is not None:
        path = Path(analysis_config)
        base = _deep_merge(base, _read_yaml(path))

    if overrides:
        base = _deep_merge(base, overrides)

    # Before any path is resolved, so the sample-sheet lookup below and every rule
    # downstream see real filesystem locations rather than unexpanded references.
    base = _expand_tree(base)

    # Resolve the sample sheet relative to the analysis config, so configs are
    # portable and can be referenced from any working directory.
    samples = base.get("samples")
    if samples and path is not None:
        candidate = Path(str(samples))
        if not candidate.is_absolute() and not candidate.exists():
            sibling = path.parent / candidate
            if sibling.exists():
                base["samples"] = str(sibling)

    base, notes = normalize(base)

    if do_validate:
        # Cross-field requirements apply to a real analysis, not to the defaults
        # alone: `load_config()` with no argument is an introspection path, and the
        # defaults cannot name a reference they know nothing about.
        validate(base, cross_field=analysis_config is not None)

    return Config(data=base, path=path, notes=tuple(notes))
