"""Packaging integrity — every asset the engine loads at runtime must ship in the wheel.

A missing data file does not fail the build or the import; it fails later, when a
study run reaches for a Snakefile, an R script or a template that is not there. So
these tests build a real wheel, install it, and load each asset through the same
importlib.resources path the engine itself uses.
"""

import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent

# What the engine loads at runtime, as (label, predicate over wheel member names).
# Each entry names an asset class whose absence would break a run rather than a build.
REQUIRED_ASSETS = [
    ("workflow Snakefile", lambda n: n.endswith("tifzoret/workflow/Snakefile")),
    ("workflow rules", lambda n: "/workflow/rules/" in n and n.endswith(".smk")),
    ("workflow R scripts", lambda n: "/workflow/scripts/" in n and n.endswith(".R")),
    ("workflow conda envs", lambda n: "/workflow/envs/" in n and n.endswith(".yaml")),
    ("conda locks", lambda n: "/envs/locks/" in n and n.endswith(".lock.txt")),
    ("report template", lambda n: n.endswith("report_assets/template.html")),
    ("report fonts", lambda n: "report_assets/fonts/" in n and n.endswith(".woff2")),
    ("project schemas", lambda n: "/schemas/" in n and n.endswith(".yaml")),
    ("project templates", lambda n: "tifzoret/templates/" in n and n.endswith("project.yaml")),
    # The bundled genetics workflow is a whole second Snakemake workflow carried
    # inside the package; without it `tifzoret genetics` has nothing to run.
    ("genetics Snakefile", lambda n: n.endswith("genetics/_bundled/workflow/Snakefile")),
    ("genetics rules", lambda n: "genetics/_bundled/workflow/rules/" in n and n.endswith(".smk")),
    # .R specifically: a stray .py under scripts/ ships as a module even with no
    # package-data declaration, so matching any file here would not detect a loss.
    ("genetics R scripts", lambda n: "genetics/_bundled/workflow/scripts/" in n and n.endswith(".R")),
    ("genetics envs", lambda n: "genetics/_bundled/workflow/envs/" in n),
    ("genetics example config", lambda n: "genetics/_bundled/config/" in n and n.endswith(".yaml")),
    # The study workspace renders from packaged templates and assets.
    ("web templates", lambda n: "/web/templates/" in n and n.endswith(".html")),
    ("web assets", lambda n: "/web_assets/" in n),
]

# Assets loaded through importlib.resources, as (package, path relative to it).
RESOLVED_RESOURCES = [
    ("tifzoret", "workflow/Snakefile"),
    ("tifzoret", "schemas/project.schema.yaml"),
    ("tifzoret", "web/templates/audit.html"),
    ("tifzoret", "workflow/scripts/10_figures/report_assets/template.html"),
    ("tifzoret.genetics", "_bundled/workflow/Snakefile"),
    ("tifzoret.genetics", "_bundled/workflow/rules/04_ancestry.smk"),
    ("tifzoret.genetics", "_bundled/config/analyses/example.yaml"),
]


def export_tracked_tree(destination: Path) -> Path:
    """Copy the repository's tracked files to destination.

    setuptools reuses whatever is already in build/, so a wheel built in the working
    tree can ship a file that the current declarations no longer package. Building
    from a pristine copy of the tracked files is what makes this test mean anything,
    and it leaves the working tree alone.
    """
    listing = subprocess.run(
        ["git", "ls-files", "-z"],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        timeout=120,
    )
    destination.mkdir(parents=True, exist_ok=True)
    for name in listing.stdout.decode().split("\0"):
        if not name:
            continue
        source = REPO_ROOT / name
        if not source.is_file():
            continue
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(source.read_bytes())
    return destination


def build_wheel(outdir: Path, source_tree: Path) -> Path:
    """Build a wheel from source_tree into outdir."""
    try:
        subprocess.run(
            [sys.executable, "-m", "build", "--wheel", "--outdir", str(outdir)],
            cwd=source_tree,
            check=True,
            capture_output=True,
            timeout=600,
        )
    except FileNotFoundError:
        pytest.skip("the build module is not installed")
    except subprocess.TimeoutExpired:
        pytest.skip("wheel build exceeded ten minutes")
    except subprocess.CalledProcessError as error:
        pytest.fail(f"wheel build failed:\n{error.stderr.decode(errors='replace')[-4000:]}")

    wheels = sorted(outdir.glob("*.whl"))
    assert len(wheels) == 1, f"expected one wheel, found {[w.name for w in wheels]}"
    return wheels[0]


@pytest.mark.slow
def test_wheel_contains_every_runtime_asset(tmp_path):
    """Each class of asset the engine loads at runtime is present in the wheel."""
    wheel = build_wheel(tmp_path / "dist", export_tracked_tree(tmp_path / "src-tree"))
    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()

    missing = [label for label, matches in REQUIRED_ASSETS if not any(matches(n) for n in names)]
    assert not missing, f"wheel is missing: {', '.join(missing)}"


@pytest.mark.slow
def test_installed_wheel_resolves_its_resources(tmp_path):
    """Installing the wheel puts every packaged resource where the engine looks for it.

    Membership in the zip is not the same as resolving through importlib.resources:
    a file can ship under a path the package cannot reach.
    """
    wheel = build_wheel(tmp_path / "dist", export_tracked_tree(tmp_path / "src-tree"))
    target = tmp_path / "site"
    subprocess.run(
        [sys.executable, "-m", "pip", "install", "--quiet", "--no-deps", "--target", str(target), str(wheel)],
        check=True,
        capture_output=True,
        timeout=600,
    )

    probe = tmp_path / "probe.py"
    probe.write_text(
        "import sys\n"
        "from importlib import resources\n"
        f"cases = {RESOLVED_RESOURCES!r}\n"
        "missing = []\n"
        "for package, relative in cases:\n"
        "    path = resources.files(package).joinpath(relative)\n"
        "    if not path.is_file() or not path.read_bytes():\n"
        "        missing.append(f'{package}:{relative}')\n"
        "print('\\n'.join(missing))\n"
        "sys.exit(1 if missing else 0)\n"
    )
    # -I so the repository's own src/ cannot satisfy the imports under test.
    result = subprocess.run(
        [sys.executable, "-I", str(probe)],
        cwd=target,
        env={"PYTHONPATH": str(target), "PATH": "/usr/bin:/bin"},
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert result.returncode == 0, f"unresolvable in the installed wheel:\n{result.stdout}{result.stderr}"


def test_source_tree_covers_packaged_assets():
    """The source tree holds every asset the wheel is declared to carry.

    Runs without building, so a stripped checkout fails here rather than at install.
    """
    package = REPO_ROOT / "src" / "tifzoret"
    expectations = {
        "report template": package / "workflow/scripts/10_figures/report_assets/template.html",
        "project schema": package / "schemas/project.schema.yaml",
        "engine Snakefile": package / "workflow/Snakefile",
        "genetics Snakefile": package / "genetics/_bundled/workflow/Snakefile",
    }
    missing = [label for label, path in expectations.items() if not path.is_file()]
    assert not missing, f"source tree is missing: {', '.join(missing)}"

    globs = {
        "report fonts": (package / "workflow/scripts/10_figures/report_assets/fonts", "*.woff2"),
        "conda locks": (package / "workflow/envs/locks", "*.lock.txt"),
        "workflow R scripts": (package / "workflow", "scripts/**/*.R"),
        "genetics rules": (package / "genetics/_bundled/workflow/rules", "*.smk"),
        "web templates": (package / "web/templates", "*.html"),
        "web assets": (package / "web_assets", "*"),
    }
    empty = [label for label, (root, pattern) in globs.items() if not list(root.glob(pattern))]
    assert not empty, f"source tree has no files for: {', '.join(empty)}"
