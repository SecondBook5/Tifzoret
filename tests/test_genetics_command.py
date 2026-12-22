"""Check the Tifzoret entry point and the packaged genetics resources together."""

import pytest

from tifzoret.cli import main


def test_genetics_scaffold_and_help(tmp_path, capsys):
    pytest.importorskip("rich")
    pytest.importorskip("pandas")
    from tifzoret.genetics.cli import SNAKEFILE

    assert SNAKEFILE.is_file()
    assert main(["genetics", "--help"]) == 0
    assert "tifzoret genetics" in capsys.readouterr().out
    assert main(["genetics", "init", "cohort", "--directory", str(tmp_path)]) == 0
    assert "input_mode: bam" in (tmp_path / "cohort.yaml").read_text()
    assert (tmp_path / "cohort.samples.tsv").read_text().startswith("sample\tbam\tbai")
    assert main(["genetics", "init", "cohort", "--directory", str(tmp_path)]) == 2


def test_audit_evidence_from_existing_studies_still_resolves(tmp_path):
    pytest.importorskip("pandas")
    from tifzoret.contrast_audit import saved_audit_file

    for kind, suffix in [(None, ".json"), ("block_genes", "_block_genes.tsv")]:
        legacy = tmp_path / ("hachlafa" + suffix)
        legacy.touch()
        assert saved_audit_file(tmp_path, kind) == legacy
        current = tmp_path / ("genetics_audit" + suffix)
        current.touch()
        assert saved_audit_file(tmp_path, kind) == current
