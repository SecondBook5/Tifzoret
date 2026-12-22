"""Exercise the optional browser app without running a scientific workflow."""

from io import BytesIO

import pytest

pytest.importorskip("flask")
pytest.importorskip("pandas")
create_app = pytest.importorskip("tifzoret.web").create_app


def test_result_explorer_limits_rows_and_preserves_literal_search(tmp_path):
    app = create_app(tmp_path)
    study = tmp_path / ("a" * 32)
    root = study / "results/study/all"
    root.mkdir(parents=True)
    (study / "run.log").touch()
    (root / "de_results.tsv").write_text("gene_id\tgene_symbol\n" + "x\tA.B\n" * 60)
    client = app.test_client()
    url = f"/study/{study.name}/table"
    response = client.get(url, query_string={"path": "de_results.tsv", "offset": 50, "q": "."})
    assert response.json["total"] == 60
    assert len(response.json["rows"]) == 10
    assert client.get(url, query_string={"path": "../../run.log"}).status_code == 404


def test_upload_preview(tmp_path):
    app = create_app(tmp_path)
    client = app.test_client()
    assert client.post("/inspect").status_code == 403
    response = client.post(
        "/inspect",
        headers={"X-Tifzoret": "workspace"},
        data={
            "counts": (BytesIO(b"gene_id,S1\nA,1\n"), "counts.csv"),
            "samples": (BytesIO(b"sample_id\tcondition\nS1\tcontrol\n"), "samples.tsv"),
        },
    )
    assert response.json["genes"] == ["gene_id", "S1"]
    assert response.json["rows"] == [{"sample_id": "S1", "condition": "control"}]


def test_genetics_recovery_distinguishes_live_and_interrupted_workers(tmp_path):
    import fcntl
    from tifzoret.genetics_jobs import job_states, write_json

    job = tmp_path / "job"
    job.mkdir()
    write_json(job / "state.json", {"id": job.name, "status": "running", "started": "today"})
    with (tmp_path / "lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        assert job_states(tmp_path)[0]["status"] == "running"
    assert job_states(tmp_path)[0]["status"] == "interrupted"


@pytest.mark.parametrize(
    ("organism", "build", "collections", "expected"),
    [
        ("mouse", "GRCm39", ["hallmark"], {"msigdb": True}),
        ("human", "GRCh38", ["go", "reactome"], {"go": True, "reactome": True}),
    ],
)
def test_factorial_upload_records_selected_species_and_resources(
    tmp_path, monkeypatch, organism, build, collections, expected
):
    from importlib.resources import files
    import yaml

    fixture = files("tifzoret").joinpath("templates/factorial")
    data = {
        "source": "upload",
        "title": "Factorial form",
        "organism": organism,
        "build": build,
        "pathways": collections,
        "a": "treatment",
        "a0": "control",
        "a1": "treated",
        "b": "genotype",
        "b0": "wt",
        "b1": "mutant",
    }
    for name in ("counts", "samples", "annotation"):
        filename = f"{name}.tsv"
        data[name] = (BytesIO(fixture.joinpath(filename).read_bytes()), filename)
    submitted = []
    monkeypatch.setattr("tifzoret.web.setup.launch", submitted.append)
    response = create_app(tmp_path).test_client().post("/factorial/run", headers={"X-Tifzoret": "workspace"}, data=data)
    assert response.status_code == 200, response.json
    config = yaml.safe_load((submitted[0] / "project.yaml").read_text())
    assert config["species"]["provider"] == organism
    assert config["reference"]["genome_build"] == build
    assert config["resources"]["providers"] == expected
    assert config["resources"]["gene_sets"].get("collections", []) == (["H"] if "hallmark" in collections else [])
    assert config["analysis"]["design"] == "~ treatment * genotype"
    assert (submitted[0] / "gene_sets.gmt").stat().st_size == 0
