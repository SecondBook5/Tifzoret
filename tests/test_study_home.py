"""A receipt can join one study without moving bytes or silently replacing its inputs."""

import hashlib

import pytest

pytest.importorskip("flask")
create_app = pytest.importorskip("tifzoret.web").create_app
HEADERS = {"X-Tifzoret": "workspace"}


def test_link_is_idempotent_and_conflicting_upload_rolls_back(tmp_path):
    client = create_app(tmp_path / "studies").test_client()
    owner, tables, other, conflict = (c * 32 for c in "abcd")

    def register(key, role, **extra):
        obj = dict(
            id=key,
            title=key,
            kind=role,
            files=[dict(name="counts.tsv" if role == "counts" else "align.bam", role=role, size=1)],
            **extra,
        )
        return client.post("/uploads", json=obj, headers=HEADERS)

    assert register(owner, "bam").status_code == 201
    assert register(tables, "counts", into=owner).status_code == 201
    assert register(tables, "counts", into=owner).status_code == 200
    assert register(other, "bam").status_code == 201
    assert register(conflict, "counts", into=owner).status_code == 400
    assert client.get(f"/uploads/{conflict}/status").status_code == 404

    rejected = client.post(f"/studies/{other}/attach", json={"kind": "delivery", "id": tables}, headers=HEADERS)
    assert rejected.status_code == 400
    assert client.get(f"/studies/{tables}").headers["Location"] == f"/studies/{owner}"
    assert "Transfer incomplete" in client.get(f"/studies/{owner}").text
    assert client.get(f"/uploads/{tables}/status").json["complete"] is False


def test_library_resumes_unfinished_member_of_a_study(tmp_path):
    client = create_app(tmp_path / "studies").test_client()
    owner, addition = "a" * 32, "b" * 32
    for key, title, kind, filename, content, into in (
        (owner, "Core delivery", "counts", "counts.tsv", b"gene_id\tM1\nG1\t2\n", None),
        (addition, "Mouse groups", "sheet", "samples.tsv", b"sample_id\tcondition\nM1\tA\n", owner),
    ):
        manifest = dict(
            id=key, title=title, into=into, kind=kind, files=[dict(name=filename, role=kind, size=len(content))]
        )
        assert client.post("/uploads", json=manifest, headers=HEADERS).status_code == 201
        if into:
            index = client.get("/").text
            assert f'href="/uploads/{addition}" aria-label="Resume upload for Core delivery"' in index
            assert "Mouse groups" not in index
        response = client.post(
            f"/uploads/{key}/files/0?offset=0",
            data=content,
            headers={**HEADERS, "X-Chunk-SHA256": hashlib.sha256(content).hexdigest()},
        )
        assert response.status_code == 200
        if not into:
            assert "Sample sheet needed" in client.get("/").text
            detail = client.get(f"/studies/{owner}").text
            assert "Add sample sheet" in detail and "Compare two groups" not in detail

    assert "Review samples for Core delivery" in client.get("/").text
    detail = client.get(f"/studies/{owner}").text
    assert "1 count column matches" in detail and "Compare two groups" in detail


def test_saved_group_weights_keep_the_gene_panel_and_question_in_agreement(tmp_path):
    from tifzoret.web.contrast_samples import saved_groups

    (tmp_path / "samples.tsv").write_text(
        "sample_id\tfactor\tarm\tinclude\n01\tpre\ta\ttrue\n02\tpost\ta\ttrue\n"
        "03\tpost\ta\tfalse\n04\tpre\tb\ttrue\n05\tpost\ta\ttrue\n"
    )
    (tmp_path / "counts.tsv").write_text("gene_id\t01\t02\t03\t04\n")
    (tmp_path / "families.tsv").write_text("family_id\tcells\nf\tfactor|arm\n")
    (tmp_path / "estimand_cell_weights.tsv").write_text(
        "family_id\testimand_id\tcell_key\tweight\nf\tselected\tpost|a\t1\n"
        "f\tselected\tpre|a\t-1\nf\tselected\tpre|b\t0\nf\tother\tpre|b\t1\n"
    )
    groups = saved_groups(tmp_path, {"contrast_id": "selected"})
    assert [(g["weight"], g["samples"]) for g in groups] == [(1, ["02"]), (-1, ["01"])]
    assert groups[0]["levels"] == {"factor": "post", "arm": "a"}
    pair = saved_groups(tmp_path, dict(factor="factor", denominator="pre", numerator="post"))
    assert [g["samples"] for g in pair] == [["01", "04"], ["02"]]
    with pytest.raises(ValueError, match="weights"):
        saved_groups(tmp_path, {"contrast_id": "missing"})
