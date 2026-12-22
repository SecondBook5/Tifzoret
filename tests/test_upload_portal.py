"""Receipt and retry invariants, exercised without a sequencing workflow."""

import hashlib

import pytest

pytest.importorskip("flask")
pytest.importorskip("pandas")
uploads = pytest.importorskip("tifzoret.web.uploads")
create_app = pytest.importorskip("tifzoret.web").create_app

HEADERS = {"X-Tifzoret": "workspace"}


def test_receipt_commits_only_verified_bytes(tmp_path, monkeypatch):
    monkeypatch.setattr(uploads, "CHUNK", 4)
    root = tmp_path / "studies"
    client = create_app(root).test_client()
    key = "1" * 32
    data = dict(id=key, title="Delivery", kind="bam", files=[dict(name="sample.bam", role="bam", size=6)])
    response = client.post("/uploads", headers=HEADERS, json=data)
    assert response.status_code == 201
    assert client.post("/uploads", headers=HEADERS, json=data).status_code == 200
    path = response.json["url"]
    assert client.get(path + "/setup").status_code == 409

    def chunk(offset, block, digest=None):
        return client.post(
            f"{path}/files/0?offset={offset}",
            data=block,
            headers={**HEADERS, "X-Chunk-SHA256": digest or hashlib.sha256(block).hexdigest()},
        )

    assert chunk(0, b"abcd", "bad").status_code == 400
    assert chunk(0, b"abc").status_code == 400
    assert chunk(0, b"abcd").json["received"] == 4
    assert chunk(0, b"abcd").status_code == 409
    assert client.get(path + "/files/0/checksums").json == [hashlib.sha256(b"abcd").hexdigest()]
    file = root.parent / "uploaded-studies" / key / "sample.bam"
    with file.open("ab") as stream:
        stream.write(b"uncommitted")
    assert not client.get(path + "/status").json["complete"]
    assert chunk(4, b"ef").json["received"] == 6
    assert file.read_bytes() == b"abcdef"
    assert client.get(path + "/status").json["complete"]
    assert client.get(path + "/setup").status_code == 200
    assert client.post("/uploads", headers=HEADERS, json=dict(data, title="Different")).status_code == 409


@pytest.mark.parametrize("name", ["../counts.tsv", "x/y.tsv", "bad\\name", ""])
def test_invalid_filename_is_rejected(tmp_path, name):
    client = create_app(tmp_path / "studies").test_client()
    response = client.post(
        "/uploads",
        headers=HEADERS,
        json=dict(id="2" * 32, title="Study", kind="counts", files=[dict(name=name, role="counts", size=12)]),
    )
    assert response.status_code == 400


def test_mixed_folder_delivery_preserves_distinct_relative_paths(tmp_path):
    client = create_app(tmp_path / "studies").test_client()
    contents = {
        "core/counts.tsv": ("counts", b"matrix"),
        "core/group1/aligned.bam": ("bam", b"one"),
        "core/group2/aligned.bam": ("bam", b"two"),
        "core/group2/aligned.bam.bai": ("index", b"index"),
        "samples.tsv": ("sheet", b"metadata"),
    }
    files = [
        dict(path=path, name=path.split("/")[-1], role=role, size=len(data)) for path, (role, data) in contents.items()
    ]
    key = "a" * 32
    manifest = dict(id=key, title="Folder delivery", kind="mixed", files=files)
    start = client.post("/uploads", headers=HEADERS, json=manifest)
    assert start.status_code == 201
    url = start.json["url"]
    for f in start.json["files"]:
        role, data = contents[f["path"]]
        assert (f["name"], f["role"]) == (f["path"].split("/")[-1], role)
        result = client.post(
            f"{url}/files/{f['number']}?offset=0",
            data=data,
            headers={**HEADERS, "X-Chunk-SHA256": hashlib.sha256(data).hexdigest()},
        )
        assert result.status_code == 200
        assert (tmp_path / "uploaded-studies" / key / f["path"]).read_bytes() == data
    assert client.post("/uploads", headers=HEADERS, json=manifest).json["complete"]


@pytest.mark.parametrize("path", ["../x.bam", "core/../x.bam", "/x.bam", "C:/a/x.bam", "a//x.bam", "core/y.bam"])
def test_folder_paths_are_validated(path):
    with pytest.raises(ValueError):
        uploads.source_path("x.bam", path)


@pytest.mark.parametrize(
    "roles",
    [
        ["counts", "bam", "counts"],
        ["bam", "index"],
        ["counts", "sheet"],
        ["counts", "bam", "sheet", "sheet"],
    ],
)
def test_mixed_delivery_requires_one_matrix_and_bams(roles):
    files = [
        dict(name=f"{i}." + {"bam": "bam", "index": "bai"}.get(role, "tsv"), role=role, size=1)
        for i, role in enumerate(roles)
    ]
    with pytest.raises(ValueError):
        uploads.checked_manifest(dict(id="b" * 32, title="Delivery", kind="mixed", files=files))
