"""Protect the link between the saved fgsea symbols and the stable expression IDs."""

import pytest

pd = pytest.importorskip("pandas")
pytest.importorskip("flask")
pathways = pytest.importorskip("tifzoret.web.pathways")


def test_driver_mapping_preserves_leading_edge_and_engine_tie_break():
    # Tied absolute statistics resolve in the original DE table order, as in pathways.R.
    de = pd.DataFrame(
        [
            ("A", "a-infinite", "Inf"),
            ("A", "a-first", "-4"),
            ("A", "a-tied", "4"),
            ("B", "b-weaker", "2"),
            ("B", "b-stronger", "-3"),
            ("C", "c-missing", "NA"),
        ],
        columns=pathways.DRIVER_FIELDS[:3],
    ).assign(log2_fold_change="", adjusted_p_value="")
    drivers = pathways.ranked_drivers("B;C;A;unresolved", de)
    assert list(zip(drivers.gene_symbol, drivers.gene_id)) == [
        ("B", "b-stronger"),
        ("C", ""),
        ("A", "a-first"),
        ("unresolved", ""),
    ]
