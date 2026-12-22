"""The interaction label must follow its signed cells, including reversed estimands."""

import pytest

pytest.importorskip("flask")
response_order = pytest.importorskip("tifzoret.web.pathway_comparison").response_order


def test_response_order_requires_the_fitted_difference():
    first = {"weights": {"pre|a": -1, "post|a": 1}}
    second = {"weights": {"pre|b": -1, "post|b": 1}}
    weights = {"pre|b": -1, "post|b": 1, "pre|a": 1, "post|a": -1}
    assert response_order([first, second, {"weights": weights}]) == (second, first)
    reverse = {key: -weight for key, weight in weights.items()}
    assert response_order([first, second, {"weights": reverse}]) == (first, second)
    assert response_order([first, second, {"weights": first["weights"] | second["weights"]}]) is None
