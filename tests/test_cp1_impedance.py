from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import impedance


@pytest.mark.parametrize("id_state", ["open", "close"])
@pytest.mark.parametrize("vary_neg", [False, True])
@pytest.mark.parametrize("plane,scale", [("horizontal", 1), ("vertical", 2)])
def test_cp1_adapter_selects_variant_plane_and_positive_hz(
    monkeypatch, id_state, vary_neg, plane, scale,
):
    data = pd.DataFrame(
        {"imag": [30, 40, 50, 60], "real": [3, 4, 5, 6]},
        index=[-1e6, 0, 1e6, 2e6],
    )
    wakefield = SimpleNamespace(
        Zxdip=SimpleNamespace(data=data),
        Zydip=SimpleNamespace(data=2 * data),
    )
    ring = object()
    calls = []

    def load(name, actual_ring):
        calls.append((name, actual_ring))
        return wakefield

    monkeypatch.setattr(impedance, "load_soleil_ii_wf", load)
    freqs, values = impedance.load_cp1_impedance(ring, id_state, plane, vary_neg)

    assert calls == [(f"wf_CP1_IDgap_{id_state}_varyNEG_{vary_neg}", ring)]
    np.testing.assert_array_equal(freqs, [1e6, 2e6])
    np.testing.assert_array_equal(values, scale * np.array([[5, 50], [6, 60]]))
    values *= 3
    assert data.loc[1e6, "real"] == 5


@pytest.mark.parametrize(
    "id_state,plane,vary_neg",
    [("closed", "vertical", True), ("open", "longitudinal", True),
     ("open", "vertical", "False")],
)
def test_invalid_model_selection_fails_before_loading(
    monkeypatch, id_state, plane, vary_neg,
):
    def unexpected_load(*args):
        pytest.fail("Invalid configuration must not load a model")

    monkeypatch.setattr(impedance, "load_soleil_ii_wf", unexpected_load)
    with pytest.raises(ValueError):
        impedance.load_cp1_impedance(object(), id_state, plane, vary_neg)


@pytest.mark.parametrize(
    "frequency,real",
    [([1, 1], [1, 2]), ([1, 2], [np.nan, 2]), ([0, 1], [1, 2])],
)
def test_invalid_impedance_data_is_not_silently_returned(monkeypatch, frequency, real):
    data = pd.DataFrame({"real": real, "imag": [0, 0]}, index=frequency)
    model = SimpleNamespace(Zydip=SimpleNamespace(data=data))
    monkeypatch.setattr(impedance, "load_soleil_ii_wf", lambda *args: model)
    with pytest.raises(ValueError, match="invalid impedance"):
        impedance.load_cp1_impedance(object(), "open", "vertical", True)


def test_missing_cp1_model_propagates_loader_error(monkeypatch):
    def missing_model(*args):
        raise FileNotFoundError("CP1 model is missing")

    monkeypatch.setattr(impedance, "load_soleil_ii_wf", missing_model)
    with pytest.raises(FileNotFoundError, match="CP1 model is missing"):
        impedance.load_cp1_impedance(object(), "open", "vertical", True)
