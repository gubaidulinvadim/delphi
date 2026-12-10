from pathlib import Path
import sys
import tomllib

from facilities_mbtrack2 import v3633
import numpy as np
import pandas as pd
import pytest
from scipy.constants import c, e, m_e

import run_delphi as simulation


SUBMISSION_DIR = Path(__file__).resolve().parents[1] / "src" / "submission"


@pytest.mark.parametrize("plane", ["horizontal", "vertical"])
def test_solver_coefficient_has_electron_current_and_beta_normalization(monkeypatch, plane):
    ring = v3633(IDs="close")
    taub = 36e-12
    g0, a, b = simulation.longdistribution_decomp(taub, typelong="Gaussian")
    calls = []

    def eigensolver(**kwargs):
        calls.append(kwargs)
        return np.array([1 + 2j]), None

    monkeypatch.setattr(simulation, "eigenmodesDELPHI_converged", eigensolver)
    results = simulation.process_eigenmodes(
        nx=1, Ib=[1e-3, 2e-3], taub=taub, ring=ring, id_state="close",
        plane=plane, Z=np.ones((2, 2)), freqs=np.array([1, 2]),
        Qp=1.5, damper_gain=0, impedance_multiplier=1, M=4, Q_s=0.002,
        g0=g0, a=a, b=b, vary_neg=False,
    )
    plane_index = 1 if plane == "vertical" else 0
    tune = ring.tune[plane_index]
    smooth_beta = ring.L / (2 * np.pi * tune)
    expected = (
        1j * 4 * 1e-3 * e / (2 * ring.gamma * m_e * ring.beta * c * tune)
        * ring.optics.local_beta[plane_index] / smooth_beta
    )
    # DELPHI's helper uses rounded values for the electron mass and charge.
    assert calls[0]["coefZ"] == pytest.approx(expected, rel=1e-4)
    assert calls[1]["coefZ"] == pytest.approx(2 * calls[0]["coefZ"])
    assert calls[0]["coefdamper"] == 0
    assert calls[0]["omegaksi"] == pytest.approx(1.5 / ring.ac * ring.omega0)
    assert results["impedance_model"].unique().tolist() == [
        "CP1_IDgap_close_varyNEG_False",
    ]
    np.testing.assert_allclose(results["eigvals_re"], 1 / ring.omega0)
    np.testing.assert_allclose(results["eigvals_im"], 2 / ring.omega0)


@pytest.mark.parametrize("scan_type", [
    "sb_current", "mb_current", "sb_chromaticity", "mb_chromaticity",
])
def test_cli_dispatches_all_scan_types_and_cp1_options(monkeypatch, scan_type):
    calls = []

    def current_scan(**kwargs):
        calls.append(("current", kwargs))

    def chroma_scan(**kwargs):
        calls.append(("chromaticity", kwargs))

    monkeypatch.setattr(simulation, "run_bunch_current_scan", current_scan)
    monkeypatch.setattr(simulation, "run_chroma_scan", chroma_scan)
    monkeypatch.setattr(sys, "argv", [
        "run_delphi.py", "--scan_type", scan_type, "--id_state", "close",
        "--plane", "horizontal", "--no-vary_neg", "--current", "0.002",
        "--Qp", "2.5",
    ])
    simulation.main()

    kind, parameters = calls[0]
    assert parameters["impedance_model"] == "CP1"
    assert parameters["vary_neg"] is False
    assert parameters["id_state"] == "close"
    assert parameters["plane"] == "horizontal"
    assert parameters["sigma_z_filename"] is None
    if scan_type.endswith("_chromaticity"):
        assert kind == "chromaticity"
        assert parameters["Ib"] == 0.002
    else:
        assert kind == "current"
        assert parameters["Qp"] == 2.5


@pytest.mark.parametrize("filename", [
    "sb_vertical_current.toml", "sb_vertical_chroma.toml", "mb_vertical_chroma.toml",
])
def test_toml_and_cli_parameter_dispatch_are_identical(monkeypatch, filename):
    captured = []
    monkeypatch.setattr(
        simulation, "run_bunch_current_scan", lambda **kwargs: captured.append(kwargs),
    )
    monkeypatch.setattr(
        simulation, "run_chroma_scan", lambda **kwargs: captured.append(kwargs),
    )
    path = SUBMISSION_DIR / filename
    simulation.run_from_config(path)
    with path.open("rb") as f:
        parameters = tomllib.load(f)["script"]
    simulation.run_from_parameters(parameters)
    assert captured[0] == captured[1]
    assert captured[0]["impedance_model"] == "CP1"
    assert captured[0]["vary_neg"] is True
    assert 0 <= captured[0]["n_min"] <= captured[0]["n_max"] < captured[0]["M"]


@pytest.mark.parametrize("scan_function", [
    simulation.run_bunch_current_scan, simulation.run_chroma_scan,
])
def test_scans_use_cp1_modes_current_units_and_default_bunch_length(
    monkeypatch, tmp_path, scan_function,
):
    loads = []
    calls = []

    def load(ring, id_state, plane, vary_neg):
        loads.append((id_state, plane, vary_neg))
        return np.array([1e6, 2e6]), np.ones((2, 2))

    def eigensolver(**kwargs):
        calls.append(kwargs)
        return np.array([1 + 2j]), None

    monkeypatch.setattr(simulation, "load_cp1_impedance", load)
    monkeypatch.setattr(simulation, "eigenmodesDELPHI_converged", eigensolver)
    monkeypatch.setattr(simulation, "DATA_DIR", tmp_path)
    results = scan_function(
        id_state="close", plane="horizontal", vary_neg=False,
        M=4, n_min=1, n_max=2, min_value=1, max_value=2, n_scan_points=2,
        sigma_z=12e-12, damper_gain=0.02, impedance_multiplier=3,
    )

    assert loads == [("close", "horizontal", False)]
    assert set(results["nx"]) == {1, 2}
    assert len(calls) == 4
    assert all(call["taub"] == pytest.approx(48e-12) for call in calls)
    assert all(call["coefdamper"] != 0 for call in calls)
    assert all(np.all(call["Z"] == 3) for call in calls)
    if scan_function is simulation.run_bunch_current_scan:
        assert set(results["BunchCurrent"]) == {1e-3, 2e-3}
    else:
        assert set(results["BunchCurrent"]) == {1.2e-3}
        assert set(results["Qp"]) == {1, 2}
    output, = tmp_path.glob("*.csv")
    assert "CP1_IDgap_close_varyNEG_False" in output.name
    assert "plane=horizontal" in output.name
    saved = pd.read_csv(output, sep="\t")
    assert len(saved) == 4
    assert set(saved["ring_model"]) == {"v3633"}


def test_invalid_scan_selection_is_rejected():
    with pytest.raises(ValueError, match="Unknown scan_type"):
        simulation.run_from_parameters({"scan_type": "unknown"})
    with pytest.raises(ValueError, match="supported impedance model"):
        simulation.run_bunch_current_scan(impedance_model="TDR2.1")
    with pytest.raises(ValueError, match="Coupled-bunch modes"):
        simulation.run_chroma_scan(M=1, n_max=1)
