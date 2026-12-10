"""Adapt the CP1 impedance model to DELPHI's frequency-domain interface."""

import numpy as np
from facilities_mbtrack2.SOLEIL_II.IMPEDANCE_MODEL.load import load_soleil_ii_wf


def cp1_model_name(id_state: str, vary_neg: bool) -> str:
    if id_state not in ("open", "close"):
        raise ValueError("id_state must be 'open' or 'close'")
    if not isinstance(vary_neg, bool):
        raise ValueError("vary_neg must be a boolean")
    return f"CP1_IDgap_{id_state}_varyNEG_{vary_neg}"


def load_cp1_impedance(ring, id_state: str, plane: str, vary_neg: bool):
    """Return positive frequencies in Hz and real/imaginary impedance columns.

    The facilities loader divides the beta-weighted sum by the local beta.
    The matching local-to-smooth-beta conversion is applied to DELPHI's coefZ.
    Both packages use the transverse symmetry Z(-f) = -conj(Z(f)).
    """
    if plane not in ("horizontal", "vertical"):
        raise ValueError("plane must be 'horizontal' or 'vertical'")
    model_name = cp1_model_name(id_state, vary_neg)
    wakefield = load_soleil_ii_wf(f"wf_{model_name}", ring)
    component = wakefield.Zydip if plane == "vertical" else wakefield.Zxdip
    data = component.data.loc[component.data.index > 0]
    frequencies = data.index.to_numpy(dtype=float)
    impedance = data[["real", "imag"]].to_numpy(dtype=float, copy=True)
    if (
        len(frequencies) < 2
        or not np.isfinite(frequencies).all()
        or not np.isfinite(impedance).all()
        or not (np.diff(frequencies) > 0).all()
    ):
        raise ValueError(f"{model_name} has invalid impedance frequency data")
    return frequencies, impedance
