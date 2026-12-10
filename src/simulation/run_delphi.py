import logging
import os
from pathlib import Path
import sys
import tomllib

if os.getenv("DELPHI_PATH"):
    sys.path.append(os.environ["DELPHI_PATH"])

from DELPHI import (
    compute_damper_matrix,
    computes_coef,
    eigenmodesDELPHI_converged,
    longdistribution_decomp,
)
from facilities_mbtrack2 import v3633
import numpy as np
import pandas as pd
from scipy.constants import e
from scipy.interpolate import interp1d
from tqdm import tqdm

from impedance import cp1_model_name, load_cp1_impedance
from utils import get_parser_for_delphi

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)
DATA_DIR = Path(__file__).resolve().parents[2] / "data"


def get_and_interpolate_sigmas(file_path: str, current: float):
    """Read rms bunch length in seconds and energy spread at a current in A."""
    data = np.loadtxt(
        file_path, delimiter="\t", usecols=(1, 2, 3),
        dtype=np.float64, skiprows=1,
    )
    currents, sigmas, sigmadp = data.T
    sigma = interp1d(currents * 1e-3, sigmas)(current)
    sigma_dp = interp1d(currents * 1e-3, sigmadp)(current)
    return float(sigma), float(sigma_dp)


def process_eigenmodes(
    nx, Ib, taub, ring, id_state, plane, Z, freqs, Qp, damper_gain,
    impedance_multiplier, M, Q_s, g0, a, b, vary_neg=True,
) -> pd.DataFrame:
    """Process one coupled-bunch mode for the supplied bunch currents."""
    plane_index = 1 if plane == "vertical" else 0
    tune = ring.tune[plane_index]
    tune_fraction = tune - np.floor(tune)
    beta_delphi = ring.L / (2 * np.pi * tune)
    beta_ratio = ring.optics.local_beta[plane_index] / beta_delphi
    dnormfactor = 1
    if damper_gain:
        damper_matrix = compute_damper_matrix(
            0, 0, 0, M, 0.0, ring.omega0, tune_fraction, a, b, taub, g0,
        )
        dnormfactor = 2 * np.pi * damper_matrix[0, 0, 0, 0]

    records = []
    for bunch_current in tqdm(Ib):
        Nb = bunch_current / e / ring.f0
        coefdamper, coefZ = computes_coef(
            f0=ring.f0, dmax=damper_gain, b=b, g0=g0[0],
            dnormfactor=dnormfactor, taub=taub, dphase=0, M=M, Nb=Nb,
            gamma=ring.gamma, Q=tune, particle="electron",
        )
        coefZ *= beta_ratio
        eigvals, *_ = eigenmodesDELPHI_converged(
            nx=nx, M=M, omegaksi=Qp / ring.ac * ring.omega0,
            omega0=ring.omega0, tunefrac=tune_fraction,
            a=a, b=b, taub=taub, g=g0, Z=Z, kmax=5, freqZ=freqs,
            coefdamper=coefdamper, coefZ=coefZ, omegas=Q_s * ring.omega0,
            flageigenvect=False, optimized_convergence=True,
            lmaxold=-1, nmaxold=-1, crit=5e-2, abseps=1e-3,
        )
        for value in eigvals:
            records.append({
                "BunchCurrent": bunch_current,
                "eigvals_re": value.real / ring.omega0,
                "eigvals_im": value.imag / ring.omega0,
                "Qp": Qp, "BunchLength": taub, "nx": nx,
                "id_state": id_state, "plane": plane,
                "damper_gain": damper_gain, "damper_phase": 0,
                "impedance_multiplier": impedance_multiplier,
                "impedance_model": cp1_model_name(id_state, vary_neg),
                "ring_model": "v3633",
            })
    return pd.DataFrame.from_records(records)


def _prepare_scan(impedance_model, id_state, plane, vary_neg, M, n_min, n_max):
    if impedance_model != "CP1":
        raise ValueError("The supported impedance model is CP1")
    if not 0 <= n_min <= n_max < M:
        raise ValueError("Coupled-bunch modes must satisfy 0 <= n_min <= n_max < M")
    cp1_model_name(id_state, vary_neg)
    ring = v3633(IDs=id_state)
    freqs, Z = load_cp1_impedance(ring, id_state, plane, vary_neg)
    return ring, freqs, Z


def _save_results(results, id_state, plane, vary_neg, scan_type, **parameters):
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    details = ",".join(f"{key}={value}" for key, value in parameters.items())
    filename = (
        f"delphi({cp1_model_name(id_state, vary_neg)},plane={plane},"
        f"scan={scan_type},{details}).csv"
    )
    results.to_csv(DATA_DIR / filename, sep="\t")


def run_bunch_current_scan(
    impedance_model="CP1", id_state="open", sigma_z_filename=None,
    sigma_z=9e-12, plane="vertical", Qp=0.0, min_value=0.1, max_value=5.0,
    n_scan_points=50, M=1, Q_s=0.0021, n_max=0, n_min=0, damper_gain=0,
    impedance_multiplier=1.0, vary_neg=True,
) -> pd.DataFrame:
    """Scan bunch current in mA using CP1 and save eigenmode results."""
    ring, freqs, Z = _prepare_scan(
        impedance_model, id_state, plane, vary_neg, M, n_min, n_max,
    )
    Z *= impedance_multiplier
    currents = 1e-3 * np.linspace(min_value, max_value, n_scan_points)
    if sigma_z_filename is not None:
        sigma_z, _ = get_and_interpolate_sigmas(sigma_z_filename, currents[0])
    taub = 4 * sigma_z
    g0, a, b = longdistribution_decomp(taub, typelong="Gaussian")

    logger.info("Running CP1 bunch current scan")
    results = pd.concat([
        process_eigenmodes(
            nx=nx, Ib=currents, taub=taub, ring=ring, id_state=id_state,
            plane=plane, Z=Z, freqs=freqs, Qp=Qp, damper_gain=damper_gain,
            impedance_multiplier=impedance_multiplier, M=M, Q_s=Q_s,
            g0=g0, a=a, b=b, vary_neg=vary_neg,
        )
        for nx in range(n_min, n_max + 1)
    ], ignore_index=True)
    _save_results(
        results, id_state, plane, vary_neg, "current", sigma_z=sigma_z,
        Qp=Qp, M=M, Q_s=Q_s, n_min=n_min, n_max=n_max,
        damper_gain=damper_gain, ximpedance=impedance_multiplier,
    )
    return results


def run_chroma_scan(
    impedance_model="CP1", sigma_z_filename=None, id_state="open",
    sigma_z=9e-12, plane="vertical", Ib=1.2e-3, min_value=0.1, max_value=5.0,
    n_scan_points=50, M=1, Q_s=0.0021, n_max=0, n_min=0, damper_gain=0,
    impedance_multiplier=1.0, vary_neg=True,
) -> pd.DataFrame:
    """Scan chromaticity at a fixed bunch current in A using CP1."""
    ring, freqs, Z = _prepare_scan(
        impedance_model, id_state, plane, vary_neg, M, n_min, n_max,
    )
    Z *= impedance_multiplier
    if sigma_z_filename is not None:
        sigma_z, _ = get_and_interpolate_sigmas(sigma_z_filename, Ib)
    taub = 4 * sigma_z
    g0, a, b = longdistribution_decomp(taub, typelong="Gaussian")

    logger.info("Running CP1 chromaticity scan")
    results = pd.concat([
        process_eigenmodes(
            nx=nx, Ib=[Ib], taub=taub, ring=ring, id_state=id_state,
            plane=plane, Z=Z, freqs=freqs, Qp=Qp, damper_gain=damper_gain,
            impedance_multiplier=impedance_multiplier, M=M, Q_s=Q_s,
            g0=g0, a=a, b=b, vary_neg=vary_neg,
        )
        for Qp in np.linspace(min_value, max_value, n_scan_points)
        for nx in range(n_min, n_max + 1)
    ], ignore_index=True)
    _save_results(
        results, id_state, plane, vary_neg, "chromaticity", sigma_z=sigma_z,
        Ib=Ib, M=M, Q_s=Q_s, n_min=n_min, n_max=n_max,
        damper_gain=damper_gain, ximpedance=impedance_multiplier,
    )
    return results


def run_from_parameters(parameters: dict) -> pd.DataFrame:
    """Dispatch CLI or TOML parameters through the same scan interface."""
    scan_type = parameters.get("scan_type", "sb_current")
    if scan_type not in (
        "sb_current", "mb_current", "sb_chromaticity", "mb_chromaticity",
    ):
        raise ValueError(f"Unknown scan_type: {scan_type}")
    defaults = {
        "impedance_model": "CP1", "id_state": "open", "vary_neg": True,
        "sigma_z": 9e-12, "plane": "vertical", "min_value": 0.1,
        "max_value": 5.0, "n_scan_points": 50, "M": 1, "Q_s": 2.1e-3,
        "n_max": 0, "n_min": 0, "damper_gain": 0,
        "impedance_multiplier": 1.0,
    }
    common = {key: parameters.get(key, value) for key, value in defaults.items()}
    common["sigma_z_filename"] = parameters.get("sigmas_filename") or None
    if scan_type.endswith("_chromaticity"):
        return run_chroma_scan(Ib=parameters.get("current", 1.2e-3), **common)
    return run_bunch_current_scan(Qp=parameters.get("Qp", 0.0), **common)


def run_from_config(config_file: str) -> pd.DataFrame:
    with open(config_file, "rb") as f:
        config = tomllib.load(f)
    return run_from_parameters(config["script"])


def main():
    args = get_parser_for_delphi().parse_args()
    if args.config_file is not None:
        run_from_config(args.config_file)
    else:
        run_from_parameters(vars(args))


if __name__ == "__main__":
    main()
