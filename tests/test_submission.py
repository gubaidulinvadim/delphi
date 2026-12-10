from pathlib import Path
import tomllib

import pytest

from jobsmith import Job, Submitter, generate_scan_configs, submit_scan
from jobsmith.utils import write_toml


SUBMISSION_DIR = Path(__file__).resolve().parents[1] / "src" / "submission"


@pytest.mark.parametrize("filename,count", [
    ("sb_vertical_current.toml", 2),
    ("sb_vertical_chroma.toml", 4),
    ("mb_vertical_chroma.toml", 2),
])
def test_cp1_scan_configs_roundtrip_and_generate_delphi_mpi_submission(
    tmp_path, monkeypatch, filename, count,
):
    def unexpected_submission(*args, **kwargs):
        pytest.fail("Submission generation must not execute a scheduler command")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("jobsmith.core.subprocess.run", unexpected_submission)
    with (SUBMISSION_DIR / filename).open("rb") as f:
        config = tomllib.load(f)
    jobs = generate_scan_configs(config)
    assert len(jobs) == count

    for name, generated in jobs:
        config_file = tmp_path / f"{name}.toml"
        write_toml(generated, config_file)
        job = Job.from_toml(config_file)
        assert job.script_params["impedance_model"] == "CP1"
        assert job.script_params["vary_neg"] is True
        assert "filename" not in job.script_params
        script = Submitter(server="ccrt")._write_submission_script(job, str(config_file))
        text = Path(script).read_text()
        assert "#MSUB -n 1\n" in text
        assert "#MSUB -c 4\n" in text
        assert "module load mpi/openmpi/4.1.4" in text
        assert "--ctr-module openmpi-4.1.4" in text
        assert "-C delphi" in text
        assert "/home/dockeruser/delphi/src/simulation/run_delphi.py" in text
        assert f"--config_file {config_file}" in text


def test_cp1_submission_dry_run_never_executes_scheduler(monkeypatch, tmp_path, capsys):
    def unexpected_submission(*args, **kwargs):
        pytest.fail("Dry run must not submit jobs")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(Submitter, "submit", unexpected_submission)
    submit_scan(str(SUBMISSION_DIR / "mb_vertical_chroma.toml"), dry_run=True)
    assert "Generated 2 job(s)" in capsys.readouterr().out
    assert list(tmp_path.iterdir()) == []
