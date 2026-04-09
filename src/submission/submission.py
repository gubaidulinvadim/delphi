import os, sys, subprocess

sys.path.append('../')
from simulation.utils import get_parser_for_delphi
def write_submission_script(job_name, job_time, filename,
    id_state,
    sigma_z,
    plane,
    scan_type,
    Ib,
    Qp,
    min_value,
    max_value,
    n_scan_points,
    Q_s,
    n_max,
    damper_gain,
    impedance_multiplier, 
    sub_mode):
    if sub_mode == "ccrt":
        return write_tmp_submission_script_ccrt(job_name, 
        job_time, filename,
                                    id_state,
                                    sigma_z,
                                    plane,
                                    scan_type,
                                    Ib,
                                    Qp,
                                    min_value,
                                    max_value,
                                    n_scan_points,
                                    Q_s,
                                    n_max,
                                    damper_gain,
                                    impedance_multiplier)
    elif sub_mode == "slurm":
        return write_submission_script_slurm(job_name, job_time, filename,
                                                id_state,
                                                sigma_z,
                                                plane,
                                                scan_type,
                                                Ib,
                                                Qp,
                                                min_value,
                                                max_value,
                                                n_scan_points,
                                                Q_s,
                                                n_max,
                                                damper_gain,
                                                impedance_multiplier)

def write_tmp_submission_script_ccrt( job_name, job_time, filename,
    id_state,
    sigma_z,
    plane,
    scan_type,
    Ib,
    Qp,
    min_value,
    max_value,
    n_scan_points,
    Q_s,
    n_max,
    damper_gain,
    impedance_multiplier):
    MOUNT_FOLDER = "/ccc/work/cont003/soleil/gubaiduv/delphi"
    dst_folder = "/home/dockeruser/delphi"
    IMAGE_NAME = "delphi"
    SCRIPT_NAME = "/home/dockeruser/delphi/src/simulation/run_delphi.py"
    with open(job_name, "w") as f:
        f.write("#!/bin/bash\n")
        f.write("#MSUB -m work,scratch\n")
        f.write("#MSUB -q milan\n")
        f.write("#MSUB -Q long\n")
        f.write("#MSUB -n 1\n")
        f.write("#MSUB -c 4\n")
        f.write(f"#MSUB -T {job_time}\n")
        f.write("#MSUB -A soleil\n")
        f.write(f"#MSUB -o /ccc/cont003/home/soleil/gubaiduv/{job_name}.err\n")
        f.write(f"#MSUB -e /ccc/cont003/home/soleil/gubaiduv/{job_name}.out\n")
        f.write("module purge\n")
        f.write(
            f"ccc_mprun -C {IMAGE_NAME} -E '--ctr-mount src={MOUNT_FOLDER:},dst={dst_folder:}' -- python {SCRIPT_NAME:} --filename {filename:} --id_state {id_state:} --sigma_z {sigma_z:} --plane {plane:} --scan_type {scan_type:} --current {Ib:} --Qp {Qp:} --min_value {min_value:} --max_value {max_value:} --n_scan_points {n_scan_points:} --Q_s {Q_s:} --n_max {n_max:} --damper_gain {damper_gain:} --impedance_multiplier {impedance_multiplier:}\n"
            )


def write_submission_script_slurm(
    job_name,
    job_time,
    filename,
    id_state,
    sigma_z,
    plane,
    scan_type,
    Ib,
    Qp,
    min_value,
    max_value,
    n_scan_points,
    Q_s,
    n_max,
    damper_gain,
    impedance_multiplier
):
    mount_folder = (
        "/lustre/scratch/sources/physmach/gubaidulin/delphi"
    )
    machine_data_folder = "/lustre/scratch/sources/physmach/gubaidulin/machine_data"
    image_name = "/lustre/scratch/sources/physmach/gubaidulin/delphi.sif"
    script_name = "/home/dockeruser/delphi/src/simulation/run_delphi.py"
    with open(job_name, "w") as f:
        f.write("#!/bin/bash\n")
        f.write("#SBATCH --partition sumo\n")
        f.write("#SBATCH -n 4\n")
        f.write("#SBATCH --time={:}\n".format(job_time))
        f.write("#SBATCH --export=ALL\n")
        f.write("#SBATCH --mail-user='gubaidulinvadim@gmail.com'\n")
        f.write("#SBATCH --mail-type=begin,end,requeue\n")
        f.write(
            "#SBATCH --error=/home/sources/physmach/gubaidulin/err/{0:}.err\n".
            format(job_name))
        f.write(
            "#SBATCH --output=/home/sources/physmach/gubaidulin/out/{0:}.err\n"
            .format(job_name))
        f.write("module load tools/singularity/current\n")
        f.write(
            f"singularity exec -e --no-home -B {mount_folder}:/home/dockeruser/delphi/,{machine_data_folder}:/home/dockeruser/machine_data {image_name} python {script_name}  --filename {filename} --id_state {id_state} --sigma_z {sigma_z} --plane {plane} --scan_type {scan_type} --current {Ib} --Qp {Qp} --min_value {min_value} --max_value {max_value} --n_scan_points {n_scan_points} --Q_s {Q_s} --n_max {n_max} --damper_gain {damper_gain} --impedance_multiplier {impedance_multiplier}\n")
    return job_name

def submit_job(job_name, sub_mode):
    if sub_mode == "ccrt":
        subprocess.run(f"ccc_msub {job_name}", shell=True)
    elif sub_mode == "slurm":
        subprocess.run(f"sbatch {job_name}", shell=True)
    os.remove(job_name)
if __name__ == "__main__":
    parser = get_parser_for_delphi()
    parser.add_argument(
        "--sub_mode",
        action="store",
        metavar="SUB_MODE",
        type=str,
        default="ccrt",
        help=
        'Submission mode. Accepted values are ["local", "ccrt", "slurm"], defaults to "ccrt"',
    )
    parser.add_argument("--job_name", 
    action="store",
    metavar="JOB_NAME",
    type=str,
    default="test_job",
    help="Name of the job. Defaults to test_job.")
    parser.add_argument("--job_time",
    action="store",
    metavar="JOB_TIME",
    type=str,
    default="00:30:00",
    help="Time for the job. Defaults to 00:30:00.")
    args = parser.parse_args()
    job_name = write_submission_script(
        args.job_name, 
        args.job_time,
        args.filename,
    args.id_state,
    args.sigma_z,
    args.plane,
    args.scan_type,
    args.current,
    args.Qp,
    args.min_value,
    args.max_value,
    args.n_scan_points,
    args.Q_s,
    args.n_max,
    args.damper_gain,
    args.impedance_multiplier,
    args.sub_mode
    )
    submit_job(job_name, args.sub_mode)
