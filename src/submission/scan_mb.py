from utils import get_command_string, execute_commands

if __name__ == '__main__':
    config = {
        'plane': 'vertical',
        'min_val': 0.0,
        'max_val': 3.0,
        'n_scan_points': 7,
        'Q_s': 2.0e-3,
        'sub_mode': 'slurm',
        'damper_gains': [0, 1/50],
        'currents': [1.2],
        'id_states': ['close'],
        'impedance_multipliers': [1],
        'scan_types': ['mb_chromaticity'],
        'n_min': 0,
        'n_max': 3,
    }
    execute_commands(config)