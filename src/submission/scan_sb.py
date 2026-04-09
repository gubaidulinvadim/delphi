from utils import get_command_string, execute_commands

if __name__ == '__main__':
    config = {
        'plane': 'vertical',
        'min_val': 0.0,
        'max_val': 5.0,
        'n_scan_points': 51,
        'Q_s': 2.0e-3,
        'sub_mode': 'slurm',
        'damper_gains': [0, 1/50],
        'currents': [1.2, 6.25],  # Add appropriate values if needed
        'id_states': ['close'],
        'impedance_multipliers': [1],
        'scan_types': ['sb_chromaticity'],
        'n_max': 1
    }
    execute_commands(config)