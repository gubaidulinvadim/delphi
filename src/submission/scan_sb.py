import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jobsmith import submit_scan

if __name__ == '__main__':
    submit_scan(os.path.join(os.path.dirname(__file__), "sb_vertical_chroma.toml"))
