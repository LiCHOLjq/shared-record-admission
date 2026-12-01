"""Repository entry point for integrity checks, standard-library audit and replay."""
from pathlib import Path
import runpy

if __name__ == '__main__':
    runpy.run_path(str(Path(__file__).resolve().parent/'study'/'reproduce.py'), run_name='__main__')
