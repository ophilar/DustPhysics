"""Replay all retained scientific witnesses in isolated Python processes."""
from pathlib import Path
import subprocess
import sys
import sympy

def main():
    print(f"Python {sys.version}; SymPy {sympy.__version__}", flush=True)
    scripts = sorted((Path(__file__).resolve().parent / "reference").glob("*.py"))
    if len(scripts) != 12:
        raise RuntimeError("Reference witness inventory changed")
    for script in scripts:
        print(f"=== {script.name} ===", flush=True)
        subprocess.run([sys.executable, str(script)], check=True)

if __name__ == "__main__":
    main()
