"""Launch the integrated Lab 1, Lab 2 and Assignment 1 app."""
from pathlib import Path
import runpy

runpy.run_path(str(Path(__file__).resolve().parent / "02" / "lab2-WONG ZI NING.py"), run_name="__main__")
