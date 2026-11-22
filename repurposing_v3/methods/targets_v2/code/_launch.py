"""Launcher for isolated mode: python -I code/_launch.py <module> [args].
Isolated mode (-I) does not put the script folder on sys.path, so this adds the code folder explicitly and runs the module as __main__."""
import os
import runpy
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
module = sys.argv[1]
sys.argv = [module] + sys.argv[2:]
runpy.run_module(module, run_name="__main__", alter_sys=True)
