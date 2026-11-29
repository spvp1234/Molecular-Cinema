"""
Wrapper entrypoint forwarding to 2_visualization.py.
"""
from importlib import import_module

if __name__ == "__main__":
    mod = import_module("2_visualization")
    mod.run_visualization()
