"""
Wrapper entrypoint forwarding to 1_simulation.py.
"""
from importlib import import_module

if __name__ == "__main__":
    mod = import_module("1_simulation")
    mod.run_simulation()
