"""Exact SI constants (2019 SI; CODATA 2018 and 2022) for the Python validators.

Written here once so the validators stay consistent; independent of the Rust
code. R keeps the 15 significant digits used before centralization.
"""
E = 1.602176634e-19          # elementary charge, C
N_A = 6.02214076e23          # Avogadro constant, 1/mol
K_B = 1.380649e-23           # Boltzmann constant, J/K
R = 8.31446261815324         # molar gas constant, J/(mol K)
F = N_A * E                  # Faraday constant, C/mol
