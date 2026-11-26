# Reproduce: error budget and nonlinear check

Scripts for Sections 7.1 and 7.2 (Table 5) of "Consolidation of layered soils with
analytic truncation-error bounds". Run from the repository root:

    python3 reproduce/error_budget.py         # Table 5: root tolerance, spectral vs explicit series, ramp substeps, c_v uncertainty
    python3 reproduce/davis_raymond_check.py  # Davis-Raymond nonlinear finite volumes vs the bounded linear U_s

Results are written to `reproduce/results/`. Each script runs in a few seconds and needs NumPy and SciPy.
