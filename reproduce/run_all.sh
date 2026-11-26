#!/bin/sh
# Regenerate every figure and number of the Computers and Geotechnics manuscript.
# Run from anywhere; outputs go to reproduce/figures and reproduce/results.
set -e
cd "$(dirname "$0")"
mkdir -p figures results
export MPLCONFIGDIR="${TMPDIR:-/tmp}/terzaghi-mpl" PAPER_AUX=paper.aux HANDWORKED_REF="the Supplementary Material"
P="python3 scripts"
$P/bounded_hybrid.py        # explicit + spectral hybrid, results/bounded_hybrid.json
$P/finite_difference.py     # finite-difference reference (reads bounded_hybrid.json)
$P/closed_form_linear.py    # Supplementary Material, explicit-series verification figure
$P/p1_verification.py       # Table 2, Fig. 3 (finite differences against the bounded solution)
$P/method_comparison.py     # Table 3, Fig. 4 (conventional and advanced methods)
$P/chart_two_layer.py       # design charts (Figs. 6, 7)
$P/hand_example.py          # worked example (Fig. 8)
$P/appendix_example.py      # hand calculation numbers (Supplementary S1)
$P/appendix_figure.py       # Supplementary Fig. S1
$P/hand_schematic.py        # hand-calculation flowchart (Fig. 5)
$P/hand_schematic_iso.py    # Fig. 2, isometric schematic
$P/problem_iso.py           # Fig. 1, the problem in plain terms
$P/field_cases.py           # Lilla Mellosa and Ska-Edeby fits
$P/field_bangkok.py         # RTN Dockyard fit
$P/field_figure.py          # Figs. 9-11
$P/error_budget.py          # Table 5
$P/davis_raymond_check.py   # Section 7.2 nonlinear check
