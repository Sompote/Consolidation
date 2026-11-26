# Reproduce the paper

Scripts and data that regenerate every figure, table and number of
"Consolidation of layered soils with analytic truncation-error bounds: a verified
evaluator, benchmarks and design charts" (Youwai and Kongkitkul, submitted to
Computers and Geotechnics), including its Supplementary Material.

    ./reproduce/run_all.sh

needs Python 3.11+ with NumPy, SciPy and Matplotlib, and writes the figures to
`reproduce/figures/` and the numbers to `reproduce/results/`. The order in
`run_all.sh` matters, because some scripts read the JSON written by earlier ones.

| Script | Produces |
|---|---|
| `problem_iso.py` | Fig. 1, the problem in plain terms (isometric column, isochrones, settlement) |
| `hand_schematic_iso.py` | Fig. 2, isometric schematic of the hand calculation |
| `p1_verification.py` | Table 2 and Fig. 3, finite differences against the bounded solution |
| `method_comparison.py` | Table 3 and Fig. 4, conventional and advanced methods |
| `hand_schematic.py` | Fig. 5, hand-calculation flowchart |
| `chart_two_layer.py` | Figs. 6 and 7, design charts |
| `hand_example.py` | Fig. 8, worked example |
| `field_cases.py`, `field_bangkok.py`, `field_figure.py` | Table 4 and Figs. 9 to 11, field cases |
| `error_budget.py` | Table 5, error budget (Section 7.1) |
| `davis_raymond_check.py` | Section 7.2, Davis-Raymond nonlinear check |
| `bounded_hybrid.py`, `finite_difference.py`, `closed_form.py`, `closed_form_linear.py` | hybrid evaluator and verification used by the Supplementary Material |
| `appendix_example.py`, `appendix_figure.py` | Supplementary Section S1, hand calculation |

`paper.aux` holds the equation, section and figure numbers of the compiled
manuscript, so that the schematics quote the right equation numbers.

## Field data

`case_studies/` holds only the values digitised from published sources, with the
provenance of every number in `CASES.md` and `bangkok/BANGKOK.md`. The source
reports are cited there and in the paper (SGI Reports 13, 29 and 63, Hansbo 1960,
Balasubramaniam et al. 2021), and they are not redistributed here.
