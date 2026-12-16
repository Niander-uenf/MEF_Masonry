# Reproducing the paper

Every table and figure of the paper "MEF_Masonry: an open finite element
program for thermal and thermo-mechanical analysis of block masonry in fire"
comes from a script or a ready-made project of this repository. Run the
commands from the repository root; results go to `results/` (scripts) or
`results_app/` (projects run from the interface). Times are for two cores of
an Intel Xeon at 2.8 GHz.

| Paper | What | How to repeat it | Output | Time |
|---|---|---|---|---|
| Table 3, Section 4 | Verification suite, 240 cases | `python examples/00_verify_all.py` | `results/verification_summary.csv` and one CSV per script | 7 min |
| Section 4 | Long verification cases (249 cases in all) | `python examples/00_verify_all.py --full` | same | 35 min |
| Table 4, Section 5.1 | Convergence of the BCEPQ wall | `python examples/paper/wall_convergence.py` | `results/paper/wall_convergence.json` | 15 min |
| Table 5, Section 5.2 | Convergence of the dry-stacked prism | `python examples/09_convergence_study.py mesh_nl --meshes 12x20 10x15 8x12 16x30`; the other elements with `--element H8 --meshes 12x20` and `--element W15 --meshes 16x30`; increments with `step_nl --steps 20 80`, tolerances with `tol_nl`; the thermal analysis with `thermal --meshes 12x20 8x12 10x15 --T 600` and `thermal --meshes 8x12 --dts 15 60 --T 600` | `results/convergence_mesh_nl.csv`, `results/convergence_step_nl.csv`, `results/convergence_tol_nl.csv`, `results/convergence_thermal.csv` | 1.5 h |
| Table 6, Section 5.3 | Run times and parallel speed-up | Run times: the "Computation time" item in the summary of each analysis; speed-up: `python examples/paper/speedup.py` | `results.json` of each analysis; speed-up printed | 4 min |
| Tables 7 and 8, Section 6 | Comparison with the ANSYS model of the BCEPQ prism (Sá, 2025) | `python examples/paper/benchmark_ansys.py` (ANSYS input files in `data/ansys_prism_bcepq/`) | `results/paper/benchmark_ansys.json` | 6 min |
| Table 9, Section 7.1 | Hot compression of BCEPQ prisms | `python examples/07_ufv_test_nonlinear.py --calibrated --temperatures 30 600 800 1000 --label _calibrated` | `results/nl_summary_calibrated.csv` | 35 min |
| Table 10, Section 7.3 | Insulation of the walls of Oliveira et al. (2021a) | `python examples/paper/oliveira.py`, `python examples/paper/oliveira_sensitivity.py`, `python examples/paper/oliveira_moved_moisture.py` (moisture moved to the unexposed shell) and `python examples/paper/oliveira_explicit_section.py` (view factors of the cells, conduction of the webs) | `results/paper/oliveira*.json` | 3 min |
| Fig. 2, Table 11, Section 8.1 | Morris screening of the BCEPQ wall | Interface: ready-made project "BCEPQ wall 2.94 × 3.00 m — sensitivity under ISO 834 (Morris, 11 parameters)", run into `results/sensitivity_wall_bcepq/` | `results/sensitivity_wall_bcepq/` | 12 min |
| Sections 3.5 and 8.1 | Checks of the screening: runs without failure excluded, transient creep coefficient 2.35 in the nominal wall, range of α narrowed to 5 to 7 × 10⁻⁶/°C | `python examples/paper/morris_checks.py` and `python examples/paper/morris_narrow_alpha.py` | `results/paper/morris_checks.json`, `results/paper/morris_alpha_5_7/` | 2 min and 40 min |
| Fig. 3, Section 8.2 | Illustrative fire-resistance charts | `python examples/paper/charts.py` | `results/paper/charts/` | 10 min |

Figures 1 to 3 are drawn from these results by `python examples/paper/figures.py`,
which writes SVG to `results/paper/figures/` (and PNG and PDF if `rsvg-convert`
is installed).

The wall analyses of Sections 8.1 and 8.2 use the fast mesh of the sensitivity
studies (10 mm section, 16 beam elements); Section 5.1 shows how far it is from
the recommended mesh.

Version 2.0.0 only translated the program into English: the solver is that of
version 1.0.1, and the results in `results/` were regenerated with 2.0.0.

## Paper on crack closure in heated BCEPQ prisms (draft for Fire Technology)

The scripts are in `examples/fire_technology/`. The runs keep the state of every
increment (displacements, tensile, compressive and effective damage of the
ceramic, contact of every joint element) in one `.npz` per run, 2 to 4 MB each,
in `results/fire_technology/states/`, which is not kept in the repository. The
values drawn in each figure are kept in `examples/fire_technology/figure_data/`.
Times are for one core of an Intel Xeon at 2.3 GHz per run.

| What | How to repeat it | Output | Time |
|---|---|---|---|
| Calibrated prism at 30, 600, 800 and 1000 °C, states kept | `python examples/fire_technology/prism_fields.py` | `results/fire_technology/summary_30_600_800_1000.csv`, `load_displacement_prism_*C.csv`, `states/prism_*C.npz` | 30 min |
| Same prism at 600 and 800 °C without crack closure | `python examples/fire_technology/prism_fields.py --temperatures 600 800 --no-closure` | `results/fire_technology/summary_no_closure_600_800.csv`, `load_displacement_prism_*C_no_closure.csv`, `states/prism_*C_no_closure.npz` | 12 min |
| Figures and their data (prism and mesh; fields after heating; damage evolution at 600 °C; load, joint closure and damage at 30 to 1000 °C; with and without crack closure) | `python examples/fire_technology/figures.py` | `results/fire_technology/figures/fig_*.png` and `fig_*.csv` | 10 s |

The summaries in `results/fire_technology/` come from three runs (30, 600 and
1000 °C together; 800 °C alone; the two runs without closure), so the first
command above writes one summary file where the repository holds two.
