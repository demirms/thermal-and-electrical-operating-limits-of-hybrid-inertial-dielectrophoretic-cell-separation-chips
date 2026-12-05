# Thermal and electrical operating limits of hybrid inertial-dielectrophoretic cell separation chips: code

This repository holds the solver sources, the case set-up scripts and the analysis and figure scripts behind the paper
*"Thermal and electrical operating limits of hybrid inertial-dielectrophoretic cell separation chips"*. It reproduces the
numbers, tables and figures of the paper from OpenFOAM runs of an electro-thermal solver family (electric potential,
Joule heating, conjugate heat transfer through the glass and lid, electrothermal force, dielectrophoretic force on
particles) and from closed-form and symbolic checks. The manuscript itself is not part of the repository.

## What is included

| Folder | Content |
|---|---|
| `kod/solver_electroThermalDEP*`, `kod/solver_electroThermalCHT*` | OpenFOAM 14 solver sources (`.C`, `.H`, `Make/`): the coupled electric / Joule / electrothermal / flow solver `electroThermalDEPFoam` (versions 1-3) and the conjugate heat-transfer solver `electroThermalCHTFoam` (versions 1-3) |
| `kod/case_*` | one folder per study: case generators (`setup_*.py`, they write the OpenFOAM dictionaries and initial fields), run scripts (`run_*.sh`, `batch*.sh`, `build_*.sh`), post-processing scripts, and the small result files (`*.json`, `*.csv`, `*.npz`) that the later scripts and the figure scripts read |
| `kod/case_17_paper_figures` | the figure scripts of the paper (`fig_p*.py`, `crossover_band.py`) and the parameter records of the tables |
| `kod/sympy_check` | symbolic checks of the governing equations, the electrothermal force, the energy balance and the charge-relaxation numbers |
| `kod/params` | one JSON record per figure or table of the paper (script, parameters, domain, mesh, tolerance, software versions) |
| `kod/run_all.txt` | the calculation chain of the post-processing and figure scripts, in run order (`after:` marks a prerequisite script, `girdi:` an input folder, `cikti:` an output folder) |

Not included: the OpenFOAM results (`kod/*/runs/`, about 1 GB, except two small solver logs per coverage-test run), time directories and processor directories, meshes,
logs, and the page images from which published curves were digitised. The digitised curves themselves
(`kod/case_02b_seki2024_cht/digitized/*.csv`, `kod/case_07_dalili2020/digitized/*.csv`) are included; they are used only
for comparison with measurements of the cited papers.

## Environment

- OpenFOAM 14 (Foundation), installed in WSL Ubuntu 24.04 under `/opt/openfoam14`; the run scripts source
  `/opt/openfoam14/etc/bashrc` and work in `~/of_runs/<case>/`, `~/of_src/`. Solvers are built with `wmake`
  (`kod/solver_*/Make/`).
- Python 3.12 with `numpy`, `scipy`, `matplotlib`, `sympy`, `mpmath`; `iapws` (only for `case_19_cht_v3_checks/j15_vogel_check.py`).
  The set-up scripts are also run inside WSL with `python3`.
- Single process, one script after another; the run scripts set `OMP_NUM_THREADS=1`.

## Run order

1. **Build the solvers** in WSL: `bash kod/solver_electroThermalDEP_v2/build_v2.sh` (version 2 of the electric/flow solver);
   `bash kod/case_12_regime_stage1/build_stage1.sh` (electric/flow solver version 3 and conjugate solver version 2);
   `bash kod/case_13_regime_stage2/build_stage2.sh` (conjugate solver version 2, outer-face condition);
   `bash kod/case_19_cht_v3_checks/j11_build_v3.sh` (conjugate solver version 3); `bash kod/case_06_cht_interface_fix/build_cht_solver.sh`
   (conjugate solver version 1 in its corrected form). Version 1 of the electric solver (`kod/solver_electroThermalDEP`) has no build script; it is built with `wmake` in its folder like the others.
2. **Run the OpenFOAM cases.** Each run script takes a run name, the solver and the generator with its arguments, runs the case in
   `~/of_runs/` and copies logs, parameters and final fields to `kod/<case>/runs/<name>/`. The run names that the
   post-processing scripts read are the folder names used inside those scripts (for example `mac_nom_M1`, `A_Q300_nom_M1`,
   `D_P2_48_full`). The arguments of each generator are described in its header. Batch scripts (`batch*.sh`,
   `run_batch*.sh`) hold the fixed run lists of the verification cases (Seki and Tada, Dalili et al., Zhang et al.,
   interdigitated-electrode field).
3. **Post-process and compute the paper's numbers**: run the scripts of `kod/run_all.txt` from top to bottom, one at a time
   (`py kod/<folder>/<script>.py`). Each script reads the runs of step 2 or the result files of earlier scripts and, as a rule, writes
   its own result file next to itself.
4. **Draw the figures**: the figure scripts at the end of `kod/run_all.txt` (`kod/case_17_paper_figures/`) write
   `sekil/<name>.pdf` and `.png` next to `kod/` and the parameter records to `kod/params/`.
   `fig_p01_schematic.py`, `fig_p04_mechanisms.py`, `fig_p05_regime_map.py`, `crossover_band.py` and `fig_p07_phi.py`
   read only the small result files in the repository; `fig_p02_wedge.py`, `fig_p03_seki.py`, `fig_p_tfield.py` and
   `fig_p_ucell.py` also read OpenFOAM results from `runs/` folders; without them `fig_p02_wedge.py` still runs but panel (b) is drawn empty.

Because the result files of the analysis scripts and the solver logs of the coverage-test runs are included, the result map,
Table III and Figs. 1, 6, 7, 8 and 9 can be recomputed without any OpenFOAM run (`map_result_case15.py`,
`phi_collapse_case15.py`, `crossover_band.py` and the figure scripts that read only these files).

## Script, numbers, figure and table of the paper

| Script (under `kod/`) | Computes | Paper |
|---|---|---|
| `case_11_regime_plan/plan_regime_case11.py` | flow rates, Péclet and Reynolds numbers, channel geometry factor, charge-relaxation parameter, thermal-dose threshold temperatures and residence times | Table I; Methods (charge relaxation, thermal dose) |
| `sympy_check/governing_equations.py`, `energy_balance.py`, `acet_force_check.py`, `omega_tau_table.py` | symbolic checks of the governing equations, property laws, electrothermal force, bulk thermal load, peak rise, crossover conductivity, and the charge-relaxation numbers | Methods, Eqs. (1)-(9); Table I |
| `case_03_acet_wedge/setup_acet_wedge.py`, `run_acet_wedge.sh`, `post_acet_wedge.py`, `observed_order.py`, `acet_wedge_exact.py` | electrothermal wedge flow against the closed form, observed order of convergence, fourth-power voltage scaling | Methods (verification), Table II, Fig. 2 |
| `case_09_ide_analytic/` (`setup_case09.py`, `compare_case09.py`, `sc_ide_published.py`) | electrode-array field against the Schwarz-Christoffel solution (gradient of the squared field, DEP force) | Methods (verification) |
| `case_12_regime_stage1/post_g2.py`, `case_13_regime_stage2/post_g2_stage2.py` | outlet rise with temperature-dependent conductivity against the adiabatic closed form | Methods (verification) |
| `case_12_regime_stage1/post_buoy.py` | buoyant slot flow against the exact solution | Methods (verification) |
| `case_02b_seki2024_cht/` (`setup_case02b.py`, `run_*.sh`, `heat_path_fin_model.py`, `post_case02b.py`, `post_heat_path.py`) | coverage test of the thermal model against measured wall temperatures: heat-path band, rises along the channel, transient | Methods (coverage test), Fig. 3 |
| `case_06_cht_interface_fix/rerun_seki.sh` | re-runs of the coverage-test cases with the conjugate solver in its final form | Methods (coverage test), Fig. 3 |
| `case_12_regime_stage1/setup_delrosal.py`, `post_delrosal.py` | flow-through electroporation device of del Rosal et al.: local rise, energy residual | Methods (qualitative comparison) |
| `case_12_regime_stage1/audit_delrosal_conduction3d.py` (`audit_delrosal_conduction3d.json`), `audit_delrosal_scaling.py` (`audit_delrosal_scaling.json`) | independent audit of the del Rosal et al. device without OpenFOAM: published field definition against the printed voltages, Joule power partition, pure-conduction three-dimensional finite-volume estimate of the local rise with its energy balance and a grid check; scaling of the published rises with field strength and flow rate (the second script uses fixed constants printed by the first). They need no `runs/` folder; the first one solves several three-dimensional conduction problems and takes about half a minute on one core | supporting check (the numbers are not in the main text) |
| `case_07_dalili2020/` (`setup_case07.py`, `traj_case07.py`, `compare_case07.py`) | capture criterion of the tilted electrode pair, flow-rate ratio against the published values | Methods (particle model) |
| `case_08_zhang2018/thresholds_case08.py` and `dean/` (`dean_field_case08.py`, `dean_traj_case08.py`) | vertical force balance and equilibrium heights of the beads, Dean secondary flow and trajectory model | Methods (field limit height, particle model) |
| `case_10_thermal_pilot/` (`setup_case10_macro.py`, `setup_case10_micro.py`, `run_case10.sh`, `post_case10.py`) | two-dimensional conjugate section and electrode unit cell at the reference operating points: temperature rises, flow, transients | Table I, Results and Discussion (first paragraphs), Figs. 4 and 5 |
| `case_13_regime_stage2/` (`setup_stage2_macro.py`, `setup_zhang3d.py`, `post_stage2_macro.py`, `post_stage2_sigmaT.py`, `post_zhang3d.py`) | bulk thermal load, advected fraction, peak-to-bulk ratio, conductivity-feedback runs, three-dimensional flanked-leg runs | Table II, Table III, Results and Discussion |
| `case_14_regime_stage2b/post_stage2b_3d.py` | three-dimensional single-channel sensitivity at 100 uL/min, bands against the two-dimensional section | Methods, Results and Discussion, Table II |
| `case_14_regime_stage2b/post_blockD.py`, `table_blockD.py`, `post_M2_blockD.py`, `check_buoy_effect.py`, `setup_micro_switch.py` | unit-cell mechanism decomposition (viscosity, conductivity, permittivity, electrothermal flow, buoyancy), mesh check | Fig. 6, Table II, Results and Discussion (mechanisms) |
| `case_14_regime_stage2b/traj_thermal_stage2b.py`, `post_blockE.py`, `post_blockE3.py` | escape voltage of the 13 um bead with the thermal mechanisms switched on and off, upper-bound runs | Results and Discussion (particle model) |
| `case_15_result_map/map_result_case15.py` | regime map: threshold lines, field and validity limits, working points | Table III, Fig. 7, Results and Discussion |
| `case_15_result_map/phi_collapse_case15.py` | heated fraction against inverse Graetz number, published devices in the load-Péclet plane | Fig. 9 |
| `case_17_paper_figures/crossover_band.py` | crossover conductivity against flow rate, electrode-length band, field-limit height band | Fig. 8, Results and Discussion |
| `case_19_cht_v3_checks/` (`j11_*.py`, `j12_field_height_crossover.py`, `j13_dose_exposure.py`, `j13_consistency_checks.py`, `j15_vogel_check.py`) | solid-cap and ambient-offset effects, conductivity-feedback gain at 100, 300 and 600 uL/min, field-limit evaluation height, dose line against exposure time, consistency of reported values, comparison of the viscosity law with the IAPWS reference | Methods (Eq. 3), Table II, Table III, Figs. 7 and 8, Results and Discussion |
| `case_20_q600_checks/` (`j21_post_m2.py`, `j22_post_q600_3d.py`, `j23_independent_check.py`, `dean_number_arithmetic.py`) | converged fine-mesh unit cell, 600 uL/min three-dimensional section, independent recomputation, Dean numbers and time scales | Table II, Fig. 7, Methods (Dean flow) |
| `case_18_scaling_checks/` (`crossover_threshold_scaling_case18.py`, `peak_ratio_heated_length_case18.py`, `dose_outlet_region_case18.py`, `adiabatic_closed_form_check_case18.py`) | crossover scaling with the heating threshold, peak ratio against heated length, dose along the particle path near the outlet, adiabatic closed form | Results and Discussion, Methods (dose) |
| `case_17_paper_figures/check_closure_values.py` | water properties, lid heat share, closure values | Table I, Methods |
| `fulltext_novelty/lit_fulltext_scaling_checks.py` | order-of-magnitude checks of the dielectric-loss share and the published conductivity range | Results and Discussion |
| `case_17_paper_figures/fig_p01_schematic.py` | schematic of the device and domains | Fig. 1 |
| `case_17_paper_figures/fig_p02_wedge.py` | wedge-flow verification figure | Fig. 2 |
| `case_17_paper_figures/fig_p03_seki.py` | coverage-test figure | Fig. 3 |
| `case_17_paper_figures/fig_p_tfield.py` | temperature field of the conjugate section | Fig. 4 |
| `case_17_paper_figures/fig_p_ucell.py` | electrode unit-cell velocity and temperature fields | Fig. 5 |
| `case_17_paper_figures/fig_p04_mechanisms.py` | signed effects of the individual mechanisms | Fig. 6 |
| `case_17_paper_figures/fig_p05_regime_map.py` | regime map | Fig. 7 |
| `case_17_paper_figures/fig_p07_phi.py` | heated fraction and published conditions | Fig. 9 |
| `case_17_paper_figures/tables_params.py` | parameter records of the tables | Tables I-III |

Common helpers: `case_17_paper_figures/_common.py` (figure settings), `_foam.py` (reader of ASCII OpenFOAM fields),
`record_params.py` (writes the records of `kod/params/`), `case_10_thermal_pilot/params_case10.py` (operating points and
material data), `case_12_regime_stage1/compare_g1.py`, `case_19_cht_v3_checks/j11_common.py`, `j11_map.py`.

Further generators and checks (all named in the run scripts or read by the scripts above):
`case_08_zhang2018/setup_case08.py` (periodic interdigitated-electrode unit cell), `field_profile_case08.py` (its field profiles,
`profiles_case08.npz`), `joule_scale_case08.py` (order-of-magnitude Joule heating and electrothermal estimate);
`case_12_regime_stage1/setup_buoy_slot.py` (buoyant slot case), `setup_g2_adiabatic.py` (adiabatic closed-form case);
`case_13_regime_stage2/setup_bc_slab.py` (check of the outer-face Robin condition);
`case_14_regime_stage2b/setup_zhang3d_wide.py` (glass-slide width sensitivity of the three-dimensional case), `beta_film.py`
(thermal expansion coefficient of water at the film temperature);
`case_03_acet_wedge/fig_acet_validation.py` (wedge verification figure and `acet_wedge_summary.csv`);
`case_19_cht_v3_checks/j11_setup_v3.py` and `case_20_q600_checks/j11_setup_v3.py` (generator of the two-dimensional conjugate
section for solver version 3), `j11_ambient_offset.py`, `j11_cht_fix_verify.py`, `j11_gain_extend.py`, `j11_q600_sigmaT.py`
(post-processing of those runs: ambient offset, solid-cap conductivity, conductivity-feedback gain at 100/300 and 600 uL/min);
`case_19_cht_v3_checks/j11_list_A1.txt` and `j11_list_A2A3B.txt` hold the run lists (name and arguments of `j11_run.sh`, one run per line) that
`j11_queue.sh` works through.

## Licence

MIT, see `LICENSE`.
