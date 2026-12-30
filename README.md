# Minimum-mass composite tubular spar for a small UAV wing

Scripts, finite element input and figures for the preprint *Minimum-Mass Composite Tubular Spar for a Small UAV Wing: Effect of the Twist Limit, Material Scatter and Minimum Ply Thickness* ([doi:10.5281/zenodo.25782309](https://doi.org/10.5281/zenodo.25782309)). All results are calculated; no spar was built or tested.

## Problem
Find the lightest round tube for a 2 kg UAV (load factor 4, semi-span 1 m, chord 0.2 m, V = 20 m/s) with tip deflection ≤ 50 mm, twist ≤ 1°, Tsai–Wu safety factor 1.5 and local buckling factor ≥ 1.5.

## Method and equations
Classical laminate theory screening (MATLAB), layered SHELL181 checks (Ansys Mechanical APDL 2026 R1), Monte Carlo on material properties.

    w(y) = (4W / πL) √(1 − (y/L)²)
    t(y) = w(y)(ξ − 0.25)c + q c² Cm
    φ(y) = ∫ T / GJ ds,   δ = ∬ M / EI
Buckling knock-down follows NASA SP-8007 (2020).

## Results
Lightest carbon design (elliptic lift): [±15]s, 14 mm outer diameter, 48.1 g, against 78.5 g for aluminium. It exceeded the twist limit in 39.42 % of 10 000 samples; a 51.7 g, 15 mm design did not.

![Design map](figures/design_map.png)

## Mesh convergence
Tip twist of the 14 mm tube: 1.0096°, 0.9959°, 0.9915° on 2, 1 and 0.5 mm meshes. Full table: `fea/Topic2_Mesh_Convergence_Status.csv`.

## Boundary conditions
Clamped root ring; distributed lift and torque applied as nodal forces.

## Validation
Deflection and twist from the shell model agree with the screening within 0.7 %. These two models share the same inputs, so the comparison checks the calculation and not the material data.

A separate check, not reported in the preprint, compared the beam prediction with four-point bending tests of GFRP tubes by Betts et al. ([flexure](https://doi.org/10.1016/j.tws.2020.107246), [axial moduli](https://doi.org/10.1016/j.compositesb.2019.05.077)). At 5 to 15 mm deflection the predicted load was about 16 % below the middle of the test curves. Those tubes differ from the IM7/8552 spar, so this does not validate the spar model.

## Reproducing
Written and run in MATLAB R2024a. Run the scripts in `matlab/` in this order; each writes to `matlab/out_signed_ncamp/`.

| Script | What it does |
|---|---|
| `spar_study.m` | Inputs, nominal optima, twist-limit, Cm and thin-wall searches, Pareto fronts, design map |
| `spar_robust.m` | Knock-down, Monte Carlo (N = 2000), reduced-property and ply-thickness studies |
| `spar_mc_robust.m` | Monte Carlo on the reduced-property designs, mass ties |
| `spar_position_map.m` | Effect of spar position |
| `spar_mc_journal.m` | Monte Carlo repeat with N = 10 000 (replaces `montecarlo_robust.csv` from the step above) |
| `spar_journal_sensitivity.m` | Independent mechanics check and one-at-a-time sensitivities |
| `spar_rbdo.m`, `spar_rbdo_curve.m` | Lightest tube for each reliability target |

`spar_screen_fn.m` is the screening function that all of them call. Comments in the scripts mention `materials_database.md`, a working note that is not included; the material data and sources are in Table I of the preprint.
- `fea/run_apdl_list.ps1` runs `spar_lam2.dat` for the cases in `mesh_cases.csv` (set `-Exe` to your Ansys path).

## Limitations
Bare tube carries all torque; no aeroelastic, divergence or flutter analysis; one load case; 1 mm diameter steps.

## References
- Megson, T. H. G. Aircraft Structures for Engineering Students, 5th ed.
- Kaw, A. K. Mechanics of Composite Materials, 2nd ed.
- NCAMP Hexcel 8552/IM7 qualification data. NASA SP-8007 (2020).

## Author and use
Muhammad Azfar Fawwad, NED University. [ORCID](https://orcid.org/0009-0003-3320-2215). AI tools assisted with writing and code, as disclosed in the preprint. No open-source licence is granted yet; please ask before reuse.
