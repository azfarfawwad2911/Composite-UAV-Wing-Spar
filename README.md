# Minimum-mass composite tubular spar for a small UAV wing

Scripts, finite element input and figures for the preprint *Minimum-Mass Composite Tubular Spar for a Small UAV Wing: Effect of the Twist Limit, Material Scatter and Minimum Ply Thickness* ([doi:10.5281/zenodo.25782309](https://doi.org/10.5281/zenodo.25782309)). The preprint is not peer reviewed. All results are calculated; no spar was built or tested.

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
Deflection and twist from the shell model agree with the screening within 0.7 %. A published GFRP four-point bending benchmark is under-predicted by about 16 %, so these checks do not validate the optimised IM7/8552 tube directly.

## Reproducing
- `matlab/spar_mc_journal.m` and `spar_journal_sensitivity.m` read the saved study in `matlab/out_signed_ncamp/`.
- `matlab/spar_screen_fn.m` is the screening function. The top-level driver that built the saved study is not included yet.
- `fea/run_apdl_list.ps1` runs `spar_lam2.dat` for the cases in `mesh_cases.csv` (set `-Exe` to your Ansys path).

## Limitations
Bare tube carries all torque; no aeroelastic, divergence or flutter analysis; one load case; 1 mm diameter steps.

## References
- Megson, T. H. G. Aircraft Structures for Engineering Students, 5th ed.
- Kaw, A. K. Mechanics of Composite Materials, 2nd ed.
- NCAMP Hexcel 8552/IM7 qualification data. NASA SP-8007 (2020).

## Author and use
Muhammad Azfar Fawwad, NED University. [ORCID](https://orcid.org/0009-0003-3320-2215). AI tools assisted with writing and code, as disclosed in the preprint. No open-source licence is granted yet; please ask before reuse.
