# Citations

Survey rows reference these. Every URL was fetched and its content checked
during the study pass (2026-12-19); each carries at least one claim actually
used in the two study files. In-repo refs carry `file:line` at base
e2363ee258ca (origin/main tip at study time; PR #46 landed mid-study and
shifted some numbers - all refs were re-verified after the fast-forward).

External, GAP 1 (`10-gap1-curvilinear-axiym.md`, numbered citations):

1. Vinokur, M., "Conservation equations of gasdynamics in curvilinear
   coordinate systems", J. Computational Physics 14 (1974). Strong
   conservation form written in general curvilinear coordinates eliminating
   undifferentiated terms, derived for orthogonal coords then extended to the
   most general transformations. Used for: the statement that a strong
   conservation form EXISTS for arbitrary mappings, which frames Option B's
   closed-polygon identity as a sound special case and Option C's machinery
   as the general import.
   https://ntrs.nasa.gov/citations/19740043137 (doi:10.1016/0021-9991(74)90008-4)
2. Thomas, P.D., Lombard, C.K., "Geometric conservation law and its
   application to flow computations on moving grids", AIAA Journal 17(10)
   (1979) 1030-1037. Origin of the GCL term; central-differenced analytic
   metric forms violate the discrete metric identities on curved meshes; the
   conservative (curl) form restores free-stream preservation. Used for: the
   GCL/metric-consistency obligation Option C would import (and therefore its
   kill rationale), and why nuFor's static-body Option B stays metric-light.
   https://www.semanticscholar.org/paper/Geometric-Conservation-Law-and-Its-Application-to-Thomas-Lombard/a22986b005898aa77a557a01d6363063c9b4e945
   (doi:10.2514/3.61273)
3. Thompson, J.F., Thames, F.C., Mastin, C.W., "Automatic numerical generation
   of body-fitted curvilinear coordinate system for field containing any
   number of arbitrary two-dimensional bodies", J. Computational Physics
   15(3) (1974) 299-319. Classic body-fitted grid GENERATION method for
   arbitrary boundaries. Used for: background context only - marked
   REFERENCE-ONLY in the survey because nuFor meridians stay graphs over x.
   https://www.sciencedirect.com/science/article/abs/pii/0021999174901144
   (doi:10.1016/0021-9991(74)90114-4)
4. "A new Green-Gauss reconstruction on unstructured meshes. Part I: Gradient
   reconstruction", J. Computational Physics 422:108325 (pub. Dec 2020;
   MGG class attributed to Deka et al. by follow-on work, e.g. the auxiliary-
   volume paper's related-work section). Consistent, linearity-preserving
   gradients on arbitrary polygonal meshes incl. large curvature / high aspect
   ratio; iterative on non-orthogonal meshes, iteration count growing with
   non-orthogonality. Used for: naming the gradient-reconstruction machinery
   Option C would import (REFERENCE-ONLY row).
   https://www.sciencedirect.com/science/article/pii/S0021999118306909
   (doi:10.1016/j.jcp.2018.10.023); attribution context:
   https://sciencedirect.com/science/article/pii/S0021999120305544
5. "CurvilinearGrids.jl: A Julia package for curvilinear coordinate
   transformations", JOSS (2025). Frames the same discipline in modern tooling
   language: conservative metrics must obey the GCL (citing Thomas & Lombard)
   and mesh/PDE discretizations must be consistent (citing Visbal & Gaitonde);
   naive inverse-Jacobian metrics "will not be conservative and may introduce
   errors". Used for: corroboration of the Option C cost/risk framing.
   https://joss.theoj.org/papers/10.21105/joss.07508.pdf ; code:
   https://github.com/smillerc/CurvilinearGrids.jl
6. "Optimized geometrical metrics satisfying free-stream preservation",
   Computers & Fluids (2020) / arXiv:1911.03682. Demonstrates that
   optimization-based metric evaluation beats the widely adopted Thomas-
   Lombard computation on curved elements, and catalogues how failure to
   preserve free stream produces spurious sources that "can be catastrophic".
   Used for: the concrete failure mode behind Option C's validation burden.
   https://www.sciencedirect.com/science/article/abs/pii/S0045793020301274 ;
   https://arxiv.org/html/1911.03682v2
7. Azevedo, J.L.F., Fico Jr., N.G.C.R., "Nozzle flow computations using the
   Euler equations", ICAS-92-4.1.2, 18th ICAS Congress, Beijing (1992).
   Inviscid transonic CDV nozzle flowfields (2-D AND axisymmetric) solved in
   strong conservation-law form for general body-conforming curvilinear
   coordinates; grids algebraically generated with exponential stretching
   clustered toward the wall and the throat (stretch factor specified at the
   throat, rescaled by local radius elsewhere); realistic nozzle
   configurations obtained. Used for: feasibility anchor for Option B, and the
   concrete wall/throat clustering recipe cited in its failure-mode 2.
   http://icas.org/icas_archive/ICAS1992/ICAS-92-4.1.2.pdf
8. Bernard-Champmartin, A., Braeunig, J.-P., Ghidaglia, J.-M., "An Eulerian
   finite volume solver for multi-material fluid flows with cylindrical
   symmetry", Computers & Fluids 83 (2013) 170-176. Cell-centered cartesian
   FV adapted to axiym: five conservation laws with source terms, torus cells,
   explicit upwinding of the source required for stationary correctness.
   Used for: validating the repo's explicit-source rectilinear treatment as
   mainstream practice (supports-status-quo row).
   https://www.sciencedirect.com/science/article/abs/pii/S0045793012003714
   (doi:10.1016/j.compfluid.2012.09.014); open full text:
   https://hal.science/hal-00797200v1/document
9. NASA SP-8120, "Liquid rocket engine nozzles" (Space Vehicle Design Criteria,
   July 1976). The design monograph for bell/plug contour generation incl.
   theta_n/theta_e parabolic-bell construction tables. Used for: the contour
   SOURCE class Option A's generator should emit.
   https://ntrs.nasa.gov/citations/19770009165 ; mirror:
   https://www.ibb.ch/publication/NASA-SP/sp8120.pdf
10. NASA CR-3646, "Perfect bell nozzle parametric and optimization curves"
    (1983). Design data for UNTRUNCATED expansion area ratios 10-6100 at
    gamma = 1.2 (the chamber case runs exactly gamma = 1.2); MOC-based
    contours; Rao-comparison truncation analysis. Used for: the eps range and
    gamma match cited in GAP 1's gap-class 2.
    https://ntrs.nasa.gov/api/citations/19830016278/downloads/19830016278.pdf
11. NASA Glenn, "Wind-US conical nozzle results for the AIAA 2nd Propulsion
    Aerodynamics Workshop" (2014). Structured multi-zone axisymmetric grids
    (~71k cells) computing thrust/discharge coefficients for 25-deg conical
    nozzles at NPR 1.4-7.0; wall spacing 1e-4 inches. Used for: the
    structured-grid practice level and the wall-quantity validation targets
    the integrated case would eventually want.
    https://ntrs.nasa.gov/api/citations/20140016834/downloads/20140016834.pdf
    (campaign overview:
    https://ntrs.nasa.gov/api/citations/20120015090/downloads/20120015090.pdf)
12. NASA TM, "Time-accurate Euler/quasi-1D/2D-axisymmetric CFD simulations of
    a three-stream plug nozzle" (2014). CESE vs Wind-US cross-validation of
    steady nozzle flowfields; sensitivity of gross thrust to control-surface
    definition. Used for: cross-code steady-state validation precedent for
    nozzle flowfields (fidelity-target row).
    https://ntrs.nasa.gov/api/citations/20140016828/downloads/20140016828.pdf
13. NASA MSFC contractor report, reacting-flow prediction of Space Shuttle
    Main Engine combustion-chamber/nozzle flow with PHOENICS on a
    NON-ORTHOGONAL BODY-FITTED coordinate system, k-epsilon, transonic nozzle
    features captured (1985). Used for: precedent that NASA ran reacting
    full-nozzle flowfields on body-fitted coordinates decades ago (Option B
    class, reacting).
    https://ntrs.nasa.gov/api/citations/19850010707/downloads/19850010707.pdf

External, GAP 2 (`20-gap2-engine-settle.md`, G-numbered citations):

G1. OpenFOAM Foundation, User Guide: "Case termination". Documents
    `residualControl`: steady-state SIMPLE solvers terminate when the initial
    residual of listed fields falls below per-field absolute thresholds
    (`p 1e-2`, `(Ux Uy) 1e-4`, ...). Used for: survey row G1.
    https://www.openfoam.com/documentation/guides/latest/doc/guide-solvers-case-termination.html
G2. OpenFOAM Foundation, User Guide 6.3 "Solution and algorithm control" +
    the `simpleControl` API source. Per-solver tolerance/relTol/maxIter for
    transient correctors; `criteriaSatisfied()` implements the absolute-tolerance
    conjunction across monitored fields. Used for: survey rows G1/G2.
    https://www.openfoam.com/documentation/user-guide/6-solving/6.3-solution-and-algorithm-control ;
    https://www.openfoam.com/documentation/guides/latest/api/simpleControl_8C_source.html
G3. SU2 documentation v7, "Solver Setup" - convergence-criteria section (+
    Troubleshooting page on stop-too-early behavior). `CONV_FIELD` monitored
    fields; residual floor `CONV_RESIDUAL_MINVAL` (log10); coefficient Cauchy
    criteria `CONV_CAUCHY_ELEMS`/`CONV_CAUCHY_EPS`; monitoring delay
    `CONV_STARTITER`; ALL-fields conjunction ("stops if all fields reach their
    respective stopping criterion"); periodic-flow windowing via
    `WINDOW_CAUCHY_CRIT`/`CONV_WINDOW_FIELD`. Used for: survey rows G3/G4/G5,
    the warm-up-exclusion analog, and the conjunctive stop-rule design.
    https://su2code.github.io/docs_v7/Solver-Setup ;
    https://su2code.github.io/docs_v7/Troubleshooting
G4. SU2 repository, `config_template.cfg` (master). Shipped defaults showing
    the production pattern in one file: `CONV_FIELD=DRAG`,
    `CONV_RESIDUAL_MINVAL=-8`, `CONV_STARTITER=10`, `CONV_CAUCHY_EPS=1E-10`,
    `WINDOW_CAUCHY_CRIT=YES`, `CONV_WINDOW_FIELD=(TAVG_DRAG,TAVG_LIFT)`.
    Used for: survey rows G3/G4/G5 defaults.
    https://github.com/su2code/SU2/blob/master/config_template.cfg

In-repo evidence anchors relied on by both studies (no external citation):
`cases/engine-wall-bracket/stationarity.py` (drift/noise/slope criterion,
Bartlett effective count, refuted-periodic-orbit premise),
`cases/engine-wall-bracket/gates.json` (`settlement_criterion` block incl.
`secondary_unsettled` reasons), `cases/chamber-throat/gates.py` +
`settled/settled.json` (committed settle-record gating),
`crates/nufor-core/tests/engine_pool_reach.rs` +
`docs/research/engine-cut-mpi-diagnosis.md` Correction 1 (placement-dependent
pool reach 1-9 cells, worst overshoot 8.93x), the #33 perf table in
`docs/research/engine-cut-mpi-diagnosis.md` (0.59x np=2 / 0.30x np=4,
chemistry 78-85% share), and `cases/engine-cut-chem-bands/PROVENANCE.md` +
`gate-pass.txt` (#46 implementation receipt and byte-gate PASS excerpt).