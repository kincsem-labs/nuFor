# Citations

Survey rows reference these; fetched 2026-12-19. In-repo refs carry
file:line at base d22b693b50d9.

External:

1. ANSYS Fluent theory guide, KINetics transient solution algorithm
   (operator-split kinetics; cell-by-cell independent chemistry step,
   adaptive substepping inside each cell):
   https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/KINetics_API/i174606172410212.html
2. Pope, S.B., "Computationally efficient implementation of combustion
   chemistry using in situ adaptive tabulation", Combust. Theory Modelling
   1 (1997) 41-63. doi:10.1080/713665229; full text PDF:
   http://tcg.mae.cornell.edu/pubs/Pope_CTM_97.pdf ; group page (splitting
   context, GRI-Mech 3.0 1-D flame ~7.5x post-tabulation):
   https://tcg.mae.cornell.edu/isat.html
3. Singer, M.A., Pope, S.B., Najm, H.N., "Operator-splitting with ISAT to
   model reacting flow with detailed chemistry", Combust. Theory Modelling
   10(2) (2006) 199-217:
   https://tcg.mae.cornell.edu/pubs/Singer_PN_CTM_2005.pdf
4. Ramirez-Miranda, G., Mira, D., Perez-Sanchez, E.J., Surapaneni, A.,
   Borrell, R., Houzeaux, G., Garcia-Gasulla, M., "Dynamic load balance of
   chemical source term evaluation in high-fidelity combustion
   simulations", Computers & Fluids (2023); preprint:
   https://arxiv.org/html/2210.07364v1 (chemistry up to 90% of compute;
   DLB redistribution; MPI-vs-hybrid scalings)
5. Hiremath, V., Lantz, S.R., Wang, H., Pope, S.B., parallel LES/PDF
   chemistry-placement strategies (local vs remote ISAT resolve, PLP/URAN/
   P-URAN): ESSM version
   https://tcg.mae.cornell.edu/pubs/Hiremath_LWP_ESSM_11.pdf ; combined
   reduction+tabulation version
   https://tcg.mae.cornell.edu/pubs/Hiremath_LWP_PCI_12.pdf
6. Cantera documentation, reactor networks / stiff ODE integration
   (SUNDIALS CVODES/IDAS; sparse preconditioned solver, Walker et al. 2023):
   http://cantera.org/stable/reference/reactors/index.html ;
   https://www.cantera.org/stable/examples/python/reactors/preconditioned_integration.html
7. Yu, R., Yu, J., Bai, X.-S., "An improved high-order scheme for DNS of
   low Mach number turbulent reacting flows based on stiff chemistry
   solver" (Strang splitting lineage after Knio/Najm/Wyckoff, J. Comput.
   Phys. 154 (1999) 428-467), J. Comput. Phys. 231(16) (2012) 5504-5521:
   https://www.sciencedirect.com/science/article/abs/pii/S0021999112002306
8. Bauer, J., Bykov, V., Maas, U., "Implementation of ILDMs based on a
   representation in generalized coordinates", ECCOMAS CFD 2006:
   https://publikationen.bibliothek.kit.edu/1000010842/793810
9. "An iterative dynamic chemical stiffness removal method for reacting
   flow simulations" (IDCSR/QSSA explicit chemistry, cost/accuracy vs
   VODE/CVODE), Propulsion and Energy (2024):
   https://link.springer.com/article/10.1007/s44270-024-00006-2
10. PeleC documentation (AMR compressible reacting flow; MPI x OpenMP/GPU
    hierarchy; Strang MOL stepper):
    https://amrex-combustion.github.io/PeleC/ ; algorithms page:
    https://amrex-combustion.github.io/PeleC/Algorithms.html
11. PeleMP paper (hierarchical parallelism, weak scaling to 65k GPUs,
    radiation/soot share <8%), J. Fluids Eng. 146(4) (2024) 041103:
    https://asmedigitalcollection.asme.org/fluidsengineering/article/146/4/041103/1194173/
12. "Computational Improvements for the Eddy Dissipation Concept by
    Operator Splitting and Tabulation" (staggered-split ISAT in OpenFOAM;
    direct-integration comparison):
    https://sciencedirect.com/science/article/pii/B9780444642356502941
13. Chemical kinetics review incl. ILDM/CSP/QSSA time-scale separation
    methods (OpenUM textbook chapter):
    http://eprints.abuad.edu.ng/554/2/b28113640(1).pdf

In-repo (base d22b693b50d9):

- docs/research/engine-cut-mpi-diagnosis.md — #31/#33 receipts; 78-85%
  chem share; net-negative speedups 0.59/0.30.
- crates/nufor-core/src/combustion_march.rs:601-679 — chemistry_substep9;
  cell-independence comment :613-616.
- crates/nufor-core/src/chem_kernel.rs:169-218 — Li2004 per-cell arm
  (adaptive tau*0.2 substeps, 512 cap, rate-scaled positivity).
- crates/nufor-core/src/combustion_closure.rs:55-95 — temperature_at
  Newton inversion (per-cell closure solve inside the substep).
- crates/nufor-core/src/cutcell_combustion_mpi.rs — lane structure;
  HALO_ENGINE :123; collectives :466/:529; chem call :639; replication
  contract :98-101.
- crates/nufor-core/tests/engine_pool_reach.rs — SRD pooling reach
  1-9 cells placement-dependent (why the tail cannot be halo-partitioned).
- crates/nufor-cli/tests/mpi_cli_engine_cut.rs — the byte-identical
  restart gate (unmodified validator for candidate A).
- fortran/api/nuforcombmpi.f90:217-234 — planar-lane precedent: global dt
  reduce then rank-local chem_substep_grid_li on owned cells.
- docs/research/claim-register.md:152-163 — gated slab-parallel chemistry
  bitwise receipts ("Valid because per-cell chemistry depends only on its
  own state").
- docs/numerics/parallel/mpi.md:170-174 — planar 9-sp known-divergent
  characterization gate caveat.