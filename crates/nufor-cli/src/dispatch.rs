//! the unified mpi dispatch table: ONE surface that decides which lane
//! serves an `mpirun -np n` case, which combos are REFUSED loudly, and
//! which fall back to the loud serial rank-0 march (#56 one-writer idiom).
//!
//! why this exists
//! ===============
//! the dispatch used to be a scatter of inline `mpi_launched()` gates
//! across `run_case` / `run_case_axi` / `run_case_2d` / `run_case_2d_sa`,
//! each carrying its own ad-hoc refusal (mixed exit codes, message
//! registers and shutdown discipline) and its own hand-rolled non-root
//! stand-down. this table transcribes that gate chain ONCE, in
//! evaluation order; the fence pins the resulting served/refused matrix
//! both end-to-end (tests/mpi_dispatch_characterization.rs, mpirun) and
//! mpirun-free at the Facts level (this module's unit tests).
//!
//! minimal tier (blueprint steps 1-3): refusal gates + the uniform
//! stand-down only. Serve arms return a lane; the executor/lane wiring
//! lands with the full tier. this module is PURE: no mpi_rank, no io,
//! no process lifecycle. `choose()` never reads the environment beyond
//! the caller-supplied `Facts`, so the matrix is unit-testable without a
//! launcher.
//!
//! order of evaluation = today's textual order in `run_case_2d`:
//! G4 -> G6 -> G7 -> G8 -> G10 -> G11, then the served lanes and the
//! catch-all. refused combos carry the historical message and exit code
//! VERBATIM; unifying those registers is a later step gated by the
//! fence's nonzero assertion.
//
//! step 2 wires `choose()` into `run_case_2d` / `run_case_2d_sa`; serve
//! arms fall through to the existing inline lane bodies.
use nufor_config::{Eos, Equations};

/// the physics combination a case presents, reduced to the facts the lane
/// choice reads. derived once from `cfg` + grid, before any heavy setup.
#[derive(Debug, Clone, PartialEq)]
pub struct Facts {
    /// the equation set, as the router reads it.
    pub equations: Equations,
    /// the thermodynamic closure.
    pub eos: Eos,
    /// `physics.mu > 0` (laminar viscosity present).
    pub viscous: bool,
    /// an SA turbulence state is built (mu > 0 AND a [physics.turbulence]
    /// block was present).
    pub turbulence: bool,
    /// the sa production filter is active (production_filter != Off).
    pub sa_filter_active: bool,
    /// `wall_representation == "cut"` (planar embedded-boundary march).
    pub cut: bool,
    /// a body section is present.
    pub body: bool,
    /// the park5 body mask contains at least one solid cell.
    pub park5_solid_any: bool,
    /// the innermost face y is positive: the annular (r-weighted) form.
    pub annular: bool,
    /// a [physics.spray] block is present.
    pub spray: bool,
    /// `mechanism_name() == "li2004-h2"`.
    pub mech_li2004: bool,
    /// the case presents a combustion eos but the species state is absent.
    pub combustion_state_missing: bool,
    /// the case presents park5 chemistry but the species state is absent.
    pub park5_species_missing: bool,
    /// `mesh.source == "sphere-cone-o-grid"` (curvilinear windowed lane).
    pub o_grid: bool,
    /// `mesh.path` ends with ".msh" (unstructured; serial march only).
    pub msh: bool,
    /// `mpi_launched()`: mpirun or NFOR_MPI=1.
    pub mpi: bool,
}

/// which concrete lane marches the case.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lane {
    /// generic planar euler/viscous/rans kernel (fortran; every rank slabs).
    Planar,
    /// windowed planar cut-cell scheme (rust; replicated state, all ranks).
    PlanarCut,
    /// annular li2004 9-species march (fortran, all ranks slab).
    CombAnnular,
    /// body-aware 5-species park lane (fortran, all ranks slab).
    Park5,
    /// two-temperature euler + landau-teller tail (fortran, all ranks).
    Park2t,
    /// curvilinear windowed o-grid march (rust; replicated, all ranks).
    OGrid,
    /// axisymmetric combustion cut split-merge (rust; all ranks, replicated).
    EngineAxiCut,
    /// serial rank-0 math: rust serial planar march. not constructed in
    /// the minimal tier (serve arms fall through to inline bodies); the
    /// full tier names it.
    #[allow(dead_code)]
    SerialPlanar,
    /// serial rank-0 math: rust serial sa march. not constructed in the
    /// minimal tier; the full tier names it.
    #[allow(dead_code)]
    SerialSa,
}

impl Lane {
    /// who marches: every mpi rank (an mpi decomposition exists) or rank 0
    /// alone (#56 one-writer idiom; non-roots stand down). consumed by the
    /// full tier's rank executor; the minimal tier keeps it for the table.
    #[allow(dead_code)]
    pub fn march_scope(&self) -> MarchScope {
        match self {
            Lane::Planar
            | Lane::PlanarCut
            | Lane::CombAnnular
            | Lane::Park5
            | Lane::Park2t
            | Lane::OGrid
            | Lane::EngineAxiCut => MarchScope::AllRanks,
            Lane::SerialPlanar | Lane::SerialSa => MarchScope::Rank0Only,
        }
    }
}

/// rank executor scope for the chosen lane. consumed by the full tier;
/// the minimal tier keeps it for the table.
#[allow(dead_code)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MarchScope {
    /// every rank advances an owned slab/window; rank 0 writes.
    AllRanks,
    /// rank 0 alone marches and writes; non-root ranks stand down.
    Rank0Only,
}

/// what the dispatch decided.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Choice {
    /// serve the named lane.
    Serve(Lane),
    /// refuse loudly: message + nonzero exit (all ranks).
    Refuse { reason: &'static str, code: i32 },
    /// no lane serves this combo: rank 0 announces and marches the serial
    /// math path; non-root ranks stand down (#56 one-writer idiom).
    SerialFallback { notice: &'static str },
}

/// one rule = one gate. first match wins; mirrors the current if-chain.
pub struct Rule {
    pub when: fn(&Facts) -> bool,
    pub choice: Choice,
}

/// G4: the production-shear filter lives in the rust sa kernels; the mpi
/// rans lane marches in the fortran core, whose transport slab samples the
/// production shear itself, so the filter cannot reach it.
fn planar_equations(f: &Facts) -> bool {
    matches!(f.equations, Equations::Euler2d | Equations::Rans2dSa)
}

fn g4(f: &Facts) -> bool {
    f.mpi && planar_equations(f) && f.sa_filter_active
}
/// the G4/G14 refusal reason, shared by the table and the sa driver's
/// identical belt in `run_case_2d_sa` (the sa march cannot route through
/// the 2d table; it prints the same bytes from one place).
pub const SA_FILTER_REASON: &str = "sa_production_filter serves the serial rust sa lane only; the mpi rans lane (fortran core) does not carry it yet. unset the key or rerun without mpirun.";

const G4: Rule = Rule {
    when: g4,
    choice: Choice::Refuse {
        reason: SA_FILTER_REASON,
        code: 2,
    },
};

/// G6a: the mpi combustion lane serves the li2004 9-species mechanism only.
fn g6_mech(f: &Facts) -> bool {
    f.mpi && planar_equations(f) && matches!(f.eos, Eos::Combustion) && f.annular && !f.mech_li2004
}
/// G6b: the combustion lane is inviscid only.
fn g6_visc(f: &Facts) -> bool {
    f.mpi
        && planar_equations(f)
        && matches!(f.eos, Eos::Combustion)
        && f.annular
        && f.mech_li2004
        && f.viscous
}
/// G6c: the combustion lane is body-free only; the solid band stays serial.
fn g6_body(f: &Facts) -> bool {
    f.mpi
        && planar_equations(f)
        && matches!(f.eos, Eos::Combustion)
        && f.annular
        && f.mech_li2004
        && !f.viscous
        && f.body
}
/// G6d: the combustion mpi lane needs the species state.
fn g6_state(f: &Facts) -> bool {
    f.mpi
        && planar_equations(f)
        && matches!(f.eos, Eos::Combustion)
        && f.annular
        && f.mech_li2004
        && !f.viscous
        && !f.body
        && f.combustion_state_missing
}

/// the park5 lane exclusion: an annular channel with a masked body, or an
/// annular+viscous combo, both stay on the serial rust lane.
fn g7_excluded(f: &Facts) -> bool {
    (f.annular && f.park5_solid_any) || (f.viscous && f.annular)
}
fn g7_serves(f: &Facts) -> bool {
    f.mpi && planar_equations(f) && matches!(f.eos, Eos::Park5) && !g7_excluded(f)
}
/// G7: the park5 lane needs the species state.
fn g7(f: &Facts) -> bool {
    g7_serves(f) && f.park5_species_missing
}

/// G8a: the cut lane serves perfect gas and equilibrium air (and park2t
/// takes its own gate); combustion / park5 fall through to here with the
/// historical message.
fn g8_model(f: &Facts) -> bool {
    f.mpi && planar_equations(f) && f.cut && matches!(f.eos, Eos::Combustion | Eos::Park5)
}
/// G8b: the cut lane does not serve sa turbulence.
fn g8_turb(f: &Facts) -> bool {
    f.mpi
        && planar_equations(f)
        && f.cut
        && matches!(f.eos, Eos::Perfect | Eos::EqAir)
        && f.turbulence
}
/// G8c: the cut lane keeps its scope to the euler operator (no landau-teller).
fn g8_park2t(f: &Facts) -> bool {
    f.mpi && planar_equations(f) && f.cut && matches!(f.eos, Eos::Park2t)
}

/// G10: viscous / turbulent park2t has no mpi lane (the generic lane drops
/// the vibrational relaxation). refuse before any lane claims the case.
fn g10(f: &Facts) -> bool {
    f.mpi && planar_equations(f) && matches!(f.eos, Eos::Park2t) && f.viscous
}

/// G11: belt-and-suspenders twin of G10 inside the park2t lane body
/// (exit 2); unreachable today because G10 fires first. kept in the
/// matrix so a future relaxation of G10 does not silently drop the
/// lane-level refusal.
fn g11(f: &Facts) -> bool {
    g10(f)
}

/// the generic planar lane predicate: eqair always serves (with mu==0 /
/// laminar viscous / sa kernels); perfect gas always serves (inviscid,
/// laminar viscous, or sa kernel via the `mu==0 || visc_lam || rans_sa`
/// rule); park2t inviscid rides its own lane; park5/combustion are not
/// perfect/eqair. cut cases took the cut lane upstream.
fn planar_lane_ok(f: &Facts) -> bool {
    !f.cut && matches!(f.eos, Eos::Perfect | Eos::EqAir)
}

/// the notice carried by the loud serial rank-0 fallbacks.
pub const FALLBACK_NOTICE: &str = "falling back to the serial rank-0 march";

/// the unified dispatch table. first match wins. order mirrors the current
/// if-chain in `run_case_2d` at the reference revision (G4, G6, G7, G8,
/// G10, G11), then the served lanes and the fallbacks + catch-all.
pub const DISPATCH: &[Rule] = &[
    // --- refusal gates, current evaluation order ----------------------
    G4,
    Rule { when: g6_mech, choice: Choice::Refuse {
        // `{mechanism:?}` is filled in at the single refusal site with the
        // runtime mechanism name; the static table cannot carry the Debug
        // formatting inline without a String (choice is Copy).
        reason: "mpi combustion lane supports li2004-h2 only; mechanism {mechanism:?} stays serial (rerun without mpirun)",
        code: 2 } },
    Rule { when: g6_visc, choice: Choice::Refuse {
        reason: "mpi combustion lane is inviscid only; set mu=0 for mpirun",
        code: 2 } },
    Rule { when: g6_body, choice: Choice::Refuse {
        reason: "mpi combustion lane is body-free only; the solid band stays serial",
        code: 2 } },
    Rule { when: g6_state, choice: Choice::Refuse {
        reason: "combustion mpi lane missing the species state",
        code: 2 } },
    Rule { when: g7, choice: Choice::Refuse {
        reason: "park5 mpi lane missing the species state",
        code: 2 } },
    Rule { when: g8_model, choice: Choice::Refuse {
        reason: "the mpi cut-cell lane serves perfect gas and equilibrium air only",
        code: 1 } },
    Rule { when: g8_turb, choice: Choice::Refuse {
        reason: "the planar cut-cell lane does not serve sa turbulence",
        code: 1 } },
    Rule { when: g8_park2t, choice: Choice::Refuse {
        reason: "the mpi cut-cell lane does not serve the park two-temperature eos yet",
        code: 1 } },
    Rule { when: g10, choice: Choice::Refuse {
        reason: "the mpi lane does not serve viscous / turbulent park2t yet; set mu=0 for the inviscid two-temperature lane, or run serial",
        code: 1 } },
    Rule { when: g11, choice: Choice::Refuse {
        reason: "mpi park2t lane is inviscid only; set mu=0 for mpirun",
        code: 2 } },
    // --- served lanes --------------------------------------------------
    // axi engine cut: combustion + cut, li2004, not spray
    Rule { when: |f: &Facts| f.mpi
            && matches!(f.equations, Equations::EulerAxi)
            && matches!(f.eos, Eos::Combustion)
            && f.mech_li2004 && f.cut && !f.spray,
        choice: Choice::Serve(Lane::EngineAxiCut) },
    // o-grid curvilinear lane (unconditional under mpirun)
    Rule { when: |f: &Facts| f.mpi && f.o_grid,
        choice: Choice::Serve(Lane::OGrid) },
    // park2t two-temperature lane (inviscid)
    Rule { when: |f: &Facts| f.mpi && planar_equations(f) && matches!(f.eos, Eos::Park2t) && !f.viscous,
        choice: Choice::Serve(Lane::Park2t) },
    // park5 five-species lane (annular+body / annular+viscous stay serial)
    Rule { when: g7_serves,
        choice: Choice::Serve(Lane::Park5) },
    // li2004 annular combustion lane
    Rule { when: |f: &Facts| f.mpi && planar_equations(f)
            && matches!(f.eos, Eos::Combustion) && f.annular && f.mech_li2004
            && !f.viscous && !f.body && !f.combustion_state_missing,
        choice: Choice::Serve(Lane::CombAnnular) },
    // windowed cut lane (inviscid)
    Rule { when: |f: &Facts| f.mpi && planar_equations(f) && f.cut && matches!(f.eos, Eos::Perfect | Eos::EqAir) && !f.turbulence && !f.viscous,
        choice: Choice::Serve(Lane::PlanarCut) },
    // generic planar euler/viscous/rans lane
    Rule { when: |f: &Facts| f.mpi && planar_lane_ok(f) && planar_equations(f),
        choice: Choice::Serve(Lane::Planar) },
    // --- loud fallbacks + catch-all -----------------------------------
    // planar combustion: no mpi kernel (annular-only core), rank-0 serial
    Rule { when: |f: &Facts| f.mpi && planar_equations(f) && matches!(f.eos, Eos::Combustion) && !f.annular,
        choice: Choice::SerialFallback {
            notice: "no mpi lane serves planar combustion (the li2004 core is annular-only); falling back to the serial rank-0 march" } },
    // viscous cut: the stencil reach is unbounded across solid runs
    Rule { when: |f: &Facts| f.mpi && planar_equations(f) && f.cut && matches!(f.eos, Eos::Perfect | Eos::EqAir) && !f.turbulence && f.viscous,
        choice: Choice::SerialFallback {
            notice: "the windowed mpi cut lane serves the inviscid form only (viscous stencil reach is unbounded across solid runs); falling back to the serial rank-0 march" } },
    // axi spray / other axi classes: single-writer serial
    Rule { when: |f: &Facts| f.mpi && matches!(f.equations, Equations::EulerAxi),
        choice: Choice::SerialFallback { notice: FALLBACK_NOTICE } },
    // unstructured mesh: the serial march stays the only path
    Rule { when: |f: &Facts| f.msh,
        choice: Choice::SerialFallback { notice: FALLBACK_NOTICE } },
    // serial sa lane under mpirun with no mpi lane for the combo
    Rule { when: |f: &Facts| f.mpi && matches!(f.equations, Equations::Rans2dSa),
        choice: Choice::SerialFallback { notice: FALLBACK_NOTICE } },
    // catch-all
    Rule { when: |_f: &Facts| true,
        choice: Choice::SerialFallback { notice: FALLBACK_NOTICE } },
];

/// evaluate the table: pure, first match wins.
pub fn choose(f: &Facts) -> Choice {
    DISPATCH
        .iter()
        .find(|r| (r.when)(f))
        .map(|r| r.choice)
        .unwrap_or(Choice::SerialFallback {
            notice: FALLBACK_NOTICE,
        })
}

/// render a table reason to the exact bytes the inline refusal printed.
/// the one interpolation the table carries is `{mechanism:?}` (the li2004
/// mech name); everything else is already fully spelled out.
pub fn render_reason(reason: &str, mechanism: &str) -> String {
    reason.replace("{mechanism:?}", &format!("{mechanism:?}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn facts(eos: Eos) -> Facts {
        Facts {
            equations: Equations::Euler2d,
            eos,
            viscous: false,
            turbulence: false,
            sa_filter_active: false,
            cut: false,
            body: false,
            park5_solid_any: false,
            annular: false,
            spray: false,
            mech_li2004: true,
            combustion_state_missing: false,
            park5_species_missing: false,
            o_grid: false,
            msh: false,
            mpi: true,
        }
    }

    /// the fence-served pins at the Facts level (mpirun-free).
    #[test]
    fn served_pins() {
        // perfect gas, inviscid: generic lane
        assert_eq!(choose(&facts(Eos::Perfect)), Choice::Serve(Lane::Planar));
        // perfect gas, viscous: generic lane (laminar path)
        let mut f = facts(Eos::Perfect);
        f.viscous = true;
        assert_eq!(choose(&f), Choice::Serve(Lane::Planar));
        // perfect gas + sa: generic lane (rans sa path)
        let mut f = facts(Eos::Perfect);
        f.equations = Equations::Rans2dSa;
        f.viscous = true;
        f.turbulence = true;
        assert_eq!(choose(&f), Choice::Serve(Lane::Planar));
        // park2t inviscid: park2t lane
        assert_eq!(choose(&facts(Eos::Park2t)), Choice::Serve(Lane::Park2t));
        // park2t + sa, mu = 0/unset form: turb block inert, park2t lane
        let mut f = facts(Eos::Park2t);
        f.equations = Equations::Rans2dSa;
        f.turbulence = true;
        assert_eq!(choose(&f), Choice::Serve(Lane::Park2t));
        // park5 with a body: park5 lane
        let mut f = facts(Eos::Park5);
        f.body = true;
        assert_eq!(choose(&f), Choice::Serve(Lane::Park5));
        // eqair inviscid: generic lane
        assert_eq!(choose(&facts(Eos::EqAir)), Choice::Serve(Lane::Planar));
        // cut, perfect, inviscid: cut lane
        let mut f = facts(Eos::Perfect);
        f.cut = true;
        assert_eq!(choose(&f), Choice::Serve(Lane::PlanarCut));
        // engine cut (axi combustion + cut): engine lane
        let mut f = facts(Eos::Combustion);
        f.equations = Equations::EulerAxi;
        f.cut = true;
        f.annular = true;
        assert_eq!(choose(&f), Choice::Serve(Lane::EngineAxiCut));
    }

    /// the fence-refused pins at the Facts level.
    #[test]
    fn refused_pins() {
        // cut + park2t: the two-temperature eos gate inside the cut lane
        let mut f = facts(Eos::Park2t);
        f.cut = true;
        assert_eq!(
            choose(&f),
            Choice::Refuse {
                reason: "the mpi cut-cell lane does not serve the park two-temperature eos yet",
                code: 1
            }
        );
        // sa production filter under mpi: REFUSED (G4)
        let mut f = facts(Eos::Perfect);
        f.equations = Equations::Rans2dSa;
        f.viscous = true;
        f.turbulence = true;
        f.sa_filter_active = true;
        assert_eq!(
            choose(&f),
            Choice::Refuse {
                reason: SA_FILTER_REASON,
                code: 2
            }
        );
        // li2004 mech name is interpolated at render time; pre-render here
        // so the unit pin sees the exact bytes the refusal site prints.
        let mut f = facts(Eos::Combustion);
        f.annular = true;
        f.mech_li2004 = false;
        f.viscous = false;
        f.body = false;
        f.combustion_state_missing = false;
        match choose(&f) {
            Choice::Refuse { reason, code } => {
                assert_eq!(code, 2);
                assert_eq!(
                    render_reason(reason, "gri30"),
                    "mpi combustion lane supports li2004-h2 only; mechanism \"gri30\" stays serial (rerun without mpirun)"
                );
            }
            other => panic!("expected refuse, got {other:?}"),
        }
        // park2t, viscous: REFUSED (G10), exit 1
        let mut f = facts(Eos::Park2t);
        f.viscous = true;
        assert_eq!(choose(&f), Choice::Refuse {
            reason: "the mpi lane does not serve viscous / turbulent park2t yet; set mu=0 for the inviscid two-temperature lane, or run serial",
            code: 1 });
        // viscous cut falls back to the serial rank-0 march (fence pin)
        let mut f = facts(Eos::Perfect);
        f.cut = true;
        f.viscous = true;
        assert_eq!(choose(&f), Choice::SerialFallback {
            notice: "the windowed mpi cut lane serves the inviscid form only (viscous stencil reach is unbounded across solid runs); falling back to the serial rank-0 march" });
    }

    /// G4: the sa-filter refusal fires from either the 2d router or the sa
    /// driver — one site, one message, one code.
    #[test]
    fn sa_filter_refusal_is_uniform() {
        let mut f = facts(Eos::Park5);
        f.equations = Equations::Rans2dSa;
        f.viscous = true;
        f.turbulence = true;
        f.sa_filter_active = true;
        assert_eq!(
            choose(&f),
            Choice::Refuse {
                reason: SA_FILTER_REASON,
                code: 2
            }
        );
    }

    /// the catch-all: annular+viscous park5 has no mpi lane -> rank-0 serial.
    #[test]
    fn catch_all_is_serial_fallback() {
        let mut f = facts(Eos::Park5);
        f.annular = true;
        f.viscous = true;
        assert_eq!(
            choose(&f),
            Choice::SerialFallback {
                notice: FALLBACK_NOTICE
            }
        );
    }

    /// march_scope: every served mpi lane marches all ranks; the serial
    /// fallbacks name a single writer.
    #[test]
    fn march_scopes_are_explicit() {
        assert_eq!(Lane::Planar.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::Park2t.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::Park5.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::CombAnnular.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::PlanarCut.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::OGrid.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::EngineAxiCut.march_scope(), MarchScope::AllRanks);
        assert_eq!(Lane::SerialPlanar.march_scope(), MarchScope::Rank0Only);
        assert_eq!(Lane::SerialSa.march_scope(), MarchScope::Rank0Only);
    }
}
