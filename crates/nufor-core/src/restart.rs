//! restart: save and reload the full run state as a compact binary file.
//!
//! the format is a magic header carrying an explicit schema version, the block
//! shape, and the conserved arrays as little-endian f64, so a restart recovers
//! the solution bit-for-bit. the reader is strict: it validates the schema
//! version, the exact file size, and the header values, so a corrupt or
//! future-schema file fails loudly instead of being silently misread. the
//! legacy pre-versioned layout is still accepted and reported as version 0.

use std::path::Path;

use crate::solver::ConservedState;
use crate::Error;

/// the current restart schema version.
pub const RESTART_VERSION: u8 = 1;
/// magic that prefixes the current, versioned layout.
const MAGIC: &[u8; 4] = b"NUFR";
/// magic of the legacy, pre-versioned layout, still readable as version 0.
const LEGACY_MAGIC: &[u8; 6] = b"NUFR1\0";
/// magic of the 2d layout (rho, mx, my, e over an nx*ny grid).
const MAGIC2D: &[u8; 4] = b"NUF2";
/// magic of the 2d layout that also carries the species composition planes.
const MAGIC2DS: &[u8; 4] = b"NUFS";
/// magic of the trailing block that records the mesh a 2d restart was
/// written on, so a restart cannot be read onto a different grid.
const MAGIC2DM: &[u8; 4] = b"NUFM";
/// an upper bound on n so a corrupt size field cannot drive a huge allocation.
const MAX_CELLS: u64 = 100_000_000;
/// reserved header bytes for n, gamma, time, and step.
const HDR: usize = 32;
/// header bytes for the 2d layout: n, nx, ny, gamma, time, step.
const HDR2D: usize = 48;
/// header bytes for the species layout: the 2d header plus the species count.
const HDR2DS: usize = 56;

/// the full state recovered from a restart file.
#[derive(Debug, Clone, PartialEq)]
pub struct RestartData {
    /// the conserved state.
    pub state: ConservedState,
    /// ratio of specific heats.
    pub gamma: f64,
    /// the simulated time the run reached.
    pub time: f64,
    /// the number of steps taken.
    pub step: u64,
    /// the restart schema version the file was written with.
    pub version: u8,
}

/// the full 2d state recovered from a restart file.
#[derive(Debug, Clone, PartialEq)]
pub struct RestartData2d {
    /// the conserved 2d state (rho, mx, my, e, flat row-major over nx*ny).
    pub state: crate::state2d::ConservedState2d,
    /// grid columns.
    pub nx: usize,
    /// grid rows.
    pub ny: usize,
    /// ratio of specific heats.
    pub gamma: f64,
    /// the simulated time the run reached.
    pub time: f64,
    /// the number of steps taken.
    pub step: u64,
    /// an optional trailing aux plane (e.g. the SA nu_tilde field), present
    /// when the writer appended one; absent in the plain conserved-only file.
    pub aux: Option<Vec<f64>>,
    /// the species composition planes, one per species, when the file was
    /// written in the species layout; absent in the conserved-only file.
    pub species: Option<Vec<Vec<f64>>>,
    /// the x face coordinates of the mesh the file was written on, when the
    /// writer recorded them. absent in a file written without a mesh.
    pub mesh_faces: Option<Vec<f64>>,
    /// the y face coordinates of the mesh the file was written on, when the
    /// writer recorded them. absent in a file written without a mesh.
    pub mesh_faces_y: Option<Vec<f64>>,
}

/// whether the face coordinates recorded in a restart match a mesh.
///
/// the comparison is on the face coordinates, not the cell count, because
/// a cell count does not identify a graded grid. two grids can share a
/// shape and differ in their face coordinates, and reading a restart
/// written on one onto the other would apply the field to the wrong
/// physical locations with no error.
///
/// the tolerance is scaled to the domain, so a uniform grid round-trips
/// through the file's exact binary representation while a genuinely
/// different mesh still fails.
pub fn mesh_matches(g: &crate::grid2d::Grid2d, fx: Option<&[f64]>, fy: Option<&[f64]>) -> bool {
    let (Some(fx), Some(fy)) = (fx, fy) else {
        // a restart written without a mesh block carries no identity to
        // check, so it is accepted.
        return true;
    };
    if fx.len() != g.faces_x.len() || fy.len() != g.faces_y.len() {
        return false;
    }
    let span = (g.xmax - g.xmin)
        .abs()
        .max((g.ymax - g.ymin).abs())
        .max(1.0);
    let tol = 1.0e-12 * span;
    fx.iter()
        .zip(g.faces_x.iter())
        .all(|(a, b)| (a - b).abs() <= tol)
        && fy
            .iter()
            .zip(g.faces_y.iter())
            .all(|(a, b)| (a - b).abs() <= tol)
}

/// the header fields carried by a 2d restart file.
#[derive(Debug, Clone, PartialEq)]
pub struct Restart2dMeta {
    /// grid columns.
    pub nx: usize,
    /// grid rows.
    pub ny: usize,
    /// ratio of specific heats.
    pub gamma: f64,
    /// the simulated time the run reached.
    pub time: f64,
    /// the number of steps taken.
    pub step: u64,
    /// the x face coordinates of the mesh the state belongs to, written into
    /// the file so a restart cannot be read onto a different grid.
    pub mesh_faces: Option<Vec<f64>>,
    /// the y face coordinates of the mesh the state belongs to.
    pub mesh_faces_y: Option<Vec<f64>>,
}

/// writes a full 2d state to a restart file in the NUF2 layout.
pub fn write_restart2d(
    path: &Path,
    state: &crate::state2d::ConservedState2d,
    meta: Restart2dMeta,
) -> Result<(), Error> {
    write_restart2d_impl(path, state, meta, None)
}

/// writes a full 2d state plus one trailing aux plane (the SA lane's
/// nu_tilde) to a restart file; readers accept the file with or without it.
pub fn write_restart2d_aux(
    path: &Path,
    state: &crate::state2d::ConservedState2d,
    meta: Restart2dMeta,
    aux: &[f64],
) -> Result<(), Error> {
    write_restart2d_impl(path, state, meta, Some(aux))
}

/// serializes the conserved planes and the optional aux plane into the NUF2
/// layout.
fn write_restart2d_impl(
    path: &Path,
    state: &crate::state2d::ConservedState2d,
    meta: Restart2dMeta,
    aux: Option<&[f64]>,
) -> Result<(), Error> {
    let n = state.rho.len();
    let mut planes = 4;
    if let Some(a) = aux {
        if a.len() != n {
            return Err(Error::InvalidArgs);
        }
        planes += 1;
    }
    if n < 2
        || n != state.mx.len()
        || n != state.my.len()
        || n != state.e.len()
        || n != meta.nx * meta.ny
        || meta.nx < 2
        || meta.ny < 2
    {
        return Err(Error::InvalidArgs);
    }
    if (n as u64) > MAX_CELLS {
        return Err(Error::InvalidArgs);
    }
    let mut out = Vec::with_capacity(MAGIC2D.len() + HDR2D + planes * n * 8);
    out.extend_from_slice(MAGIC2D);
    out.extend_from_slice(&(n as u64).to_le_bytes());
    out.extend_from_slice(&(meta.nx as u64).to_le_bytes());
    out.extend_from_slice(&(meta.ny as u64).to_le_bytes());
    out.extend_from_slice(&meta.gamma.to_le_bytes());
    out.extend_from_slice(&meta.time.to_le_bytes());
    out.extend_from_slice(&meta.step.to_le_bytes());
    for a in [&state.rho, &state.mx, &state.my, &state.e] {
        for v in a {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    if let Some(a) = aux {
        for v in a {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    write_mesh_block(
        &mut out,
        meta.mesh_faces.as_deref(),
        meta.mesh_faces_y.as_deref(),
    );
    std::fs::write(path, &out).map_err(|_| Error::KernelFailure)
}

/// append the block that records the mesh a restart was written on.
///
/// a cell count does not identify a mesh: two graded grids can have the
/// same shape and different face coordinates, so reading a restart written
/// on one onto the other applies the field to the wrong physical
/// locations with no error. the block carries the face coordinates, so the
/// reader can refuse that mismatch.
///
/// the block is appended after the state planes, so a file without it
/// still reads as the plain layout.
fn write_mesh_block(out: &mut Vec<u8>, fx: Option<&[f64]>, fy: Option<&[f64]>) {
    let (Some(fx), Some(fy)) = (fx, fy) else {
        return;
    };
    if fx.len() < 2 || fy.len() < 2 {
        return;
    }
    out.extend_from_slice(MAGIC2DM);
    out.extend_from_slice(&(fx.len() as u64).to_le_bytes());
    out.extend_from_slice(&(fy.len() as u64).to_le_bytes());
    for v in fx {
        out.extend_from_slice(&v.to_le_bytes());
    }
    for v in fy {
        out.extend_from_slice(&v.to_le_bytes());
    }
}

/// read the trailing mesh block, when the file carries one.
///
/// the block starts at the first `NUFM` magic at or after the state
/// planes. a file without the block reports no mesh.
fn read_mesh_block(bytes: &[u8], start: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    if bytes.len() < start + MAGIC2DM.len() + 16 {
        return None;
    }
    let mut pos = start;
    while pos + MAGIC2DM.len() + 16 <= bytes.len() {
        if &bytes[pos..pos + 4] != MAGIC2DM {
            pos += 1;
            continue;
        }
        let nx = u64::from_le_bytes(bytes[pos + 4..pos + 12].try_into().ok()?) as usize;
        let ny = u64::from_le_bytes(bytes[pos + 12..pos + 20].try_into().ok()?) as usize;
        if nx < 2 || ny < 2 {
            return None;
        }
        let need = pos + 20 + (nx + ny) * 8;
        if need > bytes.len() {
            return None;
        }
        let mut fx = Vec::with_capacity(nx);
        let mut cur = pos + 20;
        for _ in 0..nx {
            fx.push(f64::from_le_bytes(bytes[cur..cur + 8].try_into().ok()?));
            cur += 8;
        }
        let mut fy = Vec::with_capacity(ny);
        for _ in 0..ny {
            fy.push(f64::from_le_bytes(bytes[cur..cur + 8].try_into().ok()?));
            cur += 8;
        }
        return Some((fx, fy));
    }
    None
}

/// writes a full 2d state plus the species composition planes to a restart
/// file in the species layout: the conserved four, then one plane per
/// species, each plane flat row-major over nx*ny.
pub fn write_restart2d_species(
    path: &Path,
    state: &crate::state2d::ConservedState2d,
    meta: Restart2dMeta,
    planes: &[Vec<f64>],
) -> Result<(), Error> {
    let n = state.rho.len();
    if planes.is_empty() || planes.iter().any(|pl| pl.len() != n) {
        return Err(Error::InvalidArgs);
    }
    if n < 2
        || n != state.mx.len()
        || n != state.my.len()
        || n != state.e.len()
        || n != meta.nx * meta.ny
        || meta.nx < 2
        || meta.ny < 2
    {
        return Err(Error::InvalidArgs);
    }
    if (n as u64) > MAX_CELLS {
        return Err(Error::InvalidArgs);
    }
    let ns = planes.len();
    let mut out = Vec::with_capacity(MAGIC2DS.len() + HDR2DS + (4 + ns) * n * 8);
    out.extend_from_slice(MAGIC2DS);
    out.extend_from_slice(&(n as u64).to_le_bytes());
    out.extend_from_slice(&(meta.nx as u64).to_le_bytes());
    out.extend_from_slice(&(meta.ny as u64).to_le_bytes());
    out.extend_from_slice(&meta.gamma.to_le_bytes());
    out.extend_from_slice(&meta.time.to_le_bytes());
    out.extend_from_slice(&meta.step.to_le_bytes());
    out.extend_from_slice(&(ns as u64).to_le_bytes());
    for a in [&state.rho, &state.mx, &state.my, &state.e] {
        for v in a {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    for plane in planes {
        for v in plane {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    write_mesh_block(
        &mut out,
        meta.mesh_faces.as_deref(),
        meta.mesh_faces_y.as_deref(),
    );
    std::fs::write(path, &out).map_err(|_| Error::KernelFailure)
}

/// reads a species-layout restart file back into the conserved state and the
/// composition planes.
pub fn read_restart2d_species(path: &Path) -> Result<RestartData2d, Error> {
    let bytes = std::fs::read(path).map_err(|_| Error::KernelFailure)?;
    if bytes.len() < MAGIC2DS.len() + HDR2DS || &bytes[..4] != MAGIC2DS {
        return Err(Error::InvalidArgs);
    }
    let rd = &bytes[MAGIC2DS.len()..MAGIC2DS.len() + HDR2DS];
    let n = u64::from_le_bytes(rd[0..8].try_into().unwrap()) as usize;
    let nx = u64::from_le_bytes(rd[8..16].try_into().unwrap()) as usize;
    let ny = u64::from_le_bytes(rd[16..24].try_into().unwrap()) as usize;
    let gamma = f64::from_le_bytes(rd[24..32].try_into().unwrap());
    let time = f64::from_le_bytes(rd[32..40].try_into().unwrap());
    let step = u64::from_le_bytes(rd[40..48].try_into().unwrap());
    let ns = u64::from_le_bytes(rd[48..56].try_into().unwrap()) as usize;
    if !(2..=MAX_CELLS as usize).contains(&n)
        || nx < 2
        || ny < 2
        || n != nx * ny
        || ns == 0
        || !gamma.is_finite()
        || !time.is_finite()
        || gamma <= 1.0
    {
        return Err(Error::InvalidArgs);
    }
    let base = MAGIC2DS.len() + HDR2DS;
    if bytes.len() < base + (4 + ns) * n * 8 {
        return Err(Error::InvalidArgs);
    }
    let mesh = read_mesh_block(&bytes, base + (4 + ns) * n * 8);
    let mesh_len = if mesh.is_some() {
        bytes.len() - (base + (4 + ns) * n * 8)
    } else {
        0
    };
    if bytes.len() - base - mesh_len != (4 + ns) * n * 8 {
        return Err(Error::InvalidArgs);
    }
    let mut cur = base;
    let mut take = |count: usize| -> Vec<f64> {
        let mut v = Vec::with_capacity(count);
        for _ in 0..count {
            let slice: [u8; 8] = bytes[cur..cur + 8].try_into().unwrap();
            cur += 8;
            v.push(f64::from_le_bytes(slice));
        }
        v
    };
    let rho = take(n);
    let mx = take(n);
    let my = take(n);
    let e = take(n);
    let species: Vec<Vec<f64>> = (0..ns).map(|_| take(n)).collect();
    let (mesh_faces, mesh_faces_y) = match mesh {
        Some((fx, fy)) => (Some(fx), Some(fy)),
        None => (None, None),
    };
    Ok(RestartData2d {
        state: crate::state2d::ConservedState2d { rho, mx, my, e },
        nx,
        ny,
        gamma,
        time,
        step,
        aux: None,
        species: Some(species),
        mesh_faces,
        mesh_faces_y,
    })
}

/// reads a 2d restart file back, validating magic, schema shape, and size.
pub fn read_restart2d(path: &Path) -> Result<RestartData2d, Error> {
    let bytes = std::fs::read(path).map_err(|_| Error::KernelFailure)?;
    if bytes.len() < MAGIC2D.len() + HDR2D || &bytes[..4] != MAGIC2D {
        return Err(Error::InvalidArgs);
    }
    let rd = &bytes[MAGIC2D.len()..MAGIC2D.len() + HDR2D];
    let n = u64::from_le_bytes(rd[0..8].try_into().unwrap()) as usize;
    let nx = u64::from_le_bytes(rd[8..16].try_into().unwrap()) as usize;
    let ny = u64::from_le_bytes(rd[16..24].try_into().unwrap()) as usize;
    let gamma = f64::from_le_bytes(rd[24..32].try_into().unwrap());
    let time = f64::from_le_bytes(rd[32..40].try_into().unwrap());
    let step = u64::from_le_bytes(rd[40..48].try_into().unwrap());
    if !(2..=MAX_CELLS as usize).contains(&n)
        || nx < 2
        || ny < 2
        || n != nx * ny
        || !gamma.is_finite()
        || !time.is_finite()
        || gamma <= 1.0
    {
        return Err(Error::InvalidArgs);
    }
    // the file is the state planes, optionally an aux plane, and
    // optionally the trailing mesh block. the mesh block's size depends on
    // the face counts, so the exact total is computed after the planes are
    // located.
    let base = MAGIC2D.len() + HDR2D;
    if bytes.len() < base + 4 * n * 8 {
        return Err(Error::InvalidArgs);
    }
    let mesh = read_mesh_block(&bytes, base + 4 * n * 8);
    let mesh_len = if mesh.is_some() {
        // the block is the tail of the file, so its length is the
        // difference from the state's end.
        bytes.len() - (base + 4 * n * 8)
    } else {
        0
    };
    let state_end = base + 4 * n * 8;
    let remaining = bytes.len() - state_end;
    // the remaining bytes are the aux plane and/or the mesh block.
    let aux_len = remaining - mesh_len;
    if aux_len != 0 && aux_len != n * 8 {
        return Err(Error::InvalidArgs);
    }
    let mut cur = base;
    let mut take = |count: usize| -> Vec<f64> {
        let mut v = Vec::with_capacity(count);
        for _ in 0..count {
            let slice: [u8; 8] = bytes[cur..cur + 8].try_into().unwrap();
            cur += 8;
            v.push(f64::from_le_bytes(slice));
        }
        v
    };
    let rho = take(n);
    let mx = take(n);
    let my = take(n);
    let e = take(n);
    let aux = if aux_len == n * 8 {
        Some(take(n))
    } else {
        None
    };
    let (mesh_faces, mesh_faces_y) = match mesh {
        Some((fx, fy)) => (Some(fx), Some(fy)),
        None => (None, None),
    };
    Ok(RestartData2d {
        state: crate::state2d::ConservedState2d { rho, mx, my, e },
        nx,
        ny,
        gamma,
        time,
        step,
        aux,
        species: None,
        mesh_faces,
        mesh_faces_y,
    })
}

/// writes a full state to a restart file in the current versioned format.
pub fn write_restart(
    path: &Path,
    state: &ConservedState,
    gamma: f64,
    time: f64,
    step: u64,
) -> Result<(), Error> {
    let n = state.rho.len();
    if n < 2 || state.rho.len() != state.m.len() || state.rho.len() != state.e.len() {
        return Err(Error::InvalidArgs);
    }
    if (n as u64) > MAX_CELLS {
        return Err(Error::InvalidArgs);
    }
    let mut out = Vec::with_capacity(MAGIC.len() + 1 + HDR + 3 * n * 8);
    out.extend_from_slice(MAGIC);
    out.push(RESTART_VERSION);
    out.extend_from_slice(&(n as u64).to_le_bytes());
    out.extend_from_slice(&gamma.to_le_bytes());
    out.extend_from_slice(&time.to_le_bytes());
    out.extend_from_slice(&step.to_le_bytes());
    for a in [&state.rho, &state.m, &state.e] {
        for v in a {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    std::fs::write(path, &out).map_err(|_| Error::KernelFailure)
}

/// reads a restart file back into a full state, validating schema and shape.
pub fn read_restart(path: &Path) -> Result<RestartData, Error> {
    let bytes = std::fs::read(path).map_err(|_| Error::KernelFailure)?;

    // detect the layout: versioned magic plus an explicit version byte, or the
    // legacy magic; anything else is not a restart file.
    let (version, base) = if bytes.len() >= LEGACY_MAGIC.len() && &bytes[..6] == LEGACY_MAGIC {
        (0u8, 6usize)
    } else if bytes.len() >= 5 && &bytes[..4] == MAGIC {
        (bytes[4], 5usize)
    } else {
        return Err(Error::InvalidArgs);
    };

    // a file from a newer schema version than this build cannot be trusted.
    if version > RESTART_VERSION {
        return Err(Error::IncompatibleVersion);
    }

    let want = base.checked_add(HDR).ok_or(Error::InvalidArgs)?;
    if bytes.len() < want {
        return Err(Error::InvalidArgs);
    }
    let rd = &bytes[base..base + HDR];
    let n = u64::from_le_bytes(rd[0..8].try_into().unwrap());
    if !(2..=MAX_CELLS).contains(&n) {
        return Err(Error::InvalidArgs);
    }
    let gamma = f64::from_le_bytes(rd[8..16].try_into().unwrap());
    let time = f64::from_le_bytes(rd[16..24].try_into().unwrap());
    let step = u64::from_le_bytes(rd[24..32].try_into().unwrap());
    let n = n as usize;

    // strict: the file must be exactly the expected size, no truncation or
    // trailing bytes that would hide a mismatched layout.
    let expected = base + HDR + 3 * n * 8;
    if bytes.len() != expected {
        return Err(Error::InvalidArgs);
    }
    // a well-formed file still must carry meaningful physics.
    if !(gamma.is_finite() && time.is_finite() && gamma > 1.0) {
        return Err(Error::InvalidArgs);
    }

    let mut cur = base + HDR;
    let mut take = |count: usize| -> Vec<f64> {
        let mut v = Vec::with_capacity(count);
        for _ in 0..count {
            let slice: [u8; 8] = bytes[cur..cur + 8].try_into().unwrap();
            cur += 8;
            v.push(f64::from_le_bytes(slice));
        }
        v
    };
    let rho = take(n);
    let m = take(n);
    let e = take(n);
    Ok(RestartData {
        state: ConservedState { rho, m, e },
        gamma,
        time,
        step,
        version,
    })
}
