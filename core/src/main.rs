//! Solver core for layerwise: K u = F on a regular grid of 8-node brick elements, with fixed dofs and an optional
//! push-only support. Conjugate gradients, preconditioned by geometric multigrid (exact Galerkin coarse operators kept
//! as one 24 x 24 matrix per coarse cell, Chebyshev smoothing, dense Cholesky on the coarsest grid). No matrix is
//! assembled; every loop over the grid runs on all cores.
//!
//! The physics (which element gets which stiffness) stays in Python: it sends a class number per cell and one element
//! matrix per class. File formats are in `read_problem` and `main`.
mod gcode;
use rayon::prelude::*;
use std::time::Instant;

const OFF: [[usize; 3]; 8] = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];

#[derive(Clone, Copy)]
struct Grid { n: [usize; 3] }
impl Grid {
    fn nn(&self) -> [usize; 3] { [self.n[0] + 1, self.n[1] + 1, self.n[2] + 1] }
    fn nid(&self, i: usize, j: usize, k: usize) -> usize { (i * (self.n[1] + 1) + j) * (self.n[2] + 1) + k }
    fn cid(&self, i: usize, j: usize, k: usize) -> usize { (i * self.n[1] + j) * self.n[2] + k }
    fn ndof(&self) -> usize { 3 * (self.n[0] + 1) * (self.n[1] + 1) * (self.n[2] + 1) }
    fn ncell(&self) -> usize { self.n[0] * self.n[1] * self.n[2] }
}

struct Level {
    g: Grid,
    fac: [usize; 3],      // cells merged per axis to make the next level (1 or 2)
    cell: Vec<i32>,       // per cell: -1 empty, else the index of its matrix
    m64: Vec<f64>,        // level 0: one matrix per class
    m32: Vec<f32>,        // other levels: one matrix per cell
    mask: Vec<f64>,       // level 0: 1 for a free dof, 0 for a held or unused one
    dinv: Vec<f64>,       // inverse of each node's 3 x 3 diagonal block
    links: Vec<Vec<(usize, f64)>>, // closed contact pairs: each adds kpen (g.u) g to A u, g being these (dof, weight) entries
    kpen: f64,
    lmax: f64,
    x: Vec<f64>, b: Vec<f64>, r: Vec<f64>, d: Vec<f64>, t: Vec<f64>,
}

/// y = A u, one cell at a time: gather the cell's 24 values, multiply by its matrix, add the result back. Cells in
/// slab i write to node slabs i and i + 1 only, so the even slabs run in parallel, then the odd ones.
fn apply<T: Copy + Into<f64> + Sync>(g: &Grid, cell: &[i32], m: &[T], u: &[f64], y: &mut [f64]) {
    let nn = g.nn(); let slab = 3 * nn[1] * nn[2];
    y.par_chunks_mut(slab).for_each(|s| s.fill(0.0));
    for phase in 0..2 {
        y[phase * slab..].par_chunks_mut(2 * slab).enumerate().for_each(|(c, ys)| {
            let i = 2 * c + phase;
            if i >= g.n[0] { return; }
            for j in 0..g.n[1] {
                for k in 0..g.n[2] {
                    let ci = cell[g.cid(i, j, k)];
                    if ci < 0 { continue; }
                    let mm = &m[ci as usize * 576..ci as usize * 576 + 576];
                    let mut ue = [0f64; 24]; let mut loc = [0usize; 8];
                    for (mn, q) in OFF.iter().enumerate() {
                        let nb = 3 * g.nid(i + q[0], j + q[1], k + q[2]);
                        ue[3 * mn..3 * mn + 3].copy_from_slice(&u[nb..nb + 3]);
                        loc[mn] = 3 * ((q[0] * nn[1] + j + q[1]) * nn[2] + k + q[2]);
                    }
                    let mut ye = [0f64; 24];
                    for (col, &uc) in mm.chunks_exact(24).zip(ue.iter()) {         // the matrix is symmetric: columns are rows
                        for r in 0..24 { ye[r] += col[r].into() * uc; }
                    }
                    for mn in 0..8 { let o = loc[mn]; ys[o] += ye[3 * mn]; ys[o + 1] += ye[3 * mn + 1]; ys[o + 2] += ye[3 * mn + 2]; }
                }
            }
        });
    }
}

fn diag_blocks<T: Copy + Into<f64> + Sync>(g: &Grid, cell: &[i32], m: &[T]) -> Vec<f64> {
    let nn = g.nn();
    let mut dg = vec![0f64; 3 * g.ndof()];
    dg.par_chunks_mut(9 * nn[1] * nn[2]).enumerate().for_each(|(i, ds)| {
        for j in 0..nn[1] {
            for k in 0..nn[2] {
                let o9 = 9 * (j * nn[2] + k);
                for (ln, o) in OFF.iter().enumerate() {
                    if i < o[0] || j < o[1] || k < o[2] { continue; }
                    let (ci, cj, ck) = (i - o[0], j - o[1], k - o[2]);
                    if ci >= g.n[0] || cj >= g.n[1] || ck >= g.n[2] { continue; }
                    let c = cell[g.cid(ci, cj, ck)];
                    if c < 0 { continue; }
                    let mm = &m[c as usize * 576..c as usize * 576 + 576];
                    for d in 0..3 { for e in 0..3 { ds[o9 + 3 * d + e] += mm[(3 * ln + d) * 24 + 3 * ln + e].into(); } }
                }
            }
        }
    });
    dg
}

/// Invert each 3 x 3 block over its live dofs (mask given, or diagonal above a floor); dead dofs get zero rows.
fn invert_blocks(dg: &mut [f64], mask: Option<&[f64]>) {
    let top = dg.par_chunks(9).map(|b| b[0].max(b[4]).max(b[8])).reduce(|| 0.0, f64::max);
    let floor = 1e-12 * top;
    dg.par_chunks_mut(9).enumerate().for_each(|(n, b)| {
        let mut live = [true; 3];
        for d in 0..3 { live[d] = b[4 * d] > floor && mask.map_or(true, |m| m[3 * n + d] > 0.0); }
        for d in 0..3 { if !live[d] { for e in 0..3 { b[3 * d + e] = 0.0; b[3 * e + d] = 0.0; } b[4 * d] = 1.0; } }
        let a = [b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7], b[8]];
        let det = a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) + a[2] * (a[3] * a[7] - a[4] * a[6]);
        let inv = [a[4] * a[8] - a[5] * a[7], a[2] * a[7] - a[1] * a[8], a[1] * a[5] - a[2] * a[4],
                   a[5] * a[6] - a[3] * a[8], a[0] * a[8] - a[2] * a[6], a[2] * a[3] - a[0] * a[5],
                   a[3] * a[7] - a[4] * a[6], a[1] * a[6] - a[0] * a[7], a[0] * a[4] - a[1] * a[3]];
        for q in 0..9 { b[q] = inv[q] / det; }
        for d in 0..3 { if !live[d] { b[4 * d] = 0.0; } }
    });
}

fn apply_dinv(dinv: &[f64], r: &[f64], z: &mut [f64]) {
    z.par_chunks_mut(3).zip(r.par_chunks(3)).zip(dinv.par_chunks(9)).for_each(|((z, r), b)| {
        for d in 0..3 { z[d] = b[3 * d] * r[0] + b[3 * d + 1] * r[1] + b[3 * d + 2] * r[2]; }
    });
}

impl Level {
    fn apply(&self, u: &[f64], y: &mut [f64]) {
        if self.m32.is_empty() { apply(&self.g, &self.cell, &self.m64, u, y) } else { apply(&self.g, &self.cell, &self.m32, u, y) }
        for g in &self.links { let s: f64 = g.iter().map(|&(q, w)| w * u[q]).sum(); for &(q, w) in g { y[q] += self.kpen * s * w; } }
        if !self.mask.is_empty() { y.par_iter_mut().zip(self.mask.par_iter()).for_each(|(y, m)| *y *= m); }
    }
    fn matrix(&self, c: i32, out: &mut [f64; 576]) {
        let s = c as usize * 576;
        if self.m32.is_empty() { out.copy_from_slice(&self.m64[s..s + 576]) } else { for q in 0..576 { out[q] = self.m32[s + q] as f64; } }
    }
    fn alloc(&mut self) { let n = self.g.ndof(); for v in [&mut self.x, &mut self.b, &mut self.r, &mut self.d, &mut self.t] { *v = vec![0.0; n]; } }
    /// Largest eigenvalue of D^-1 A by power iteration (D = the 3 x 3 node blocks).
    fn estimate_lmax(&mut self) {
        let n = self.g.ndof(); let mut v = vec![0f64; n]; let mut s: u64 = 12345;
        for q in v.iter_mut() { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); *q = ((s >> 33) as f64) / (1u64 << 31) as f64 - 0.5; }
        if !self.mask.is_empty() { for (q, m) in v.iter_mut().zip(&self.mask) { *q *= m; } }
        let (mut w, mut z) = (vec![0f64; n], vec![0f64; n]); let mut lam = 1.0;
        for _ in 0..12 {
            self.apply(&v, &mut w); apply_dinv(&self.dinv, &w, &mut z);
            lam = dot(&z, &z).sqrt() / dot(&v, &v).sqrt().max(1e-300);
            let nz = dot(&z, &z).sqrt().max(1e-300); v.par_iter_mut().zip(z.par_iter()).for_each(|(v, z)| *v = z / nz);
        }
        self.lmax = 1.1 * lam;
    }
    /// Chebyshev smoothing of A x = b with D^-1. `from_zero`: x starts at 0. `want_r`: leave r = b - A x up to date.
    fn smooth(&mut self, from_zero: bool, want_r: bool, degree: usize, ratio: f64) {
        let (hi, lo) = (self.lmax, self.lmax / ratio); let (theta, delta) = (0.5 * (hi + lo), 0.5 * (hi - lo));
        let sigma = theta / delta; let mut rho = 1.0 / sigma;
        let mut t = std::mem::take(&mut self.t); let mut r = std::mem::take(&mut self.r); let mut d = std::mem::take(&mut self.d); let mut x = std::mem::take(&mut self.x);
        if from_zero { x.par_iter_mut().for_each(|v| *v = 0.0); r.copy_from_slice(&self.b); }
        else { self.apply(&x, &mut t); r.par_iter_mut().zip(self.b.par_iter()).zip(t.par_iter()).for_each(|((r, b), t)| *r = b - t); }
        apply_dinv(&self.dinv, &r, &mut d); d.par_iter_mut().for_each(|v| *v /= theta);
        for it in 0..degree {
            x.par_iter_mut().zip(d.par_iter()).for_each(|(x, d)| *x += d);
            let last = it + 1 == degree;
            if last && !want_r { break; }
            self.apply(&d, &mut t); r.par_iter_mut().zip(t.par_iter()).for_each(|(r, t)| *r -= t);
            if last { break; }
            apply_dinv(&self.dinv, &r, &mut t);
            let rn = 1.0 / (2.0 * sigma - rho); let (c1, c2) = (rn * rho, 2.0 * rn / delta);
            d.par_iter_mut().zip(t.par_iter()).for_each(|(d, z)| *d = c1 * *d + c2 * z); rho = rn;
        }
        self.t = t; self.r = r; self.d = d; self.x = x;
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 { a.par_iter().zip(b.par_iter()).map(|(a, b)| a * b).sum() }

/// Trilinear weights from a coarse cell's 8 nodes to the 8 nodes of the child at offset `a` (in fine cells).
fn child_weights(a: [usize; 3], fac: [usize; 3]) -> [[f64; 8]; 8] {
    let mut w = [[0f64; 8]; 8];
    for (m, om) in OFF.iter().enumerate() {
        for (n, on) in OFF.iter().enumerate() {
            let mut v = 1.0;
            for d in 0..3 { let p = (a[d] + om[d]) as f64 / fac[d] as f64; v *= if on[d] == 1 { p } else { 1.0 - p }; }
            w[m][n] = v;
        }
    }
    w
}

/// out += (W x I3)^T A (W x I3)
fn project(a: &[f64; 576], w: &[[f64; 8]; 8], out: &mut [f64; 576]) {
    let mut b = [0f64; 576];
    for row in 0..24 {
        for m2 in 0..8 { for n2 in 0..8 { let wv = w[m2][n2]; if wv == 0.0 { continue; }
            for e in 0..3 { b[row * 24 + 3 * n2 + e] += a[row * 24 + 3 * m2 + e] * wv; } } }
    }
    for m in 0..8 { for n in 0..8 { let wv = w[m][n]; if wv == 0.0 { continue; }
        for d in 0..3 { let (src, dst) = ((3 * m + d) * 24, (3 * n + d) * 24); for c in 0..24 { out[dst + c] += wv * b[src + c]; } } } }
}

/// The next-coarser level: each coarse cell's matrix is the Galerkin sum over its children.
fn coarsen(f: &Level) -> Level {
    let fac = f.fac; let g = Grid { n: [f.g.n[0] / fac[0], f.g.n[1] / fac[1], f.g.n[2] / fac[2]] };
    let mut kids: Vec<([usize; 3], [[f64; 8]; 8])> = Vec::new();
    for a0 in 0..fac[0] { for a1 in 0..fac[1] { for a2 in 0..fac[2] { kids.push(([a0, a1, a2], child_weights([a0, a1, a2], fac))); } } }
    let mut cell = vec![-1i32; g.ncell()]; let mut live: Vec<[usize; 3]> = Vec::new();
    for i in 0..g.n[0] { for j in 0..g.n[1] { for k in 0..g.n[2] {
        if kids.iter().any(|(a, _)| f.cell[f.g.cid(fac[0] * i + a[0], fac[1] * j + a[1], fac[2] * k + a[2])] >= 0) { cell[g.cid(i, j, k)] = live.len() as i32; live.push([i, j, k]); }
    } } }
    // level 0 shortcut: a child with no held dof contributes a matrix that depends only on its class and position
    let table: Vec<[f64; 576]> = if f.m32.is_empty() {
        let nc = f.m64.len() / 576; let mut t = vec![[0f64; 576]; nc * kids.len()];
        for c in 0..nc { let mut a = [0f64; 576]; a.copy_from_slice(&f.m64[c * 576..c * 576 + 576]); for (q, (_, w)) in kids.iter().enumerate() { project(&a, w, &mut t[c * kids.len() + q]); } }
        t
    } else { Vec::new() };
    let mut m32 = vec![0f32; live.len() * 576];
    m32.par_chunks_mut(576).zip(live.par_iter()).for_each(|(out, c)| {
        let mut acc = [0f64; 576]; let mut a = [0f64; 576];
        for (q, (o, w)) in kids.iter().enumerate() {
            let (i, j, k) = (fac[0] * c[0] + o[0], fac[1] * c[1] + o[1], fac[2] * c[2] + o[2]);
            let fc = f.cell[f.g.cid(i, j, k)]; if fc < 0 { continue; }
            if !f.mask.is_empty() {
                let mut held = [false; 24]; let mut any = false;
                for (mn, p) in OFF.iter().enumerate() { let nb = 3 * f.g.nid(i + p[0], j + p[1], k + p[2]); for d in 0..3 { if f.mask[nb + d] == 0.0 { held[3 * mn + d] = true; any = true; } } }
                if !any { let t = &table[fc as usize * kids.len() + q]; for x in 0..576 { acc[x] += t[x]; } continue; }
                f.matrix(fc, &mut a);
                for r in 0..24 { for s in 0..24 { if held[r] || held[s] { a[r * 24 + s] = 0.0; } } }
            } else { f.matrix(fc, &mut a); }
            project(&a, w, &mut acc);
        }
        for x in 0..576 { out[x] = acc[x] as f32; }
    });
    // a contact link on the fine grid becomes P^T g here: each fine node hands its weight to the coarse nodes it interpolates from
    let fnn = f.g.nn();
    let links: Vec<Vec<(usize, f64)>> = f.links.iter().map(|gl| { let mut out: Vec<(usize, f64)> = Vec::new();
        for &(q, w) in gl { let (node, d) = (q / 3, q % 3); let (i, j, k) = (node / (fnn[1] * fnn[2]), (node / fnn[2]) % fnn[1], node % fnn[2]);
            let (ia, iw, ic) = axis_up(i, fac[0]); let (ja, jw, jc) = axis_up(j, fac[1]); let (ka, kw, kc) = axis_up(k, fac[2]);
            for a in 0..ic { for b in 0..jc { for c in 0..kc { let cq = 3 * g.nid(ia[a], ja[b], ka[c]) + d; let cw = w * iw[a] * jw[b] * kw[c];
                match out.iter_mut().find(|e| e.0 == cq) { Some(e) => e.1 += cw, None => out.push((cq, cw)) } } } } }
        out }).collect();
    let mut dinv = diag_blocks(&g, &cell, &m32);
    for gl in &links { for &(q, w) in gl { dinv[9 * (q / 3) + 4 * (q % 3)] += f.kpen * w * w; } }
    invert_blocks(&mut dinv, None);
    let mut l = Level { g, fac: [1; 3], cell, m64: Vec::new(), m32, mask: Vec::new(), dinv, links, kpen: f.kpen, lmax: 0.0, x: Vec::new(), b: Vec::new(), r: Vec::new(), d: Vec::new(), t: Vec::new() };
    l.alloc(); l
}

fn axis_up(i: usize, fac: usize) -> ([usize; 2], [f64; 2], usize) {
    if fac == 1 { ([i, 0], [1.0, 0.0], 1) } else if i % 2 == 0 { ([i / 2, 0], [1.0, 0.0], 1) } else { ([(i - 1) / 2, (i + 1) / 2], [0.5, 0.5], 2) }
}

/// xf += P xc
fn prolong_add(gf: &Grid, gc: &Grid, fac: [usize; 3], xc: &[f64], xf: &mut [f64]) {
    let nn = gf.nn();
    xf.par_chunks_mut(3 * nn[1] * nn[2]).enumerate().for_each(|(i, xs)| {
        let (ia, iw, ic) = axis_up(i, fac[0]);
        for j in 0..nn[1] { let (ja, jw, jc) = axis_up(j, fac[1]);
            for k in 0..nn[2] { let (ka, kw, kc) = axis_up(k, fac[2]); let o = 3 * (j * nn[2] + k);
                for a in 0..ic { for b in 0..jc { for c in 0..kc {
                    let w = iw[a] * jw[b] * kw[c]; let s = 3 * gc.nid(ia[a], ja[b], ka[c]);
                    xs[o] += w * xc[s]; xs[o + 1] += w * xc[s + 1]; xs[o + 2] += w * xc[s + 2];
                } } }
            } }
    });
}

fn axis_down(i: usize, fac: usize, nfine: usize) -> ([usize; 3], [f64; 3], usize) {
    if fac == 1 { return ([i, 0, 0], [1.0, 0.0, 0.0], 1); }
    let mut ids = [2 * i, 0, 0]; let mut w = [1.0, 0.0, 0.0]; let mut c = 1;
    if i > 0 { ids[c] = 2 * i - 1; w[c] = 0.5; c += 1; }
    if 2 * i + 1 < nfine { ids[c] = 2 * i + 1; w[c] = 0.5; c += 1; }
    (ids, w, c)
}

/// rc = P^T rf
fn restrict(gf: &Grid, gc: &Grid, fac: [usize; 3], rf: &[f64], rc: &mut [f64]) {
    let (nn, nf) = (gc.nn(), gf.nn());
    rc.par_chunks_mut(3 * nn[1] * nn[2]).enumerate().for_each(|(i, rs)| {
        let (ia, iw, ic) = axis_down(i, fac[0], nf[0]);
        for j in 0..nn[1] { let (ja, jw, jc) = axis_down(j, fac[1], nf[1]);
            for k in 0..nn[2] { let (ka, kw, kc) = axis_down(k, fac[2], nf[2]); let mut acc = [0f64; 3];
                for a in 0..ic { for b in 0..jc { for c in 0..kc {
                    let w = iw[a] * jw[b] * kw[c]; let s = 3 * gf.nid(ia[a], ja[b], ka[c]);
                    acc[0] += w * rf[s]; acc[1] += w * rf[s + 1]; acc[2] += w * rf[s + 2];
                } } }
                let o = 3 * (j * nn[2] + k); rs[o] = acc[0]; rs[o + 1] = acc[1]; rs[o + 2] = acc[2];
            } }
    });
}

/// Coarsest grid: dense Cholesky over the live dofs.
struct Dense { idx: Vec<usize>, l: Vec<f64> }
impl Dense {
    fn new(lv: &Level) -> Dense {
        let n = lv.g.ndof(); let mut k = vec![0f64; n * n]; let mut a = [0f64; 576]; let g = &lv.g;
        for i in 0..g.n[0] { for j in 0..g.n[1] { for kk in 0..g.n[2] {
            let c = lv.cell[g.cid(i, j, kk)]; if c < 0 { continue; } lv.matrix(c, &mut a);
            let dofs: Vec<usize> = OFF.iter().flat_map(|o| { let nb = 3 * g.nid(i + o[0], j + o[1], kk + o[2]); [nb, nb + 1, nb + 2] }).collect();
            for r in 0..24 { for s in 0..24 { k[dofs[r] * n + dofs[s]] += a[r * 24 + s]; } }
        } } }
        for gl in &lv.links { for &(q, w) in gl { for &(q2, w2) in gl { k[q * n + q2] += lv.kpen * w * w2; } } }
        let top = (0..n).map(|i| k[i * n + i]).fold(0.0, f64::max);
        let idx: Vec<usize> = (0..n).filter(|&i| k[i * n + i] > 1e-12 * top && (lv.mask.is_empty() || lv.mask[i] > 0.0)).collect(); let m = idx.len();   // held dofs (the finest grid, when it is the only one) stay out
        let mut l = vec![0f64; m * m];
        for r in 0..m { for s in 0..=r { l[r * m + s] = k[idx[r] * n + idx[s]]; } l[r * m + r] = l[r * m + r] * (1.0 + 1e-8) + 1e-10 * top; }
        for j in 0..m {
            let mut d = l[j * m + j]; for p in 0..j { d -= l[j * m + p] * l[j * m + p]; }
            let d = d.max(1e-30).sqrt(); l[j * m + j] = d;
            let (head, tail) = l.split_at_mut((j + 1) * m); let rowj = &head[j * m..j * m + j];
            tail.par_chunks_mut(m).for_each(|row| { let mut v = row[j]; for p in 0..j { v -= row[p] * rowj[p]; } row[j] = v / d; });
        }
        Dense { idx, l }
    }
    fn solve(&self, b: &[f64], x: &mut [f64]) {
        let m = self.idx.len(); let mut y = vec![0f64; m];
        for r in 0..m { let mut v = b[self.idx[r]]; for p in 0..r { v -= self.l[r * m + p] * y[p]; } y[r] = v / self.l[r * m + r]; }
        for r in (0..m).rev() { let mut v = y[r]; for p in r + 1..m { v -= self.l[p * m + r] * y[p]; } y[r] = v / self.l[r * m + r]; }
        x.iter_mut().for_each(|v| *v = 0.0); for r in 0..m { x[self.idx[r]] = y[r]; }
    }
}

struct Opts { degree: usize, ratio: f64 }

/// One V-cycle: levels[0].b in, levels[0].x out.
fn vcycle(levels: &mut [Level], coarse: &Dense, o: &Opts) {
    if levels.len() == 1 {                                                           // a grid too small to coarsen: the dense solve is the whole cycle
        let l = &mut levels[0]; let mut x = std::mem::take(&mut l.x); coarse.solve(&l.b, &mut x);
        if !l.mask.is_empty() { x.par_iter_mut().zip(l.mask.par_iter()).for_each(|(x, m)| *x *= m); }
        l.x = x; return; }
    let (head, tail) = levels.split_at_mut(1); let f = &mut head[0];
    f.smooth(true, true, o.degree, o.ratio);
    restrict(&f.g, &tail[0].g, f.fac, &f.r, &mut tail[0].b);
    vcycle(tail, coarse, o);
    prolong_add(&f.g, &tail[0].g, f.fac, &tail[0].x, &mut f.x);
    if !f.mask.is_empty() { f.x.par_iter_mut().zip(f.mask.par_iter()).for_each(|(x, m)| *x *= m); }
    f.smooth(false, false, o.degree, o.ratio);
}

/// The problem-file tag this build reads. `layerwise-core --version` prints it, so the Python side can tell an old build.
const FORMAT: &str = "LWS5";
struct Problem { hold_all: bool, n: [usize; 3], nclass: usize, tol: f64, sign: f64, h: f64, penalty: f64, tangent: f64, maxit: usize, threads: usize, mode: usize, nmodes: usize, max_levels: usize,
    class: Vec<u8>, ke: Vec<f64>, dmat: Vec<f64>, fixed: Vec<u8>, f: Vec<f64>, cand: Vec<usize>, cand_sign: Vec<f64>, pairs: Vec<(usize, usize, f64)>, x0: Vec<f64>, ubar: Vec<f64>, spring: Vec<f64>, mass: Vec<f64> }

/// File: "LWS4", then u32 nx ny nz nclass ncand maxit threads extras npair mode nmodes max_levels (0 = no limit), f64 tol sign (unused since LWS4) h penalty tangent, then
/// class u8[cells], ke f64[nclass x 576], D f64[nclass x 36], fixed u8[dofs], F f64[dofs], cand u64[ncand],
/// pairs (u64 a, u64 b, f64 gap)[npair], then one f64[dofs] for each of these bits set in `extras`: 1 x0 (starting guess), 2 ubar (the value
/// each fixed dof is held at, in place of 0), 4 spring (stiffness to ground on that dof), 8 mass (lumped, for the
/// natural frequencies). Little-endian; cells and nodes in C order (last axis
/// fastest); dof = 3 x node + direction; class 0 = empty. A pair says dof a may not pass dof b: u[a] - u[b] <= gap.
/// `penalty` is the pair spring stiffness; multipliers (augmented Lagrangian) remove the overlap it leaves. `tangent` x
/// penalty ties a closed, touching pair sideways: 1 = no slip, a small value = nearly frictionless but enough to stop a
/// loose part drifting. mode bit 0: also find the lowest buckling factors (nmodes of them). mode >> 8: how many natural
/// frequencies to find (needs mass).
fn read_problem(path: &str) -> Problem {
    let d = std::fs::read(path).expect("cannot read problem file"); assert!(&d[0..4] == FORMAT.as_bytes(), "not a layerwise problem file ({}): rebuild the core or update the Python package", FORMAT);
    let u = |o: usize| u32::from_le_bytes(d[o..o + 4].try_into().unwrap()) as usize; let fl = |o: usize| f64::from_le_bytes(d[o..o + 8].try_into().unwrap());
    let u8s = |o: usize| u64::from_le_bytes(d[o..o + 8].try_into().unwrap()) as usize;
    let (n, nclass, ncand, maxit, threads, extras, npair, mode, nmodes, max_levels) = ([u(4), u(8), u(12)], u(16), u(20), u(24), u(28), u(32), u(36), u(40), u(44), u(48));
    let (tol, sign, h, penalty, tangent) = (fl(52), fl(60), fl(68), fl(76), fl(84));
    let cells = n[0] * n[1] * n[2]; let dofs = 3 * (n[0] + 1) * (n[1] + 1) * (n[2] + 1); let mut o = 92;
    let class = d[o..o + cells].to_vec(); o += cells;
    let f64s = |o: usize, c: usize| -> Vec<f64> { d[o..o + 8 * c].chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect() };
    let ke = f64s(o, nclass * 576); o += 8 * nclass * 576;
    let dmat = f64s(o, nclass * 36); o += 8 * nclass * 36;
    let fixed = d[o..o + dofs].to_vec(); o += dofs;
    let f = f64s(o, dofs); o += 8 * dofs;
    let cand: Vec<usize> = (0..ncand).map(|i| u8s(o + 8 * i)).collect(); o += 8 * ncand;
    let cand_sign = f64s(o, ncand); o += 8 * ncand;                                  // which way each push-only dof is pushed: several planes, each with its own direction
    let pairs: Vec<(usize, usize, f64)> = (0..npair).map(|i| (u8s(o + 24 * i), u8s(o + 24 * i + 8), fl(o + 24 * i + 16))).collect(); o += 24 * npair;
    let mut extra = |bit: usize| if extras & bit != 0 { o += 8 * dofs; f64s(o - 8 * dofs, dofs) } else { Vec::new() };
    let (x0, ubar, spring, mass) = (extra(1), extra(2), extra(4), extra(8));
    Problem { hold_all: extras & 16 != 0, n, nclass, tol, sign, h, penalty, tangent, maxit, threads, mode, nmodes, max_levels, class, ke, dmat, fixed, f, cand, cand_sign, pairs, x0, ubar, spring, mass }
}

/// Geometric stiffness of every cell from the stresses of displacement u, at the eight integration points: an 8 x 8
/// matrix per cell, the same for each displacement direction.
fn geometric_cells(g: &Grid, cell: &[i32], dmat: &[f64], h: f64, u: &[f64]) -> Vec<f64> {
    let gp = 1.0 / 3f64.sqrt(); let mut dn = [[[0f64; 3]; 8]; 8];
    for (q, o) in OFF.iter().enumerate() { let pt = [(2.0 * o[0] as f64 - 1.0) * gp, (2.0 * o[1] as f64 - 1.0) * gp, (2.0 * o[2] as f64 - 1.0) * gp];
        for (i, oi) in OFF.iter().enumerate() { let xi = [2.0 * oi[0] as f64 - 1.0, 2.0 * oi[1] as f64 - 1.0, 2.0 * oi[2] as f64 - 1.0];
            for d in 0..3 { let mut v = xi[d]; for k in 0..3 { if k != d { v *= 1.0 + xi[k] * pt[k]; } } dn[q][i][d] = v / 8.0 * 2.0 / h; } } }
    let w = (h / 2.0).powi(3); let mut kg = vec![0f64; 64 * g.ncell()];
    kg.par_chunks_mut(64 * g.n[1] * g.n[2]).enumerate().for_each(|(i, ks)| {
        for j in 0..g.n[1] { for k in 0..g.n[2] {
            let c = cell[g.cid(i, j, k)]; if c < 0 { continue; }
            let dm = &dmat[c as usize * 36..c as usize * 36 + 36]; let mut ue = [[0f64; 3]; 8];
            for (mn, q) in OFF.iter().enumerate() { let nb = 3 * g.nid(i + q[0], j + q[1], k + q[2]); ue[mn] = [u[nb], u[nb + 1], u[nb + 2]]; }
            let out = &mut ks[64 * (j * g.n[2] + k)..64 * (j * g.n[2] + k) + 64];
            for q in 0..8 {
                let mut e = [0f64; 6];
                for i2 in 0..8 { let (dx, dy, dz) = (dn[q][i2][0], dn[q][i2][1], dn[q][i2][2]); let v = ue[i2];
                    e[0] += dx * v[0]; e[1] += dy * v[1]; e[2] += dz * v[2]; e[3] += dy * v[0] + dx * v[1]; e[4] += dz * v[1] + dy * v[2]; e[5] += dz * v[0] + dx * v[2]; }
                let mut sg = [0f64; 6]; for r in 0..6 { for c2 in 0..6 { sg[r] += dm[r * 6 + c2] * e[c2]; } }
                let sm = [[sg[0], sg[3], sg[5]], [sg[3], sg[1], sg[4]], [sg[5], sg[4], sg[2]]];
                for a in 0..8 { let mut sa = [0f64; 3]; for r in 0..3 { for c2 in 0..3 { sa[r] += sm[r][c2] * dn[q][a][c2]; } }
                    for b in 0..8 { out[a * 8 + b] += w * (sa[0] * dn[q][b][0] + sa[1] * dn[q][b][1] + sa[2] * dn[q][b][2]); } }
            }
        } }
    });
    kg
}

/// y = -Kg u (same slab scheme as `apply`).
fn apply_minus_kg(g: &Grid, cell: &[i32], kg: &[f64], u: &[f64], y: &mut [f64]) {
    let nn = g.nn(); let slab = 3 * nn[1] * nn[2];
    y.par_chunks_mut(slab).for_each(|s| s.fill(0.0));
    for phase in 0..2 {
        y[phase * slab..].par_chunks_mut(2 * slab).enumerate().for_each(|(c, ys)| {
            let i = 2 * c + phase; if i >= g.n[0] { return; }
            for j in 0..g.n[1] { for k in 0..g.n[2] {
                let ci = g.cid(i, j, k); if cell[ci] < 0 { continue; }
                let m = &kg[64 * ci..64 * ci + 64]; let mut ue = [[0f64; 3]; 8]; let mut loc = [0usize; 8];
                for (mn, q) in OFF.iter().enumerate() { let nb = 3 * g.nid(i + q[0], j + q[1], k + q[2]); ue[mn] = [u[nb], u[nb + 1], u[nb + 2]]; loc[mn] = 3 * ((q[0] * nn[1] + j + q[1]) * nn[2] + k + q[2]); }
                for a in 0..8 { let mut v = [0f64; 3]; for b in 0..8 { let w = m[a * 8 + b]; v[0] += w * ue[b][0]; v[1] += w * ue[b][1]; v[2] += w * ue[b][2]; }
                    let o = loc[a]; ys[o] -= v[0]; ys[o + 1] -= v[1]; ys[o + 2] -= v[2]; }
            } }
        });
    }
}

/// Eigenvalues (descending) and vectors (columns) of a small symmetric matrix, by Jacobi rotations.
fn jacobi(a: &mut Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0f64; n * n]; for i in 0..n { v[i * n + i] = 1.0; }
    for _ in 0..60 {
        let mut off = 0.0; for i in 0..n { for j in 0..i { off += a[i * n + j] * a[i * n + j]; } }
        if off < 1e-28 { break; }
        for p in 0..n { for q in p + 1..n {
            if a[p * n + q].abs() < 1e-300 { continue; }
            let th = (a[q * n + q] - a[p * n + p]) / (2.0 * a[p * n + q]); let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt()); let t = if th == 0.0 { 1.0 } else { t };
            let c = 1.0 / (t * t + 1.0).sqrt(); let sn = t * c;
            for k in 0..n { let (x, y) = (a[k * n + p], a[k * n + q]); a[k * n + p] = c * x - sn * y; a[k * n + q] = sn * x + c * y; }
            for k in 0..n { let (x, y) = (a[p * n + k], a[q * n + k]); a[p * n + k] = c * x - sn * y; a[q * n + k] = sn * x + c * y; }
            for k in 0..n { let (x, y) = (v[k * n + p], v[k * n + q]); v[k * n + p] = c * x - sn * y; v[k * n + q] = sn * x + c * y; }
        } }
    }
    let mut order: Vec<usize> = (0..n).collect(); order.sort_by(|&i, &j| a[j * n + j].partial_cmp(&a[i * n + i]).unwrap());
    let vals = order.iter().map(|&i| a[i * n + i]).collect(); let mut vecs = vec![0f64; n * n];
    for (c, &i) in order.iter().enumerate() { for k in 0..n { vecs[k * n + c] = v[k * n + i]; } }
    (vals, vecs)
}

/// The m largest mu with A x = mu K x (K = the level-0 operator, A given), by LOBPCG with one multigrid cycle as the
/// preconditioner. For buckling A = -Kg and the load factor is 1 / mu; for natural frequencies A = the mass and
/// mu = 1 / omega^2. Stops when the first `check` pairs have converged.
fn lobpcg(levels: &mut Vec<Level>, coarse: &Dense, o: &Opts, a_apply: &dyn Fn(&[f64], &mut [f64]), start: &[f64], m: usize, check: usize, maxit: usize, tol: f64) -> (Vec<f64>, Vec<Vec<f64>>, usize) {
    let nd = levels[0].g.ndof(); let mask = levels[0].mask.clone(); let mut seed: u64 = 987654321;
    let mut x: Vec<Vec<f64>> = Vec::new();
    for i in 0..m {
        let mut v = vec![0f64; nd];
        if i == 0 && dot(start, start) > 0.0 { v.copy_from_slice(start); }
        else { for q in v.iter_mut() { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); *q = ((seed >> 33) as f64) / (1u64 << 31) as f64 - 0.5; }
            v.iter_mut().zip(&mask).for_each(|(v, m)| *v *= m); levels[0].b.copy_from_slice(&v); vcycle(levels, coarse, o); v.copy_from_slice(&levels[0].x); }
        v.iter_mut().zip(&mask).for_each(|(v, m)| *v *= m); x.push(v);
    }
    let images = |levels: &Vec<Level>, v: &Vec<f64>| -> (Vec<f64>, Vec<f64>) { let mut kv = vec![0f64; nd]; let mut av = vec![0f64; nd]; levels[0].apply(v, &mut kv); a_apply(v, &mut av); av.par_iter_mut().zip(mask.par_iter()).for_each(|(a, m)| *a *= m); (kv, av) };
    let mut kx = Vec::new(); let mut ax = Vec::new(); for v in &x { let (k, a) = images(levels, v); kx.push(k); ax.push(a); }
    let (mut p, mut kp, mut ap): (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new(), Vec::new());
    let (mut w, mut kw, mut aw): (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new(), Vec::new());
    let mut mu = vec![0f64; m]; let mut its = 0; let mut last = vec![0f64; check]; let mut steady = 0;
    for it in 0..=maxit {
        // Rayleigh-Ritz on the span of x, w, p
        let mut drop_p = false; let mut done = false;
        loop {
            let mut s: Vec<&Vec<f64>> = x.iter().chain(w.iter()).collect(); let mut ks: Vec<&Vec<f64>> = kx.iter().chain(kw.iter()).collect(); let mut as_: Vec<&Vec<f64>> = ax.iter().chain(aw.iter()).collect();
            if !drop_p { s.extend(p.iter()); ks.extend(kp.iter()); as_.extend(ap.iter()); }
            let n = s.len(); let mut gk = vec![0f64; n * n]; let mut ga = vec![0f64; n * n];
            for i in 0..n { for j in 0..=i { let a = dot(s[i], ks[j]); let b = dot(s[i], as_[j]); gk[i * n + j] = a; gk[j * n + i] = a; ga[i * n + j] = b; ga[j * n + i] = b; } }
            let sc: Vec<f64> = (0..n).map(|i| 1.0 / gk[i * n + i].max(1e-300).sqrt()).collect();
            for i in 0..n { for j in 0..n { gk[i * n + j] *= sc[i] * sc[j]; ga[i * n + j] *= sc[i] * sc[j]; } }
            let mut l = vec![0f64; n * n]; let mut ok = true;
            for j in 0..n { let mut d = gk[j * n + j]; for q in 0..j { d -= l[j * n + q] * l[j * n + q]; }
                if d < 1e-10 { ok = false; break; } let d = d.sqrt(); l[j * n + j] = d;
                for i in j + 1..n { let mut v = gk[i * n + j]; for q in 0..j { v -= l[i * n + q] * l[j * n + q]; } l[i * n + j] = v / d; } }
            if !ok { if !drop_p && !p.is_empty() { drop_p = true; continue; } done = true; break; }
            // c = L^-1 ga L^-T
            let mut c = ga.clone();
            for col in 0..n { for i in 0..n { let mut v = c[i * n + col]; for q in 0..i { v -= l[i * n + q] * c[q * n + col]; } c[i * n + col] = v / l[i * n + i]; } }
            for row in 0..n { for i in 0..n { let mut v = c[row * n + i]; for q in 0..i { v -= l[i * n + q] * c[row * n + q]; } c[row * n + i] = v / l[i * n + i]; } }
            let (vals, vecs) = jacobi(&mut c, n);
            // y = scale * L^-T v, for the top m
            let mut y = vec![0f64; n * m];
            for col in 0..m { let mut z: Vec<f64> = (0..n).map(|i| vecs[i * n + col]).collect();
                for i in (0..n).rev() { let mut v = z[i]; for q in i + 1..n { v -= l[q * n + i] * z[q]; } z[i] = v / l[i * n + i]; }
                for i in 0..n { y[i * m + col] = z[i] * sc[i]; } }
            let combine = |set: &Vec<&Vec<f64>>, from: usize| -> Vec<Vec<f64>> { (0..m).map(|col| { let mut v = vec![0f64; nd];
                for (i, sv) in set.iter().enumerate().skip(from) { let cf = y[i * m + col]; if cf != 0.0 { v.par_iter_mut().zip(sv.par_iter()).for_each(|(v, s)| *v += cf * s); } } v }).collect() };
            let (nx, nkx, nax) = (combine(&s, 0), combine(&ks, 0), combine(&as_, 0));
            let (np, nkp, nap) = if n > m { (combine(&s, m), combine(&ks, m), combine(&as_, m)) } else { (Vec::new(), Vec::new(), Vec::new()) };
            x = nx; kx = nkx; ax = nax; p = np; kp = nkp; ap = nap; mu = vals[..m].to_vec(); break;
        }
        its = it; if done || it == maxit { break; }
        // residuals, preconditioned
        w.clear(); kw.clear(); aw.clear(); let mut res0 = 0f64;
        for i in 0..m {
            let r: Vec<f64> = ax[i].par_iter().zip(kx[i].par_iter()).map(|(a, k)| a - mu[i] * k).collect();
            let rn = dot(&r, &r).sqrt() / (mu[i].abs() * dot(&kx[i], &kx[i]).sqrt() + 1e-300); if i < check { res0 = res0.max(rn); }
            levels[0].b.copy_from_slice(&r); vcycle(levels, coarse, o); let mut wv = levels[0].x.clone(); wv.par_iter_mut().zip(mask.par_iter()).for_each(|(w, m)| *w *= m);
            let (k, a) = images(levels, &wv); w.push(wv); kw.push(k); aw.push(a);
        }
        if (0..check).all(|i| (mu[i] - last[i]).abs() <= 1e-9 * mu[i].abs()) { steady += 1; } else { steady = 0; } last.copy_from_slice(&mu[..check]);
        if res0 < tol || steady >= 3 { break; }
    }
    (mu, x, its)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() == 2 && args[1] == "--version" { println!("{}", FORMAT); return; }
    if (args.len() == 5 || args.len() == 6) && args[1] == "gcode" { gcode::run(&args[2], args[3].parse().expect("grid size in mm"), &args[4], args.get(5).map(|s| s.parse().expect("grid shift in cells")).unwrap_or(0.0)); return; }
    if args.len() < 3 { eprintln!("usage: layerwise-core problem.bin solution.bin\n       layerwise-core gcode file.gcode grid_mm out.bin [shift_in_cells]"); std::process::exit(2); }
    let p = read_problem(&args[1]); let t0 = Instant::now();
    if p.threads > 0 { rayon::ThreadPoolBuilder::new().num_threads(p.threads).build_global().unwrap(); }
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let opts = Opts { degree: env("LAYERWISE_SMOOTH", 2.0) as usize, ratio: env("LAYERWISE_RATIO", 8.0) };

    // coarsening plan: halve every axis that still has two or more cells, until the coarsest grid is small
    let mut dims = vec![p.n]; let mut facs: Vec<[usize; 3]> = Vec::new();
    loop {
        let c = *dims.last().unwrap(); let nd = 3 * (c[0] + 1) * (c[1] + 1) * (c[2] + 1);
        if nd <= env("LAYERWISE_COARSE", 1500.0) as usize || c.iter().all(|&v| v < 2) || (p.max_levels > 0 && dims.len() >= p.max_levels) { break; }
        let fac = [if c[0] >= 2 { 2 } else { 1 }, if c[1] >= 2 { 2 } else { 1 }, if c[2] >= 2 { 2 } else { 1 }];
        dims.push([(c[0] + fac[0] - 1) / fac[0], (c[1] + fac[1] - 1) / fac[1], (c[2] + fac[2] - 1) / fac[2]]); facs.push(fac);
    }
    let mut n = *dims.last().unwrap(); for fac in facs.iter().rev() { for d in 0..3 { n[d] *= fac[d]; } }   // padded finest grid
    let g0 = Grid { n }; let gin = Grid { n: p.n }; let nd = g0.ndof();
    let mut cell = vec![-1i32; g0.ncell()];
    for i in 0..p.n[0] { for j in 0..p.n[1] { for k in 0..p.n[2] { cell[g0.cid(i, j, k)] = p.class[gin.cid(i, j, k)] as i32 - 1; } } }
    assert!(cell.iter().all(|&c| (c as i64) < p.nclass as i64), "class number above nclass");
    let spread = |src: &dyn Fn(usize) -> f64| -> Vec<f64> { let mut v = vec![0f64; nd];
        for i in 0..=p.n[0] { for j in 0..=p.n[1] { for k in 0..=p.n[2] { for d in 0..3 { v[3 * g0.nid(i, j, k) + d] = src(3 * gin.nid(i, j, k) + d); } } } } v };
    let f = spread(&|q| p.f[q]); let fixed = spread(&|q| p.fixed[q] as f64); let mut u = if p.x0.is_empty() { vec![0f64; nd] } else { spread(&|q| p.x0[q]) };
    let remap = |q: usize| -> usize { let (nn1, nn2) = (p.n[1] + 1, p.n[2] + 1); let node = q / 3; 3 * g0.nid(node / (nn1 * nn2), (node / nn2) % nn1, node % nn2) + q % 3 };
    let cand: Vec<usize> = p.cand.iter().map(|&q| remap(q)).collect();
    let dg0 = diag_blocks(&g0, &cell, &p.ke);
    let used: Vec<f64> = (0..nd).map(|q| if dg0[9 * (q / 3) + 4 * (q % 3)] > 0.0 { 1.0 } else { 0.0 }).collect();

    // fixed dofs held at ubar instead of 0: solve for the rest with f - K ubar, then put ubar back
    let ubar = if p.ubar.is_empty() { vec![0f64; nd] } else { spread(&|q| p.ubar[q] * p.fixed[q] as f64) };
    let mut f_free = f.clone();
    if !p.ubar.is_empty() { let mut t = vec![0f64; nd]; apply(&g0, &cell, &p.ke, &ubar, &mut t); f_free.par_iter_mut().zip(t.par_iter()).for_each(|(f, t)| *f -= t); }
    let springs: Vec<(usize, f64)> = p.spring.iter().enumerate().filter(|(_, &k)| k > 0.0).map(|(q, &k)| (remap(q), (k / p.penalty).sqrt())).collect();   // a spring to ground is a one-ended link
    let pairs: Vec<(usize, usize, f64)> = p.pairs.iter().map(|&(a, b, gap)| (remap(a), remap(b), gap)).collect();
    let mut closed: Vec<bool> = pairs.iter().map(|q| q.2 <= 1e-9).collect();        // touching pairs start closed
    let mut lam = vec![0f64; pairs.len()];                                           // contact force carried by each pair's multiplier

    let mut act = vec![false; nd];
    if p.hold_all { for &q in &cand { if fixed[q] == 0.0 && used[q] > 0.0 { act[q] = true; } } }      // extras bit 16: nothing else holds the part along the push-only axis, so start in contact everywhere
    let mut lmax: Vec<f64> = Vec::new(); let mut log = Vec::new(); let mut total_it = 0; let mut r_full = vec![0f64; nd]; let mut ut = vec![0f64; nd];
    let passes = if cand.is_empty() && pairs.is_empty() { 1 } else if pairs.is_empty() { 40 } else { 80 };
    // while the contact patch is still moving, solve loosely; once it settles, solve to the asked tolerance and check again
    let loose = env("LAYERWISE_LOOSE", 1e-4).max(p.tol); let mut tight = passes == 1; let mut stuck = false;
    let mut kept: Option<(Vec<Level>, Dense)> = None;
    let mut seen = std::collections::HashSet::new();
    for pass in 0..passes {
        let tol = if tight || stuck { p.tol } else { loose };
        let ts = Instant::now();
        let mask: Vec<f64> = (0..nd).map(|q| if fixed[q] == 0.0 && !act[q] { used[q] } else { 0.0 }).collect();
        let mut links: Vec<Vec<(usize, f64)>> = pairs.iter().zip(&closed).filter(|(_, &c)| c).map(|(q, _)| [(q.0, 1.0), (q.1, -1.0)].into_iter().filter(|e| mask[e.0] > 0.0).collect()).collect();
        let ts_ = p.tangent.sqrt();
        if ts_ > 0.0 { for (q, _) in pairs.iter().zip(&closed).filter(|(q, &c)| c && q.2 <= 1e-9) { for d in 0..3 { if d != q.0 % 3 {
            let (a, b) = (q.0 - q.0 % 3 + d, q.1 - q.1 % 3 + d); links.push([(a, ts_), (b, -ts_)].into_iter().filter(|e| mask[e.0] > 0.0).collect()); } } } }
        links.extend(springs.iter().filter(|e| mask[e.0] > 0.0).map(|&e| vec![e]));
        let mut dg = dg0.clone();
        for gl in &links { for &(q, w) in gl { dg[9 * (q / 3) + 4 * (q % 3)] += p.penalty * w * w; } }
        invert_blocks(&mut dg, Some(&mask));
        let mut l0 = Level { g: g0, fac: [1; 3], cell: cell.clone(), m64: p.ke.clone(), m32: Vec::new(), mask, dinv: dg, links, kpen: p.penalty, lmax: 0.0, x: Vec::new(), b: Vec::new(), r: Vec::new(), d: Vec::new(), t: Vec::new() };
        l0.alloc(); let mut levels = vec![l0];
        for fac in &facs { let last = levels.last_mut().unwrap(); last.fac = *fac; let c = coarsen(last); levels.push(c); }
        let nl = levels.len();
        for (i, l) in levels.iter_mut().enumerate().take(nl - 1) { if lmax.len() > i { l.lmax = lmax[i]; } else { l.estimate_lmax(); lmax.push(l.lmax); } }
        let coarse = Dense::new(&levels[nl - 1]); let setup = ts.elapsed().as_secs_f64();

        // preconditioned conjugate gradients on the free dofs
        let tc = Instant::now(); let mask = levels[0].mask.clone();
        let mut b: Vec<f64> = f_free.clone();
        for (i, q) in pairs.iter().enumerate() { if closed[i] { let v = p.penalty * (q.2 - ubar[q.0] + ubar[q.1]) - lam[i]; b[q.0] += v; b[q.1] -= v; } }   // closed pair: force = lam + penalty x (overlap)
        b.par_iter_mut().zip(mask.par_iter()).for_each(|(b, m)| *b *= m); let bn = dot(&b, &b).sqrt().max(1e-300);
        u.par_iter_mut().zip(mask.par_iter()).for_each(|(u, m)| *u *= m);
        let mut ap = vec![0f64; nd]; levels[0].apply(&u, &mut ap);
        let mut r: Vec<f64> = b.par_iter().zip(ap.par_iter()).map(|(b, a)| b - a).collect();
        let mut z = vec![0f64; nd]; let mut pv = vec![0f64; nd]; let mut rz = 0.0; let mut its = 0; let mut rel = dot(&r, &r).sqrt() / bn;
        while rel > tol && its < p.maxit {
            levels[0].b.copy_from_slice(&r); vcycle(&mut levels, &coarse, &opts); z.copy_from_slice(&levels[0].x);
            let rz_new = dot(&r, &z); let beta = if its == 0 { 0.0 } else { rz_new / rz }; rz = rz_new;
            pv.par_iter_mut().zip(z.par_iter()).for_each(|(p, z)| *p = z + beta * *p);
            levels[0].apply(&pv, &mut ap); let alpha = rz / dot(&pv, &ap);
            u.par_iter_mut().zip(pv.par_iter()).for_each(|(u, p)| *u += alpha * p);
            r.par_iter_mut().zip(ap.par_iter()).for_each(|(r, a)| *r -= alpha * a);
            rel = dot(&r, &r).sqrt() / bn; its += 1;
        }
        total_it += its; kept = Some((levels, coarse));
        ut.par_iter_mut().zip(u.par_iter()).zip(ubar.par_iter()).for_each(|((t, u), b)| *t = u + b);
        apply(&g0, &cell, &p.ke, &ut, &mut r_full); r_full.par_iter_mut().zip(f.par_iter()).for_each(|(r, f)| *r -= f);     // support, spring and contact forces
        let (mut release, mut add) = (Vec::new(), Vec::new());
        for (&q, &sg) in cand.iter().zip(&p.cand_sign) { if act[q] { if r_full[q] * sg < 0.0 { release.push(q); } } else if fixed[q] == 0.0 && u[q] * sg < -1e-7 { add.push(q); } }
        let (mut open, mut shut) = (Vec::new(), Vec::new());
        let umax = ut.par_iter().map(|v| v.abs()).reduce(|| 0.0, f64::max); let mut worst = 0f64;
        // how much force the pairs still changing sides carry, against all the force in contact: a few pairs trading places at next to no force is a settled patch
        let (mut carried, mut flicker) = (0f64, 0f64);
        for &q in &cand { if act[q] { carried += r_full[q].abs(); } } for &q in &release { flicker += r_full[q].abs(); }
        for (i, q) in pairs.iter().enumerate() { let over = ut[q.0] - ut[q.1] - q.2;
            if closed[i] { let force = lam[i] + p.penalty * over; if force < 0.0 { open.push(i); lam[i] = 0.0; flicker += -force; } else { lam[i] = force; carried += force; worst = worst.max(over.abs()); } }
            else if over > 1e-7 { shut.push(i); flicker += p.penalty * over; } }
        let leaking = worst > 1e-4 * umax;                                             // multipliers still catching up with the overlap
        let held = act.iter().filter(|&&a| a).count() + closed.iter().filter(|&&c| c).count(); let changes = release.len() + add.len() + open.len() + shut.len();
        let settled = (changes <= std::cmp::max(1, held / 50) || (add.len() <= std::cmp::max(1, held / 50) && flicker <= 0.005 * carried)) && !leaking;
        log.push(format!("{{\"pass\": {}, \"held\": {}, \"release\": {}, \"add\": {}, \"cg\": {}, \"residual\": {:.2e}, \"setup_s\": {:.2}, \"solve_s\": {:.2}, \"settled\": {}, \"flicker\": {:.2e}}}", pass, held, release.len() + open.len(), add.len() + shut.len(), its, rel, setup, tc.elapsed().as_secs_f64(), settled, flicker / carried.max(1e-300)));
        // nothing changed sides but the closed pairs still overlap: a loose solve can stop before it moves at all, and the multipliers then
        // climb on a stale overlap until pairs let go for no reason. From here on solve to the asked tolerance.
        if changes == 0 && leaking { stuck = true; }
        if passes == 1 || (settled && tight) { break; }
        if settled { tight = true; continue; }
        for q in release { act[q] = false; } for q in add { act[q] = true; }
        for i in open { closed[i] = false; } for i in shut { closed[i] = true; }
        // the same bearing set a second time means the loop is going round in circles (a part the load pulls off its only support): stop, and the caller reports it
        let mut hsh = std::collections::hash_map::DefaultHasher::new(); { use std::hash::Hash; for &q in &cand { act[q].hash(&mut hsh); } closed.hash(&mut hsh); }
        if changes > 0 && !seen.insert(std::hash::Hasher::finish(&hsh)) { break; }      // (no change at all is the multipliers still catching up, not a circle)
    }

    // buckling about this state: largest mu of -Kg x = mu K x, load factor 1 / mu
    let mut factors: Vec<f64> = Vec::new(); let mut mode1: Vec<f64> = Vec::new(); let mut eig_its = 0; let te = Instant::now();
    if p.mode & 1 == 1 {
        let (levels, coarse) = kept.as_mut().unwrap();
        let kg = geometric_cells(&g0, &cell, &p.dmat, p.h, &ut);
        let a_apply = |x: &[f64], y: &mut [f64]| apply_minus_kg(&g0, &cell, &kg, x, y);
        let (mu, mut v, n_it) = lobpcg(levels, coarse, &opts, &a_apply, &u, p.nmodes.max(1).min(6), 1, 300, env("LAYERWISE_EIGTOL", 1e-5));
        factors = mu.iter().map(|&m| if m > 1e-300 { 1.0 / m } else { f64::INFINITY }).collect(); mode1 = v.swap_remove(0); eig_its = n_it;
    }
    // natural frequencies with the supports and contact as the static solve left them: largest mu of M x = mu K x, f = sqrt(1 / mu) / (2 pi)
    let want = (p.mode >> 8).min(12); let mut hz: Vec<f64> = Vec::new(); let mut shapes: Vec<Vec<f64>> = Vec::new();
    if want > 0 {
        assert!(!p.mass.is_empty(), "natural frequencies need the mass array");
        let (levels, coarse) = kept.as_mut().unwrap(); let mass = spread(&|q| p.mass[q]);
        let a_apply = |x: &[f64], y: &mut [f64]| y.par_iter_mut().zip(x.par_iter()).zip(mass.par_iter()).for_each(|((y, x), m)| *y = m * x);
        let (mu, v, n_it) = lobpcg(levels, coarse, &opts, &a_apply, &[], want + 2, want, 300, env("LAYERWISE_EIGTOL", 1e-5));
        hz = mu[..want].iter().map(|&m| (1.0 / m.max(1e-300)).sqrt() / (2.0 * std::f64::consts::PI)).collect(); shapes = v; shapes.truncate(want); eig_its += n_it;
    }
    let eig_s = te.elapsed().as_secs_f64();

    // back to the caller's grid: u, support force R = K u - F, the push-only dofs left in contact, first buckling mode, which pairs are closed, each pair's force on its first node, mode shapes
    let din = gin.ndof(); let mut out = Vec::with_capacity(25 * din);
    let mut back = |v: &dyn Fn(usize) -> Vec<u8>| { for q in 0..din { out.extend_from_slice(&v(remap(q))); } };
    back(&|q| ut[q].to_le_bytes().to_vec()); back(&|q| r_full[q].to_le_bytes().to_vec()); back(&|q| vec![act[q] as u8]);
    if !mode1.is_empty() { back(&|q| mode1[q].to_le_bytes().to_vec()); }
    out.extend(closed.iter().map(|&c| c as u8));
    // the force each closed pair puts on its first node (its second gets the opposite): the multiplier along the pair's axis, and the sideways tie
    // of a touching pair. The caller takes these off K u - F to get what the supports alone carry (issues 91 and 92).
    let free = |q: usize| if fixed[q] == 0.0 && !act[q] { u[q] } else { 0.0 };
    for (i, q) in pairs.iter().enumerate() { let mut v = [0f64; 3];
        if closed[i] { v[q.0 % 3] = -lam[i];
            if q.2 <= 1e-9 && p.tangent > 0.0 { for d in 0..3 { if d != q.0 % 3 { let (a, b) = (q.0 - q.0 % 3 + d, q.1 - q.1 % 3 + d); v[d] = -p.penalty * p.tangent * (free(a) - free(b)); } } } }
        for d in 0..3 { out.extend_from_slice(&v[d].to_le_bytes()); } }
    for s in &shapes { for q in 0..din { out.extend_from_slice(&s[remap(q)].to_le_bytes()); } }
    std::fs::write(&args[2], out).expect("cannot write solution file");
    let lv: Vec<String> = dims.iter().map(|d| format!("[{}, {}, {}]", d[0], d[1], d[2])).collect();
    let fs: Vec<String> = factors.iter().map(|f| if f.is_finite() { format!("{:.6e}", f) } else { "null".to_string() }).collect();
    let hs: Vec<String> = hz.iter().map(|f| format!("{:.6e}", f)).collect();
    println!("{{\"levels\": [{}], \"cg_total\": {}, \"seconds\": {:.2}, \"threads\": {}, \"buckling\": [{}], \"modal_hz\": [{}], \"eigen_its\": {}, \"eigen_s\": {:.2}, \"passes\": [{}]}}", lv.join(", "), total_it, t0.elapsed().as_secs_f64(), rayon::current_num_threads(), fs.join(", "), hs.join(", "), eig_its, eig_s, log.join(", "));
}
