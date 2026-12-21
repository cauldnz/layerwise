//! Read a slicer's G-code (Bambu Studio, Orca, PrusaSlicer) and lay the extruded plastic onto a voxel grid, so the
//! model can use the walls, skins and infill the slicer really made instead of an estimate.
//!
//! Each extruding move is spread along its length into the cells it passes through, by volume, under the feature the
//! slicer tagged it with. Arcs are taken as their chords. Supports, skirts, brims, prime towers and purge lines are
//! left out. Output: "LWG1", u32 nx ny nz, f64 lo[3], f64 h, then f32[cells] x 5: wall, skin and sparse-infill volume
//! (mm3) per cell, and the volume-weighted sums of cos 2a and sin 2a of the in-plane path direction a.
use std::io::Write;

fn kind_of(name: &str) -> u8 {
    let n = name.trim().to_ascii_lowercase();
    if n.contains("support") || n.contains("skirt") || n.contains("brim") || n.contains("tower") || n.contains("custom") || n.contains("ironing") { 0 }
    else if n.contains("wall") || n.contains("perimeter") || n.contains("shell") { 1 }
    else if n.contains("sparse") || n == "infill" || n == "internal infill" { 3 }
    else if n.contains("surface") || n.contains("solid") || n.contains("bridge") || n.contains("skin") || n.contains("gap") { 2 }
    else { 0 }
}

struct Seg { a: [f64; 2], b: [f64; 2], z: f64, lh: f64, kind: u8, vol: f64 }

pub fn run(path: &str, h: f64, out: &str, shift: f64) {
    let text = std::fs::read_to_string(path).expect("cannot read G-code");
    let (mut x, mut y, mut z, mut lh, mut e_abs, mut last_e) = (0f64, 0f64, 0f64, 0.2f64, false, 0f64);
    let mut kind = 0u8; let mut tag = 0usize; let mut extra = [0f64; 4]; let mut dia = 1.75f64; let mut segs: Vec<Seg> = Vec::new(); let mut skipped = 0f64; let layers;
    for line in text.lines() {
        let l = line.trim();
        if let Some(c) = l.strip_prefix(';') {
            let c = c.trim();
            if let Some(v) = c.strip_prefix("FEATURE:").or_else(|| c.strip_prefix("TYPE:")) { kind = kind_of(v); let n = v.to_ascii_lowercase();
                tag = if n.contains("support") { 1 } else if n.contains("overhang") { 2 } else if n.contains("bridge") { 3 } else { 0 }; }   // counted on the side: supports made, and plastic laid over air
            else if let Some(v) = c.strip_prefix("Z_HEIGHT:") { if let Ok(v) = v.trim().parse() { z = v; } }
            else if let Some(v) = c.strip_prefix("LAYER_HEIGHT:").or_else(|| c.strip_prefix("HEIGHT:")) { if let Ok(v) = v.trim().parse() { lh = v; } }
            else if c.starts_with("filament_diameter") { if let Some(v) = c.split(|ch| ch == '=' || ch == ':').nth(1).and_then(|v| v.split(',').next()).and_then(|v| v.trim().parse().ok()) { dia = v; } }
            continue;
        }
        let code = l.split(';').next().unwrap_or(""); let mut it = code.split_whitespace();
        let cmd = match it.next() { Some(c) => c, None => continue };
        match cmd { "M82" => { e_abs = true; continue; } "M83" => { e_abs = false; continue; } "G92" => { for w in it { if let Some(v) = w.strip_prefix('E') { last_e = v.parse().unwrap_or(0.0); } } continue; } _ => {} }
        if !matches!(cmd, "G0" | "G1" | "G2" | "G3") { continue; }
        let (mut nx, mut ny, mut e) = (x, y, 0f64); let mut has_e = false;
        for w in it { let (c, v) = w.split_at(1); let v: f64 = match v.parse() { Ok(v) => v, Err(_) => continue };
            match c { "X" => nx = v, "Y" => ny = v, "Z" => z = v, "E" => { e = if e_abs { let d = v - last_e; last_e = v; d } else { v }; has_e = true; } _ => {} } }
        if has_e && e > 0.0 && (nx != x || ny != y) {
            let vol = e * std::f64::consts::PI * dia * dia / 4.0;
            extra[tag] += vol;
            if kind > 0 { segs.push(Seg { a: [x, y], b: [nx, ny], z, lh, kind, vol }); } else if tag != 1 { skipped += vol; }
        }
        x = nx; y = ny;
    }
    assert!(!segs.is_empty(), "no extrusion found in the G-code");
    layers = segs.iter().map(|s| (s.z * 1000.0).round() as i64).collect::<std::collections::BTreeSet<i64>>().len();   // distinct heights of printed moves: the same for every slicer
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for s in &segs { for p in [s.a, s.b] { for d in 0..2 { lo[d] = lo[d].min(p[d]); hi[d] = hi[d].max(p[d]); } } lo[2] = lo[2].min(s.z - s.lh); hi[2] = hi[2].max(s.z); }
    for d in 0..2 { lo[d] -= 0.25; hi[d] += 0.25; }                                  // half a line width outside the path centres (a wider bead's edge is clamped into the edge cell)
    for d in 0..3 { lo[d] -= shift * h; }                                            // the grid moved a part of a cell, to measure how much the answer owes to where the grid fell
    let n: Vec<usize> = (0..3).map(|d| (((hi[d] - lo[d]) / h - 1e-9).ceil() as usize).max(1)).collect();
    let cells = n[0] * n[1] * n[2]; let mut f = vec![0f32; 5 * cells]; let mut tot = [0f64; 4];
    for s in &segs {
        let (dx, dy) = (s.b[0] - s.a[0], s.b[1] - s.a[1]); let len = (dx * dx + dy * dy).sqrt(); let steps = ((len / (h / 4.0)).ceil() as usize).max(1);
        let ang = dy.atan2(dx); let (c2, s2) = ((2.0 * ang).cos(), (2.0 * ang).sin()); tot[s.kind as usize] += s.vol;
        // the bead's own width, from its volume; its plastic is spread across that width as well as along its length, so a
        // cell gets the share of the bead that lies in it. Put all at the bead's centre line, a cell border moving past a
        // wall moved whole beads from one cell to the next and changed which cells read as wall (issue 93).
        let w = (s.vol / (len * s.lh.max(1e-3))).clamp(0.1, 2.0 * h); let across = ((w / (h / 4.0)).ceil() as usize).max(2);
        let (px, py) = (-dy / len, dx / len); let v = s.vol / (steps * across) as f64;
        let k = ((((s.z - 0.5 * s.lh) - lo[2]) / h) as usize).min(n[2] - 1);
        for q in 0..steps { let t = (q as f64 + 0.5) / steps as f64;
            for r in 0..across { let o = ((r as f64 + 0.5) / across as f64 - 0.5) * w;
            let x = s.a[0] + t * dx + o * px - lo[0]; let y = s.a[1] + t * dy + o * py - lo[1];
            let i = ((x.max(0.0) / h) as usize).min(n[0] - 1); let j = ((y.max(0.0) / h) as usize).min(n[1] - 1);
            let c = (i * n[1] + j) * n[2] + k; f[(s.kind as usize - 1) * cells + c] += v as f32; f[3 * cells + c] += (v * c2) as f32; f[4 * cells + c] += (v * s2) as f32; } }
    }
    let mut o = std::fs::File::create(out).expect("cannot write the grid file"); o.write_all(b"LWG1").unwrap();
    for d in 0..3 { o.write_all(&(n[d] as u32).to_le_bytes()).unwrap(); } for d in 0..3 { o.write_all(&lo[d].to_le_bytes()).unwrap(); } o.write_all(&h.to_le_bytes()).unwrap();
    let bytes: Vec<u8> = f.iter().flat_map(|v| v.to_le_bytes()).collect(); o.write_all(&bytes).unwrap();
    println!("{{\"n\": [{}, {}, {}], \"lo\": [{:.4}, {:.4}, {:.4}], \"layers\": {}, \"moves\": {}, \"wall_mm3\": {:.1}, \"skin_mm3\": {:.1}, \"infill_mm3\": {:.1}, \"left_out_mm3\": {:.1}, \"support_mm3\": {:.1}, \"overhang_wall_mm3\": {:.1}, \"bridge_mm3\": {:.1}}}",
        n[0], n[1], n[2], lo[0], lo[1], lo[2], layers, segs.len(), tot[1], tot[2], tot[3], skipped, extra[1], extra[2], extra[3]);
}
