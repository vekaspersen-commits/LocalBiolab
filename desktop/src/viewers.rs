use std::cmp::Ordering;
use std::collections::HashSet;

use eframe::egui::{
    self, pos2, vec2, Align2, Color32, CornerRadius, FontId, Margin, Pos2, Rect, RichText, Sense,
    Shape, Stroke,
};

use crate::models::{AlignmentData, StructureData, SurfaceMesh, SurfaceVertex};
use crate::theme::Palette;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum StructureColorMode {
    ByChain,
    Rainbow,
    BFactor,
    Hydrophobicity,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum StructureStyle {
    Ribbon,
    Spheres,
    Surface,
}

#[derive(Clone, PartialEq)]
pub struct SurfaceCacheKey {
    pub title: String,
    pub atom_count: usize,
    pub surface_count: usize,
    pub lig_count: usize,
}

#[derive(Clone)]
pub struct StructureViewState {
    pub yaw: f32,
    pub pitch: f32,
    pub zoom: f32,
    pub color_mode: StructureColorMode,
    pub style: StructureStyle,
    pub show_ligands: bool,
    pub surface_translucent: bool,
    pub cached_surface: Option<(SurfaceCacheKey, SurfaceMesh)>,
}

impl Default for StructureViewState {
    fn default() -> Self {
        Self {
            yaw: 0.55,
            pitch: 0.35,
            zoom: 1.0,
            color_mode: StructureColorMode::ByChain,
            style: StructureStyle::Ribbon,
            show_ligands: true,
            surface_translucent: false,
            cached_surface: None,
        }
    }
}

impl StructureViewState {
    pub fn reset_camera(&mut self) {
        self.yaw = 0.55;
        self.pitch = 0.35;
        self.zoom = 1.0;
    }

    pub fn cached_volume(&self) -> f32 {
        self.cached_surface
            .as_ref()
            .map(|(_, m)| m.volume_a3)
            .unwrap_or(0.0)
    }
}

#[derive(Clone, Debug)]
pub struct DockingBoxSpec {
    /// Center in real PDB/mmCIF Angstrom coordinates.
    pub center: [f32; 3],
    /// Full search box spans (dx, dy, dz) in Angstroms.
    pub size: [f32; 3],
}

#[derive(Clone, Debug, Default)]
pub struct DockingBoxPickResult {
    pub picked_center: Option<[f32; 3]>,
    pub picked_label: Option<String>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum AlignmentColorScheme {
    ClustalMega,
    IdentityToRef,
    Hydrophobicity,
    Conservation,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SequenceLayoutMode {
    Auto,
    Matrix,
    WrappedBlocks,
    FastaCards,
}

#[derive(Clone)]
pub struct AlignmentViewState {
    pub color_scheme: AlignmentColorScheme,
    pub layout_mode: SequenceLayoutMode,
    pub cell_w: f32,
    pub search_query: String,
}

impl Default for AlignmentViewState {
    fn default() -> Self {
        Self {
            color_scheme: AlignmentColorScheme::ClustalMega,
            layout_mode: SequenceLayoutMode::Auto,
            cell_w: 13.0,
            search_query: String::new(),
        }
    }
}

#[derive(Clone)]
pub struct TableViewState {
    pub file_key: String,
    pub search_query: String,
    pub sort_col: Option<usize>,
    pub sort_asc: bool,
    pub quick_filter: usize,
    pub zoom: f32,
    pub dca_view_cutoff: f32,
    pub dca_view_text: String,
    pub dca_min_sep: i64,
    pub export_cutoff: f32,
    pub export_cutoff_text: String,
    pub volcano_lfc_cutoff: f32,
    pub volcano_padj_cutoff: f32,
    pub paper_theme: bool,
    pub hist_lower_bound: f32,
    pub hist_upper_bound: f32,
    pub gbk_circular: bool,
}

impl Default for TableViewState {
    fn default() -> Self {
        Self {
            file_key: String::new(),
            search_query: String::new(),
            sort_col: None,
            sort_asc: false,
            quick_filter: 0,
            zoom: 1.0,
            dca_view_cutoff: 0.50,
            dca_view_text: "0.50".to_string(),
            dca_min_sep: 5,
            export_cutoff: 0.50,
            export_cutoff_text: "0.50".to_string(),
            volcano_lfc_cutoff: 1.0,
            volcano_padj_cutoff: 0.05,
            paper_theme: true,
            hist_lower_bound: 0.0,
            hist_upper_bound: 0.0,
            gbk_circular: false,
        }
    }
}

impl TableViewState {
    pub fn reset_for_file(&mut self, rel_path: &str) {
        if self.file_key != rel_path {
            self.file_key = rel_path.to_string();
            self.search_query.clear();
            self.sort_col = None;
            self.sort_asc = false;
            self.quick_filter = 0;
            self.dca_view_cutoff = 0.50;
            self.dca_view_text = "0.50".to_string();
            self.dca_min_sep = 5;
            self.volcano_lfc_cutoff = 1.0;
            self.volcano_padj_cutoff = 0.05;
            self.hist_lower_bound = 0.0;
            self.hist_upper_bound = 0.0;
            let low = rel_path.to_ascii_lowercase();
            let def_exp = if low.contains("shannon") || low.contains("conservation") {
                0.77
            } else {
                0.50
            };
            self.export_cutoff = def_exp;
            self.export_cutoff_text = format!("{def_exp:.2}");
        }
    }
}

fn rotate_3d(x: f32, y: f32, z: f32, yaw: f32, pitch: f32) -> (f32, f32, f32) {
    let (sy, cy) = yaw.sin_cos();
    let x1 = x * cy + z * sy;
    let z1 = -x * sy + z * cy;
    let (sp, cp) = pitch.sin_cos();
    let y2 = y * cp - z1 * sp;
    let z2 = y * sp + z1 * cp;
    (x1, y2, z2)
}

fn lerp_color(a: Color32, b: Color32, t: f32) -> Color32 {
    let t = t.clamp(0.0, 1.0);
    let mix = |c0: u8, c1: u8| -> u8 {
        ((c0 as f32) + ((c1 as f32) - (c0 as f32)) * t).round() as u8
    };
    Color32::from_rgb(mix(a.r(), b.r()), mix(a.g(), b.g()), mix(a.b(), b.b()))
}

fn spectrum_color(t: f32) -> Color32 {
    let t = t.clamp(0.0, 1.0);
    let stops = [
        Color32::from_rgb(0x3B, 0x82, 0xF6), // N-term / cold blue
        Color32::from_rgb(0x14, 0xB8, 0xA6), // cyan-teal
        Color32::from_rgb(0x22, 0xC5, 0x5E), // green
        Color32::from_rgb(0xF5, 0x9E, 0x0B), // amber
        Color32::from_rgb(0xEF, 0x44, 0x44), // C-term / hot red
    ];
    let scaled = t * (stops.len() - 1) as f32;
    let idx = (scaled.floor() as usize).min(stops.len() - 2);
    lerp_color(stops[idx], stops[idx + 1], scaled - idx as f32)
}

fn chain_palette_color(idx: usize) -> Color32 {
    const CHAIN_COLORS: [Color32; 8] = [
        Color32::from_rgb(0x10, 0xB9, 0x81), // emerald
        Color32::from_rgb(0x3B, 0x82, 0xF6), // azure
        Color32::from_rgb(0xF5, 0x9E, 0x0B), // amber
        Color32::from_rgb(0xEC, 0x48, 0x99), // pink
        Color32::from_rgb(0x8B, 0x5C, 0xF6), // violet
        Color32::from_rgb(0x06, 0xB6, 0xD4), // cyan
        Color32::from_rgb(0xF9, 0x73, 0x16), // orange
        Color32::from_rgb(0x84, 0xCC, 0x16), // lime
    ];
    CHAIN_COLORS[idx % CHAIN_COLORS.len()]
}

fn cpk_element_color(element: &str) -> Color32 {
    match element.to_ascii_uppercase().as_str() {
        "C" => Color32::from_rgb(0x94, 0xA3, 0xB8),
        "N" => Color32::from_rgb(0x3B, 0x82, 0xF6),
        "O" => Color32::from_rgb(0xEF, 0x44, 0x44),
        "S" => Color32::from_rgb(0xEA, 0xB3, 0x08),
        "P" => Color32::from_rgb(0xF9, 0x73, 0x16),
        "FE" => Color32::from_rgb(0xEA, 0x58, 0x0C),
        "MG" | "CA" => Color32::from_rgb(0x22, 0xC5, 0x5E),
        "ZN" | "CU" | "MN" => Color32::from_rgb(0xA8, 0x55, 0xF7),
        "CL" | "F" => Color32::from_rgb(0x14, 0xB8, 0xA6),
        "BR" | "I" => Color32::from_rgb(0x93, 0x33, 0xEA),
        _ => Color32::from_rgb(0xCB, 0xD5, 0xE1),
    }
}

fn hydropathy_gradient_color(h: f32) -> Color32 {
    let t = h.clamp(0.0, 1.0);
    if t < 0.5 {
        lerp_color(
            Color32::from_rgb(0x38, 0xBD, 0xF8), // polar / hydrophilic cyan-blue
            Color32::from_rgb(0xCB, 0xD5, 0xE1), // neutral slate-pearl
            t * 2.0,
        )
    } else {
        lerp_color(
            Color32::from_rgb(0xCB, 0xD5, 0xE1),
            Color32::from_rgb(0xF5, 0x9E, 0x0B), // hydrophobic amber
            (t - 0.5) * 2.0,
        )
    }
}

enum DrawPrimitive {
    Segment {
        depth: f32,
        a: Pos2,
        b: Pos2,
        width: f32,
        color: Color32,
        highlight: bool,
    },
    Sphere {
        depth: f32,
        pos: Pos2,
        radius: f32,
        color: Color32,
        hovered: bool,
    },
    SurfaceBlob {
        depth: f32,
        pos: Pos2,
        radius: f32,
        color: Color32,
        alpha: u8,
    },
}

struct HoverCandidate {
    screen: Pos2,
    depth: f32,
    label: String,
    kind_lig: bool,
    world_xyz: [f32; 3],
}

fn element_vdw_radius(element: &str) -> f32 {
    match element.to_ascii_uppercase().as_str() {
        "C" => 1.70,
        "N" => 1.55,
        "O" => 1.52,
        "S" | "P" => 1.80,
        "F" => 1.47,
        "CL" => 1.75,
        "BR" => 1.85,
        _ => 1.70,
    }
}

pub fn build_highres_surface_mesh(data: &StructureData) -> Option<SurfaceMesh> {
    struct SrcAtom {
        x: f32,
        y: f32,
        z: f32,
        r: f32,
        chain_idx: usize,
        b_factor: f32,
        hydro: f32,
    }

    let is_small_mol = data.surface_atoms.is_empty();
    let atoms: Vec<SrcAtom> = if !data.surface_atoms.is_empty() {
        data.surface_atoms
            .iter()
            .map(|a| SrcAtom {
                x: a.x,
                y: a.y,
                z: a.z,
                r: a.r.max(1.2),
                chain_idx: a.chain_idx,
                b_factor: a.b_factor,
                hydro: a.hydro,
            })
            .collect()
    } else if !data.ligands.is_empty() {
        data.ligands
            .iter()
            .map(|l| SrcAtom {
                x: l.x,
                y: l.y,
                z: l.z,
                r: element_vdw_radius(&l.element),
                chain_idx: 0,
                b_factor: 0.0,
                hydro: 0.45,
            })
            .collect()
    } else {
        Vec::new()
    };
    if atoms.is_empty() {
        return None;
    }

    let (mut minx, mut maxx) = (f32::INFINITY, f32::NEG_INFINITY);
    let (mut miny, mut maxy) = (f32::INFINITY, f32::NEG_INFINITY);
    let (mut minz, mut maxz) = (f32::INFINITY, f32::NEG_INFINITY);
    for a in &atoms {
        minx = minx.min(a.x);
        maxx = maxx.max(a.x);
        miny = miny.min(a.y);
        maxy = maxy.max(a.y);
        minz = minz.min(a.z);
        maxz = maxz.max(a.z);
    }
    let span = (maxx - minx).max(maxy - miny).max(maxz - minz).max(4.0);
    let h = if is_small_mol {
        (span / 32.0).clamp(0.35, 0.75)
    } else {
        (span / 56.0).clamp(0.70, 1.35)
    };
    let pad = 2.4 * h + 1.5;
    let ox = minx - pad;
    let oy = miny - pad;
    let oz = minz - pad;
    let nx = (((maxx - minx + 2.0 * pad) / h).ceil() as usize + 1).clamp(10, 64);
    let ny = (((maxy - miny + 2.0 * pad) / h).ceil() as usize + 1).clamp(10, 64);
    let nz = (((maxz - minz + 2.0 * pad) / h).ceil() as usize + 1).clamp(10, 64);
    let nyz = ny * nz;
    let tot = nx * nyz;

    let mut phi = vec![0.0_f32; tot];
    let mut best_w = vec![0.0_f32; tot];
    let mut best_a = vec![-1_i32; tot];
    let skin_add = if is_small_mol { 0.35 } else { 0.62 };
    let inv_h = 1.0 / h;

    for (ai, a) in atoms.iter().enumerate() {
        let r_eff = a.r + skin_add;
        let r_cut = r_eff * 1.55;
        let r_cut2 = r_cut * r_cut;
        let k = -2.5 / (r_eff * r_eff);
        let ir = (r_cut * inv_h).ceil() as isize;
        let gx = ((a.x - ox) * inv_h) as isize;
        let gy = ((a.y - oy) * inv_h) as isize;
        let gz = ((a.z - oz) * inv_h) as isize;

        let ix0 = (gx - ir).max(1) as usize;
        let ix1 = (gx + ir).min(nx as isize - 2).max(1) as usize;
        let iy0 = (gy - ir).max(1) as usize;
        let iy1 = (gy + ir).min(ny as isize - 2).max(1) as usize;
        let iz0 = (gz - ir).max(1) as usize;
        let iz1 = (gz + ir).min(nz as isize - 2).max(1) as usize;

        for ix in ix0..=ix1 {
            let dx = ox + (ix as f32) * h - a.x;
            let dx2 = dx * dx;
            if dx2 >= r_cut2 {
                continue;
            }
            let bx = ix * nyz;
            for iy in iy0..=iy1 {
                let dy = oy + (iy as f32) * h - a.y;
                let dxy2 = dx2 + dy * dy;
                if dxy2 >= r_cut2 {
                    continue;
                }
                let bxy = bx + iy * nz;
                for iz in iz0..=iz1 {
                    let dz = oz + (iz as f32) * h - a.z;
                    let d2 = dxy2 + dz * dz;
                    if d2 < r_cut2 {
                        let w = (k * d2).exp();
                        let idx = bxy + iz;
                        phi[idx] += w;
                        if w > best_w[idx] {
                            best_w[idx] = w;
                            best_a[idx] = ai as i32;
                        }
                    }
                }
            }
        }
    }

    const ISO: f32 = 0.22;
    const CORNERS: [[f32; 3]; 8] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    const EDGES: [(usize, usize); 12] = [
        (0, 1),
        (2, 3),
        (4, 5),
        (6, 7),
        (0, 2),
        (1, 3),
        (4, 6),
        (5, 7),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ];

    let mut cell_vid = vec![u32::MAX; tot];
    let mut verts: Vec<[f32; 3]> = Vec::new();
    let mut vmeta: Vec<(usize, f32, f32)> = Vec::new();
    let mut active_cells: Vec<(usize, usize, usize)> = Vec::new();

    for ix in 0..(nx - 1) {
        let bx = ix * nyz;
        for iy in 0..(ny - 1) {
            let bxy = bx + iy * nz;
            for iz in 0..(nz - 1) {
                let c0 = bxy + iz;
                let vals = [
                    phi[c0],
                    phi[c0 + nyz],
                    phi[c0 + nz],
                    phi[c0 + nyz + nz],
                    phi[c0 + 1],
                    phi[c0 + nyz + 1],
                    phi[c0 + nz + 1],
                    phi[c0 + nyz + nz + 1],
                ];
                let mut mask = 0_u8;
                for (k, &v) in vals.iter().enumerate() {
                    if v >= ISO {
                        mask |= 1 << k;
                    }
                }
                if mask == 0 || mask == 255 {
                    continue;
                }
                let (mut sx, mut sy, mut sz, mut cnt) = (0.0_f32, 0.0_f32, 0.0_f32, 0.0_f32);
                for &(e0, e1) in &EDGES {
                    let (v0, v1) = (vals[e0], vals[e1]);
                    if (v0 >= ISO) != (v1 >= ISO) {
                        let t = if (v1 - v0).abs() > 1e-6 {
                            ((ISO - v0) / (v1 - v0)).clamp(0.0, 1.0)
                        } else {
                            0.5
                        };
                        sx += CORNERS[e0][0] + t * (CORNERS[e1][0] - CORNERS[e0][0]);
                        sy += CORNERS[e0][1] + t * (CORNERS[e1][1] - CORNERS[e0][1]);
                        sz += CORNERS[e0][2] + t * (CORNERS[e1][2] - CORNERS[e0][2]);
                        cnt += 1.0;
                    }
                }
                let vx = ox + ((ix as f32) + sx / cnt) * h;
                let vy = oy + ((iy as f32) + sy / cnt) * h;
                let vz = oz + ((iz as f32) + sz / cnt) * h;
                let vid = verts.len() as u32;
                cell_vid[c0] = vid;
                verts.push([vx, vy, vz]);
                active_cells.push((ix, iy, iz));

                let mut ai = best_a[c0];
                if ai < 0 {
                    for off in [nyz, nz, 1, nyz + nz, nyz + 1, nz + 1, nyz + nz + 1] {
                        if best_a[c0 + off] >= 0 {
                            ai = best_a[c0 + off];
                            break;
                        }
                    }
                }
                if ai >= 0 {
                    let a = &atoms[ai as usize];
                    vmeta.push((a.chain_idx, a.b_factor, a.hydro));
                } else {
                    vmeta.push((0, 0.0, 0.45));
                }
            }
        }
    }

    let get_vid = |ix: usize, iy: usize, iz: usize| -> Option<u32> {
        let v = cell_vid[ix * nyz + iy * nz + iz];
        (v != u32::MAX).then_some(v)
    };

    let mut tris: Vec<[u32; 3]> = Vec::new();
    for &(ix, iy, iz) in &active_cells {
        let c0 = ix * nyz + iy * nz + iz;
        let p_base = phi[c0] >= ISO;
        if iy > 0 && iz > 0 && (phi[c0 + nyz] >= ISO) != p_base {
            if let (Some(a), Some(b), Some(c), Some(d)) = (
                get_vid(ix, iy - 1, iz - 1),
                get_vid(ix, iy, iz - 1),
                get_vid(ix, iy, iz),
                get_vid(ix, iy - 1, iz),
            ) {
                if phi[c0 + nyz] >= ISO {
                    tris.extend([[a, b, c], [a, c, d]]);
                } else {
                    tris.extend([[a, c, b], [a, d, c]]);
                }
            }
        }
        if ix > 0 && iz > 0 && (phi[c0 + nz] >= ISO) != p_base {
            if let (Some(a), Some(b), Some(c), Some(d)) = (
                get_vid(ix - 1, iy, iz - 1),
                get_vid(ix - 1, iy, iz),
                get_vid(ix, iy, iz),
                get_vid(ix, iy, iz - 1),
            ) {
                if phi[c0 + nz] >= ISO {
                    tris.extend([[a, b, c], [a, c, d]]);
                } else {
                    tris.extend([[a, c, b], [a, d, c]]);
                }
            }
        }
        if ix > 0 && iy > 0 && (phi[c0 + 1] >= ISO) != p_base {
            if let (Some(a), Some(b), Some(c), Some(d)) = (
                get_vid(ix - 1, iy - 1, iz),
                get_vid(ix, iy - 1, iz),
                get_vid(ix, iy, iz),
                get_vid(ix - 1, iy, iz),
            ) {
                if phi[c0 + 1] >= ISO {
                    tris.extend([[a, b, c], [a, c, d]]);
                } else {
                    tris.extend([[a, c, b], [a, d, c]]);
                }
            }
        }
    }

    if verts.is_empty() || tris.is_empty() {
        return None;
    }

    // Gentle Laplacian pass (16% neighbor pull) preserves sharp pocket ridges while smoothing steps.
    let nv = verts.len();
    let mut nbr_sum = vec![[0.0_f32; 3]; nv];
    let mut nbr_cnt = vec![0_u32; nv];
    for &[i0, i1, i2] in &tris {
        for (u, v) in [(i0 as usize, i1 as usize), (i1 as usize, i2 as usize), (i2 as usize, i0 as usize)] {
            for k in 0..3 {
                nbr_sum[u][k] += verts[v][k];
                nbr_sum[v][k] += verts[u][k];
            }
            nbr_cnt[u] += 1;
            nbr_cnt[v] += 1;
        }
    }
    for vi in 0..nv {
        let c = nbr_cnt[vi] as f32;
        if c > 0.0 {
            for k in 0..3 {
                verts[vi][k] = verts[vi][k] * 0.84 + (nbr_sum[vi][k] / c) * 0.16;
            }
        }
    }

    // Outward winding via signed volume
    let mut signed_vol = 0.0_f32;
    for &[i0, i1, i2] in &tris {
        let (p0, p1, p2) = (verts[i0 as usize], verts[i1 as usize], verts[i2 as usize]);
        signed_vol += (p0[0] * (p1[1] * p2[2] - p1[2] * p2[1])
            + p0[1] * (p1[2] * p2[0] - p1[0] * p2[2])
            + p0[2] * (p1[0] * p2[1] - p1[1] * p2[0]))
            / 6.0;
    }
    if signed_vol < 0.0 {
        for tri in &mut tris {
            tri.swap(1, 2);
        }
        signed_vol = -signed_vol;
    }

    let mut norms = vec![[0.0_f32; 3]; nv];
    for &[i0, i1, i2] in &tris {
        let (p0, p1, p2) = (verts[i0 as usize], verts[i1 as usize], verts[i2 as usize]);
        let ux = p1[0] - p0[0];
        let uy = p1[1] - p0[1];
        let uz = p1[2] - p0[2];
        let wx = p2[0] - p0[0];
        let wy = p2[1] - p0[1];
        let wz = p2[2] - p0[2];
        let fnx = uy * wz - uz * wy;
        let fny = uz * wx - ux * wz;
        let fnz = ux * wy - uy * wx;
        for vi in [i0 as usize, i1 as usize, i2 as usize] {
            norms[vi][0] += fnx;
            norms[vi][1] += fny;
            norms[vi][2] += fnz;
        }
    }

    let sample_phi = |px: f32, py: f32, pz: f32| -> f32 {
        let fx = (px - ox) * inv_h;
        let fy = (py - oy) * inv_h;
        let fz = (pz - oz) * inv_h;
        if fx < 0.0 || fy < 0.0 || fz < 0.0 {
            return 0.0;
        }
        let x0 = (fx.floor() as usize).min(nx.saturating_sub(2));
        let y0 = (fy.floor() as usize).min(ny.saturating_sub(2));
        let z0 = (fz.floor() as usize).min(nz.saturating_sub(2));
        let tx = (fx - x0 as f32).clamp(0.0, 1.0);
        let ty = (fy - y0 as f32).clamp(0.0, 1.0);
        let tz = (fz - z0 as f32).clamp(0.0, 1.0);
        let c000 = x0 * nyz + y0 * nz + z0;
        let v00 = phi[c000] * (1.0 - tx) + phi[c000 + nyz] * tx;
        let v10 = phi[c000 + nz] * (1.0 - tx) + phi[c000 + nyz + nz] * tx;
        let v01 = phi[c000 + 1] * (1.0 - tx) + phi[c000 + nyz + 1] * tx;
        let v11 = phi[c000 + nz + 1] * (1.0 - tx) + phi[c000 + nyz + nz + 1] * tx;
        let v0 = v00 * (1.0 - ty) + v10 * ty;
        let v1 = v01 * (1.0 - ty) + v11 * ty;
        v0 * (1.0 - tz) + v1 * tz
    };

    let vertices = (0..nv)
        .map(|vi| {
            let [vx, vy, vz] = verts[vi];
            let [mut nx_f, mut ny_f, mut nz_f] = norms[vi];
            let nlen = (nx_f * nx_f + ny_f * ny_f + nz_f * nz_f).sqrt();
            if nlen > 1e-6 {
                nx_f /= nlen;
                ny_f /= nlen;
                nz_f /= nlen;
            } else {
                nx_f = 0.0;
                ny_f = 0.0;
                nz_f = 1.0;
            }
            let phi_out = sample_phi(vx + 2.0 * nx_f, vy + 2.0 * ny_f, vz + 2.0 * nz_f)
                + sample_phi(vx + 4.2 * nx_f, vy + 4.2 * ny_f, vz + 4.2 * nz_f);
            let ao = (1.0 / (1.0 + 2.4 * phi_out)).clamp(0.38, 1.0);
            let (chain_idx, b_factor, hydro) = vmeta[vi];
            SurfaceVertex {
                x: vx,
                y: vy,
                z: vz,
                nx: nx_f,
                ny: ny_f,
                nz: nz_f,
                chain_idx,
                b_factor,
                hydro,
                ao,
            }
        })
        .collect();

    Some(SurfaceMesh {
        vertices,
        triangles: tris,
        volume_a3: signed_vol,
    })
}

/// Pre-wraps an indivisible toolbar block onto the next row before drawing it
/// so resizing never splits a group's label, slider, input, or readout across lines.
fn pre_wrap_cached_width<R>(
    ui: &mut egui::Ui,
    id: egui::Id,
    add: impl FnOnce(&mut egui::Ui) -> egui::InnerResponse<R>,
) -> egui::InnerResponse<R> {
    let cached_w: Option<f32> = ui.ctx().data(|d| d.get_temp(id));
    let rem_w = (ui.max_rect().max.x - ui.cursor().min.x).max(0.0);
    let should_wrap = cached_w.map(|w| w > rem_w).unwrap_or(true);
    if ui.cursor().min.x > ui.max_rect().min.x + 1.0 && should_wrap {
        ui.end_row();
    }
    let ir = add(ui);
    let actual_w = ir.response.rect.width();
    if cached_w.is_none() {
        ui.ctx().data_mut(|d| d.insert_temp(id, actual_w));
        ui.ctx().request_discard("measure toolbar group width");
    } else if cached_w.map(|w| (w - actual_w).abs() > 1.0).unwrap_or(false) {
        ui.ctx().data_mut(|d| d.insert_temp(id, actual_w));
        ui.ctx().request_repaint();
    }
    ir
}

fn toolbar_group<R>(
    ui: &mut egui::Ui,
    pal: Palette,
    id_salt: impl std::hash::Hash,
    add_contents: impl FnOnce(&mut egui::Ui) -> R,
) -> R {
    let id = ui.make_persistent_id(("toolbar_group_w", id_salt));
    pre_wrap_cached_width(ui, id, |ui| {
        egui::Frame::new()
            .fill(pal.bg_surface)
            .stroke(Stroke::new(1.0_f32, pal.border))
            .corner_radius(6)
            .inner_margin(Margin::symmetric(7, 3))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 5.0;
                    add_contents(ui)
                })
                .inner
            })
    })
    .inner
}

fn toolbar_stat_group(
    ui: &mut egui::Ui,
    id_salt: impl std::hash::Hash,
    add_contents: impl FnOnce(&mut egui::Ui),
) {
    let id = ui.make_persistent_id(("toolbar_stat_w", id_salt));
    pre_wrap_cached_width(ui, id, |ui| {
        egui::Frame::new()
            .inner_margin(Margin::symmetric(4, 3))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 5.0;
                    add_contents(ui);
                });
            })
    });
}

pub fn draw_structure_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &StructureData,
    state: &mut StructureViewState,
) {
    if state.style == StructureStyle::Surface && data.surface_mesh.is_none() {
        let key = SurfaceCacheKey {
            title: data.title.clone(),
            atom_count: data.atom_count,
            surface_count: data.surface_atoms.len(),
            lig_count: data.ligands.len(),
        };
        let needs_build = state
            .cached_surface
            .as_ref()
            .map(|(k, _)| *k != key)
            .unwrap_or(true);
        if needs_build {
            if let Some(mesh) = build_highres_surface_mesh(data) {
                state.cached_surface = Some((key, mesh));
            }
        }
    }

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "struct_color", |ui| {
            ui.label(RichText::new("Color:").size(12.0).color(pal.ink_secondary));
            ui.selectable_value(&mut state.color_mode, StructureColorMode::ByChain, "By Chain");
            ui.selectable_value(
                &mut state.color_mode,
                StructureColorMode::Rainbow,
                "N->C Rainbow",
            );
            ui.selectable_value(&mut state.color_mode, StructureColorMode::BFactor, "B-factor");
            ui.selectable_value(
                &mut state.color_mode,
                StructureColorMode::Hydrophobicity,
                "Hydrophobicity",
            );
        });

        toolbar_group(ui, pal, "struct_style", |ui| {
            ui.label(RichText::new("Style:").size(12.0).color(pal.ink_secondary));
            ui.selectable_value(&mut state.style, StructureStyle::Ribbon, "Tube");
            ui.selectable_value(
                &mut state.style,
                StructureStyle::Spheres,
                "Backbone + Spheres",
            );
            ui.selectable_value(&mut state.style, StructureStyle::Surface, "Surface");
            if state.style == StructureStyle::Surface {
                ui.checkbox(&mut state.surface_translucent, "Translucent");
            }
        });

        toolbar_group(ui, pal, "struct_actions", |ui| {
            if !data.ligands.is_empty() {
                ui.checkbox(&mut state.show_ligands, "Ligands");
            }
            if ui.small_button("Reset view").clicked() {
                state.reset_camera();
            }
        });

        toolbar_stat_group(ui, "struct_stats", |ui| {
            let lig_txt = if data.ligand_names.is_empty() {
                String::new()
            } else {
                format!(" · {}", data.ligand_names.join(", "))
            };
            let surf_vol = data
                .surface_mesh
                .as_ref()
                .map(|m| m.volume_a3)
                .unwrap_or_else(|| state.cached_volume());
            let surf_txt = if data.surface_area_a2 > 0.0 && surf_vol > 0.0 {
                format!(" · ~{:.0} Å² · ~{:.0} Å³", data.surface_area_a2, surf_vol)
            } else if data.surface_area_a2 > 0.0 {
                format!(" · ~{:.0} Å² surface", data.surface_area_a2)
            } else {
                String::new()
            };
            let stats_text = if data.chains.is_empty() {
                format!(
                    "{} heavy atoms · {} bonds{lig_txt}{surf_txt}",
                    data.ligands.len(),
                    data.bonds.len()
                )
            } else {
                format!(
                    "{} chain(s) · {} residues{lig_txt}{surf_txt}",
                    data.chains.len(),
                    data.residue_count
                )
            };
            ui.label(
                RichText::new(stats_text)
                    .size(11.5)
                    .color(pal.ink_secondary),
            );
        });
    });

    ui.add_space(6.0);
    draw_structure_canvas(ui, pal, data, state, None);
}

pub fn draw_docking_box_preview(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &StructureData,
    state: &mut StructureViewState,
    box_spec: &DockingBoxSpec,
) -> DockingBoxPickResult {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "dock_color", |ui| {
            ui.label(RichText::new("Color:").size(12.0).color(pal.ink_secondary));
            ui.selectable_value(&mut state.color_mode, StructureColorMode::ByChain, "By Chain");
            ui.selectable_value(
                &mut state.color_mode,
                StructureColorMode::Hydrophobicity,
                "Hydrophobicity",
            );
        });

        toolbar_group(ui, pal, "dock_style", |ui| {
            ui.label(RichText::new("Style:").size(12.0).color(pal.ink_secondary));
            ui.selectable_value(&mut state.style, StructureStyle::Ribbon, "Tube");
            ui.selectable_value(
                &mut state.style,
                StructureStyle::Spheres,
                "Backbone + Spheres",
            );
        });

        toolbar_group(ui, pal, "dock_actions", |ui| {
            if !data.ligands.is_empty() {
                ui.checkbox(&mut state.show_ligands, "Ligands");
            }
            if ui.small_button("Reset view").clicked() {
                state.reset_camera();
            }
        });
    });

    ui.add_space(6.0);
    draw_structure_canvas(ui, pal, data, state, Some(box_spec))
}

fn draw_structure_canvas(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &StructureData,
    state: &mut StructureViewState,
    box_spec: Option<&DockingBoxSpec>,
) -> DockingBoxPickResult {
    let mut pick_result = DockingBoxPickResult::default();

    let avail = ui.available_size();
    let cw = if avail.x.is_finite() {
        avail.x.clamp(80.0, 4096.0)
    } else {
        640.0
    };
    let ch = if avail.y.is_finite() {
        avail.y.clamp(80.0, 4096.0)
    } else {
        420.0
    };
    let canvas_size = vec2(cw, ch);
    let (rect, resp) = ui.allocate_exact_size(canvas_size, Sense::click_and_drag());

    if resp.dragged() {
        let d = resp.drag_delta();
        state.yaw += d.x * 0.01;
        state.pitch = (state.pitch + d.y * 0.01).clamp(-1.48, 1.48);
    }
    if resp.hovered() {
        let scroll = ui.ctx().input(|i| i.smooth_scroll_delta.y);
        if scroll.abs() > 0.01 {
            state.zoom = (state.zoom * (1.0 + scroll * 0.0025)).clamp(0.35, 6.0);
        }
    }
    if resp.double_clicked() {
        state.reset_camera();
    }

    let painter = ui.painter_at(rect);
    painter.rect(
        rect,
        CornerRadius::same(6),
        pal.bg_input,
        Stroke::new(1.0_f32, pal.border),
        egui::StrokeKind::Inside,
    );

    let radius = data.radius.max(4.0);
    let cam_dist = radius * 2.85;
    let base_scale = (rect.width().min(rect.height()) * 0.42 / radius) * state.zoom;
    let center = rect.center();
    let b_span = (data.max_b - data.min_b).max(1e-3);

    let project = |x: f32, y: f32, z: f32| -> (Pos2, f32, f32) {
        let (rx, ry, rz) = rotate_3d(x, y, z, state.yaw, state.pitch);
        let persp = cam_dist / (cam_dist - rz).max(1.0);
        let sx = center.x + rx * base_scale * persp;
        let sy = center.y - ry * base_scale * persp;
        (pos2(sx, sy), rz, persp)
    };

    let depth_cue = |color: Color32, z: f32| -> Color32 {
        let frac = ((z / radius) * 0.5 + 0.5).clamp(0.0, 1.0);
        lerp_color(pal.bg_input, color, 0.35 + 0.65 * frac)
    };

    let mut projected_chains: Vec<Vec<(Pos2, f32, f32, Color32, String)>> =
        Vec::with_capacity(data.chains.len());
    let mut hover_candidates: Vec<HoverCandidate> = Vec::new();

    for (c_idx, chain) in data.chains.iter().enumerate() {
        let len = chain.residues.len().max(1);
        let chain_col = chain_palette_color(c_idx);
        let mut pts = Vec::with_capacity(chain.residues.len());
        for (r_idx, res) in chain.residues.iter().enumerate() {
            let (screen, rz, persp) = project(res.x, res.y, res.z);
            let base_col = match state.color_mode {
                StructureColorMode::ByChain => chain_col,
                StructureColorMode::Rainbow => {
                    let t = if len > 1 {
                        r_idx as f32 / (len - 1) as f32
                    } else {
                        0.0
                    };
                    spectrum_color(t)
                }
                StructureColorMode::BFactor => {
                    let t = (res.b_factor - data.min_b) / b_span;
                    spectrum_color(t)
                }
                StructureColorMode::Hydrophobicity => hydropathy_gradient_color(res.hydro),
            };
            let label = format!(
                "Chain {} · {} {} (B: {:.1})",
                chain.id, res.name, res.seq_id, res.b_factor
            );
            hover_candidates.push(HoverCandidate {
                screen,
                depth: rz,
                label: label.clone(),
                kind_lig: false,
                world_xyz: [res.x, res.y, res.z],
            });
            pts.push((screen, rz, persp, base_col, label));
        }
        projected_chains.push(pts);
    }

    let mut projected_ligs: Vec<(Pos2, f32, f32, Color32, String)> = Vec::new();
    if state.show_ligands {
        for lig in &data.ligands {
            let (screen, rz, persp) = project(lig.x, lig.y, lig.z);
            let col = cpk_element_color(&lig.element);
            let label = format!("Ligand {} · {} (Chain {})", lig.res_name, lig.atom, lig.chain);
            hover_candidates.push(HoverCandidate {
                screen,
                depth: rz,
                label: label.clone(),
                kind_lig: true,
                world_xyz: [lig.x, lig.y, lig.z],
            });
            projected_ligs.push((screen, rz, persp, col, label));
        }
    }

    let find_nearest_candidate = |ptr: Pos2, max_dist: f32| -> Option<usize> {
        let mut best: Option<(usize, f32, f32)> = None;
        for (idx, cand) in hover_candidates.iter().enumerate() {
            let d = cand.screen.distance(ptr);
            if d <= max_dist {
                match best {
                    None => best = Some((idx, d, cand.depth)),
                    Some((_, best_d, best_z)) => {
                        if d + 2.0 < best_d || ((d - best_d).abs() <= 2.0 && cand.depth > best_z) {
                            best = Some((idx, d, cand.depth));
                        }
                    }
                }
            }
        }
        best.map(|(i, _, _)| i)
    };
    let hovered_idx = resp
        .hover_pos()
        .and_then(|ptr| find_nearest_candidate(ptr, if box_spec.is_some() { 16.0 } else { 12.0 }));

    if box_spec.is_some() && resp.clicked() {
        if let Some(click_pos) = resp.interact_pointer_pos() {
            if let Some(idx) = find_nearest_candidate(click_pos, 18.0) {
                if let Some(cand) = hover_candidates.get(idx) {
                    pick_result.picked_center = Some([
                        cand.world_xyz[0] + data.centroid[0],
                        cand.world_xyz[1] + data.centroid[1],
                        cand.world_xyz[2] + data.centroid[2],
                    ]);
                    pick_result.picked_label = Some(cand.label.clone());
                }
            }
        }
    }

    let mut primitives: Vec<DrawPrimitive> = Vec::new();
    let tube_w = match state.style {
        StructureStyle::Ribbon => (3.8 * state.zoom.sqrt()).clamp(2.2, 8.5),
        StructureStyle::Spheres | StructureStyle::Surface => (2.0 * state.zoom.sqrt()).clamp(1.2, 4.5),
    };

    struct PreparedSurfaceMesh {
        positions: Vec<(Pos2, f32, Color32, f32, u8)>,
        back_tris: Vec<(f32, [u32; 3])>,
        front_tris: Vec<(f32, [u32; 3])>,
    }

    let active_mesh_ref: Option<&SurfaceMesh> = if state.style == StructureStyle::Surface {
        data.surface_mesh
            .as_ref()
            .or_else(|| state.cached_surface.as_ref().map(|(_, m)| m))
    } else {
        None
    };

    let prepared_mesh: Option<PreparedSurfaceMesh> = active_mesh_ref.and_then(|mesh| {
        if mesh.vertices.is_empty() || mesh.triangles.is_empty() {
            return None;
        }
        let n_verts = mesh.vertices.len().max(1);
        // Key & fill directional lights + Blinn-Phong half vector in camera space
        let (lx, ly, lz) = (-0.388_f32, 0.536_f32, 0.749_f32);
        let (fx, fy, fz) = (0.557_f32, -0.371_f32, 0.742_f32);
        let (hx, hy, hz) = (-0.214_f32, 0.296_f32, 0.931_f32);

        let mut positions = Vec::with_capacity(mesh.vertices.len());
        for (vi, v) in mesh.vertices.iter().enumerate() {
            let (screen, rz, _) = project(v.x, v.y, v.z);
            let (rnx, rny, rnz) = rotate_3d(v.nx, v.ny, v.nz, state.yaw, state.pitch);
            let nlen = (rnx * rnx + rny * rny + rnz * rnz).sqrt().max(1e-6);
            let (nx, ny, nz) = (rnx / nlen, rny / nlen, rnz / nlen);

            let base_col = match state.color_mode {
                StructureColorMode::ByChain => chain_palette_color(v.chain_idx),
                StructureColorMode::Rainbow => spectrum_color(vi as f32 / n_verts as f32),
                StructureColorMode::BFactor => spectrum_color((v.b_factor - data.min_b) / b_span),
                StructureColorMode::Hydrophobicity => hydropathy_gradient_color(v.hydro),
            };
            let cued = depth_cue(base_col, rz);
            let diff1 = (nx * lx + ny * ly + nz * lz).max(0.0);
            let diff2 = (nx * fx + ny * fy + nz * fz).max(0.0);
            let spec = (nx * hx + ny * hy + nz * hz).max(0.0).powi(18);
            let ao = v.ao.clamp(0.35, 1.0);
            let shade = (0.24 + 0.64 * diff1 + 0.16 * diff2) * ao;

            let r_c = ((cued.r() as f32) * shade + 82.0 * spec * ao).clamp(0.0, 255.0) as u8;
            let g_c = ((cued.g() as f32) * shade + 82.0 * spec * ao).clamp(0.0, 255.0) as u8;
            let b_c = ((cued.b() as f32) * shade + 82.0 * spec * ao).clamp(0.0, 255.0) as u8;
            let fresnel = (1.0 - nz.abs()).clamp(0.0, 1.0).powi(2);
            let front_alpha = if state.surface_translucent {
                (68.0 + 135.0 * fresnel).clamp(68.0, 210.0) as u8
            } else {
                255
            };
            positions.push((screen, rz, Color32::from_rgb(r_c, g_c, b_c), nz, front_alpha));
        }

        let mut back_tris = Vec::new();
        let mut front_tris = Vec::new();
        for &tri in &mesh.triangles {
            let (i0, i1, i2) = (tri[0] as usize, tri[1] as usize, tri[2] as usize);
            if i0 >= positions.len() || i1 >= positions.len() || i2 >= positions.len() {
                continue;
            }
            let avg_z = (positions[i0].1 + positions[i1].1 + positions[i2].1) / 3.0;
            let avg_nz = (positions[i0].3 + positions[i1].3 + positions[i2].3) / 3.0;
            if avg_nz < -0.02 {
                back_tris.push((avg_z, tri));
            } else {
                front_tris.push((avg_z, tri));
            }
        }
        back_tris.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
        front_tris.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
        Some(PreparedSurfaceMesh {
            positions,
            back_tris,
            front_tris,
        })
    });

    if state.style == StructureStyle::Surface && prepared_mesh.is_none() {
        let surf_alpha = if state.surface_translucent { 150 } else { 235 };
        if !data.surface_atoms.is_empty() {
            let total_sa = data.surface_atoms.len().max(1);
            for (idx, satom) in data.surface_atoms.iter().enumerate() {
                let (screen, rz, persp) = project(satom.x, satom.y, satom.z);
                let base_col = match state.color_mode {
                    StructureColorMode::ByChain => chain_palette_color(satom.chain_idx),
                    StructureColorMode::Rainbow => spectrum_color(idx as f32 / total_sa as f32),
                    StructureColorMode::BFactor => {
                        spectrum_color((satom.b_factor - data.min_b) / b_span)
                    }
                    StructureColorMode::Hydrophobicity => hydropathy_gradient_color(satom.hydro),
                };
                primitives.push(DrawPrimitive::SurfaceBlob {
                    depth: rz,
                    pos: screen,
                    radius: (satom.r * 1.48 * base_scale * persp).clamp(3.0, 42.0),
                    color: depth_cue(base_col, rz),
                    alpha: surf_alpha,
                });
            }
        } else if !data.chains.is_empty() {
            for pts in &projected_chains {
                for p in pts {
                    primitives.push(DrawPrimitive::SurfaceBlob {
                        depth: p.1,
                        pos: p.0,
                        radius: (3.4 * base_scale * p.2).clamp(4.0, 44.0),
                        color: depth_cue(p.3, p.1),
                        alpha: surf_alpha,
                    });
                }
            }
        } else {
            for (i, lig) in data.ligands.iter().enumerate() {
                if i < projected_ligs.len() {
                    let p = &projected_ligs[i];
                    primitives.push(DrawPrimitive::SurfaceBlob {
                        depth: p.1 - 0.05,
                        pos: p.0,
                        radius: (2.2 * base_scale * p.2).clamp(4.0, 42.0),
                        color: depth_cue(cpk_element_color(&lig.element), p.1),
                        alpha: surf_alpha,
                    });
                }
            }
        }
    }

    for (chain, pts) in data.chains.iter().zip(projected_chains.iter()) {
        if state.style != StructureStyle::Surface || state.surface_translucent {
            for w in 0..pts.len().saturating_sub(1) {
                let r0 = &chain.residues[w];
                let r1 = &chain.residues[w + 1];
                let dx = r1.x - r0.x;
                let dy = r1.y - r0.y;
                let dz = r1.z - r0.z;
                // Skip chain breaks / missing loops (> 5.5 A between consecutive CA/P).
                if dx * dx + dy * dy + dz * dz <= 5.5 * 5.5 {
                    let mid_z = (pts[w].1 + pts[w + 1].1) * 0.5;
                    let mid_persp = (pts[w].2 + pts[w + 1].2) * 0.5;
                    let seg_col = depth_cue(lerp_color(pts[w].3, pts[w + 1].3, 0.5), mid_z);
                    primitives.push(DrawPrimitive::Segment {
                        depth: mid_z,
                        a: pts[w].0,
                        b: pts[w + 1].0,
                        width: (tube_w * mid_persp).clamp(1.2, 10.0),
                        color: seg_col,
                        highlight: state.style == StructureStyle::Ribbon,
                    });
                }
            }
        }

        if state.style == StructureStyle::Spheres {
            let r_px = (3.4 * state.zoom.sqrt()).clamp(2.0, 9.0);
            for p in pts {
                primitives.push(DrawPrimitive::Sphere {
                    depth: p.1,
                    pos: p.0,
                    radius: (r_px * p.2).clamp(1.8, 11.0),
                    color: depth_cue(p.3, p.1),
                    hovered: hovered_idx
                        .and_then(|hi| hover_candidates.get(hi))
                        .map(|h| !h.kind_lig && h.label == p.4)
                        .unwrap_or(false),
                });
            }
        }
    }

    if state.show_ligands && !data.ligands.is_empty() {
        let lig_len = data.ligands.len();
        if !data.bonds.is_empty() {
            for &[i, j] in &data.bonds {
                if i < lig_len && j < lig_len {
                    let mid_z = (projected_ligs[i].1 + projected_ligs[j].1) * 0.5;
                    primitives.push(DrawPrimitive::Segment {
                        depth: mid_z,
                        a: projected_ligs[i].0,
                        b: projected_ligs[j].0,
                        width: 2.4,
                        color: depth_cue(Color32::from_rgb(0x94, 0xA3, 0xB8), mid_z),
                        highlight: true,
                    });
                }
            }
        } else {
            for i in 0..lig_len {
                let a = &data.ligands[i];
                for j in (i + 1)..lig_len {
                    let b = &data.ligands[j];
                    if a.chain != b.chain || a.res_name != b.res_name {
                        continue;
                    }
                    let d2 = (a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2);
                    if d2 <= 2.1 * 2.1 {
                        let mid_z = (projected_ligs[i].1 + projected_ligs[j].1) * 0.5;
                        primitives.push(DrawPrimitive::Segment {
                            depth: mid_z,
                            a: projected_ligs[i].0,
                            b: projected_ligs[j].0,
                            width: 2.0,
                            color: depth_cue(Color32::from_rgb(0x94, 0xA3, 0xB8), mid_z),
                            highlight: false,
                        });
                    }
                }
            }
        }
        let atom_r = (3.6 * state.zoom.sqrt()).clamp(2.2, 8.5);
        for p in &projected_ligs {
            primitives.push(DrawPrimitive::Sphere {
                depth: p.1 + 0.05,
                pos: p.0,
                radius: (atom_r * p.2).clamp(2.0, 10.0),
                color: depth_cue(p.3, p.1),
                hovered: hovered_idx
                    .and_then(|hi| hover_candidates.get(hi))
                    .map(|h| h.kind_lig && h.label == p.4)
                    .unwrap_or(false),
            });
        }
    }

    primitives.sort_by(|a, b| {
        let da = match a {
            DrawPrimitive::Segment { depth, .. }
            | DrawPrimitive::Sphere { depth, .. }
            | DrawPrimitive::SurfaceBlob { depth, .. } => *depth,
        };
        let db = match b {
            DrawPrimitive::Segment { depth, .. }
            | DrawPrimitive::Sphere { depth, .. }
            | DrawPrimitive::SurfaceBlob { depth, .. } => *depth,
        };
        da.partial_cmp(&db).unwrap_or(Ordering::Equal)
    });

    let emit_mesh_pass = |tris: &[(f32, [u32; 3])],
                          positions: &[(Pos2, f32, Color32, f32, u8)],
                          fixed_alpha: Option<u8>| {
        if tris.is_empty() {
            return;
        }
        let mut mesh = egui::Mesh::default();
        for &(_, [a, b, c]) in tris {
            let base_idx = mesh.vertices.len() as u32;
            for idx in [a as usize, b as usize, c as usize] {
                let (pos, _, rgb, _, f_alpha) = positions[idx];
                let al = fixed_alpha.unwrap_or(f_alpha);
                let col = Color32::from_rgba_unmultiplied(rgb.r(), rgb.g(), rgb.b(), al);
                mesh.colored_vertex(pos, col);
            }
            mesh.add_triangle(base_idx, base_idx + 1, base_idx + 2);
        }
        painter.add(Shape::mesh(mesh));
    };

    let draw_single_prim = |prim: DrawPrimitive| match prim {
        DrawPrimitive::Segment {
            a,
            b,
            width,
            color,
            highlight,
            ..
        } => {
            painter.line_segment([a, b], Stroke::new(width, color));
            if highlight && width >= 2.6 {
                let hi = lerp_color(color, Color32::WHITE, 0.25);
                painter.line_segment([a, b], Stroke::new((width * 0.32).max(0.8), hi));
            }
        }
        DrawPrimitive::Sphere {
            pos,
            radius: r,
            color,
            hovered,
            ..
        } => {
            painter.circle_filled(pos, r, color);
            if r >= 3.0 {
                let spec = lerp_color(color, Color32::WHITE, 0.45);
                painter.circle_filled(pos + vec2(-r * 0.28, -r * 0.28), r * 0.32, spec);
            }
            if hovered {
                painter.circle_stroke(pos, r + 2.5, Stroke::new(1.5_f32, pal.ink));
            }
        }
        DrawPrimitive::SurfaceBlob {
            pos,
            radius: r,
            color,
            alpha,
            ..
        } => {
            let dark = lerp_color(color, pal.bg_input, 0.45);
            let fill = Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), alpha);
            let rim = Color32::from_rgba_unmultiplied(
                dark.r(),
                dark.g(),
                dark.b(),
                (alpha / 2).max(40),
            );
            painter.circle_filled(pos, r + 1.0, rim);
            painter.circle_filled(pos, r, fill);
            if r >= 5.0 {
                let hi = lerp_color(color, Color32::WHITE, 0.35);
                let spec = Color32::from_rgba_unmultiplied(
                    hi.r(),
                    hi.g(),
                    hi.b(),
                    (alpha / 3).max(30),
                );
                painter.circle_filled(pos + vec2(-r * 0.25, -r * 0.25), r * 0.48, spec);
            }
        }
    };

    if let Some(ref sm) = prepared_mesh {
        if state.surface_translucent {
            emit_mesh_pass(&sm.back_tris, &sm.positions, Some(52));
            for prim in primitives {
                draw_single_prim(prim);
            }
            emit_mesh_pass(&sm.front_tris, &sm.positions, None);
        } else {
            // Interleave opaque front triangles and ligand primitives by depth so ligands inside cavities stay visible
            let mut mesh_batch = egui::Mesh::default();
            let mut ti = 0_usize;
            let mut pi = 0_usize;
            while ti < sm.front_tris.len() || pi < primitives.len() {
                let take_tri = match (sm.front_tris.get(ti), primitives.get(pi)) {
                    (Some((tz, _)), Some(p)) => {
                        let pz = match p {
                            DrawPrimitive::Segment { depth, .. }
                            | DrawPrimitive::Sphere { depth, .. }
                            | DrawPrimitive::SurfaceBlob { depth, .. } => *depth,
                        };
                        *tz <= pz
                    }
                    (Some(_), None) => true,
                    (None, _) => false,
                };
                if take_tri {
                    let (_, [a, b, c]) = sm.front_tris[ti];
                    let base_idx = mesh_batch.vertices.len() as u32;
                    for idx in [a as usize, b as usize, c as usize] {
                        let (pos, _, rgb, _, _) = sm.positions[idx];
                        mesh_batch.colored_vertex(pos, rgb);
                    }
                    mesh_batch.add_triangle(base_idx, base_idx + 1, base_idx + 2);
                    ti += 1;
                } else {
                    if !mesh_batch.indices.is_empty() {
                        painter.add(Shape::mesh(std::mem::take(&mut mesh_batch)));
                    }
                    let prim = std::mem::replace(
                        &mut primitives[pi],
                        DrawPrimitive::Sphere {
                            depth: 0.0,
                            pos: Pos2::ZERO,
                            radius: 0.0,
                            color: Color32::TRANSPARENT,
                            hovered: false,
                        },
                    );
                    draw_single_prim(prim);
                    pi += 1;
                }
            }
            if !mesh_batch.indices.is_empty() {
                painter.add(Shape::mesh(mesh_batch));
            }
        }
    } else {
        for prim in primitives {
            draw_single_prim(prim);
        }
    }

    if let Some(bs) = box_spec {
        let cx = bs.center[0] - data.centroid[0];
        let cy = bs.center[1] - data.centroid[1];
        let cz = bs.center[2] - data.centroid[2];
        let hx = (bs.size[0] * 0.5).max(0.5);
        let hy = (bs.size[1] * 0.5).max(0.5);
        let hz = (bs.size[2] * 0.5).max(0.5);

        let mut corners = Vec::with_capacity(8);
        for bit in 0..8 {
            let sx = if (bit & 1) == 0 { -hx } else { hx };
            let sy = if (bit & 2) == 0 { -hy } else { hy };
            let sz = if (bit & 4) == 0 { -hz } else { hz };
            corners.push(project(cx + sx, cy + sy, cz + sz));
        }

        const FACES: [[usize; 4]; 6] = [
            [0, 1, 3, 2], // -Z
            [4, 5, 7, 6], // +Z
            [0, 1, 5, 4], // -Y
            [2, 3, 7, 6], // +Y
            [0, 2, 6, 4], // -X
            [1, 3, 7, 5], // +X
        ];
        let mut sorted_faces: Vec<(f32, [usize; 4])> = FACES
            .iter()
            .map(|&f| {
                let z = (corners[f[0]].1 + corners[f[1]].1 + corners[f[2]].1 + corners[f[3]].1)
                    * 0.25;
                (z, f)
            })
            .collect();
        sorted_faces.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));

        let face_col = Color32::from_rgba_unmultiplied(0x14, 0xB8, 0xA6, 26);
        let mut face_mesh = egui::Mesh::default();
        for (_, [a, b, c, d]) in sorted_faces {
            let base = face_mesh.vertices.len() as u32;
            for idx in [a, b, c, d] {
                face_mesh.colored_vertex(corners[idx].0, face_col);
            }
            face_mesh.add_triangle(base, base + 1, base + 2);
            face_mesh.add_triangle(base, base + 2, base + 3);
        }
        painter.add(Shape::mesh(face_mesh));

        const EDGES: [(usize, usize); 12] = [
            (0, 1),
            (2, 3),
            (4, 5),
            (6, 7),
            (0, 2),
            (1, 3),
            (4, 6),
            (5, 7),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        let (box_center_px, box_center_rz, _) = project(cx, cy, cz);
        let mut sorted_edges: Vec<(f32, usize, usize)> = EDGES
            .iter()
            .map(|&(a, b)| ((corners[a].1 + corners[b].1) * 0.5, a, b))
            .collect();
        sorted_edges.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));
        for (ez, a, b) in sorted_edges {
            let is_front = ez >= box_center_rz;
            let (stroke_w, col) = if is_front {
                (2.0_f32, Color32::from_rgb(0x2D, 0xD4, 0xBF))
            } else {
                (
                    1.3_f32,
                    Color32::from_rgba_unmultiplied(0x14, 0xB8, 0xA6, 150),
                )
            };
            painter.line_segment([corners[a].0, corners[b].0], Stroke::new(stroke_w, col));
        }

        // Draw orientation axis stubs (+X/+Y/+Z) from box center so slider signs are obvious
        let axis_len = hx.min(hy).min(hz).clamp(3.0, 9.0);
        for (dx, dy, dz, col, lbl) in [
            (axis_len, 0.0, 0.0, Color32::from_rgb(0xF8, 0x71, 0x71), "+X"),
            (0.0, axis_len, 0.0, Color32::from_rgb(0x4A, 0xDE, 0x80), "+Y"),
            (0.0, 0.0, axis_len, Color32::from_rgb(0x60, 0xA5, 0xFA), "+Z"),
        ] {
            let (end_px, _, _) = project(cx + dx, cy + dy, cz + dz);
            painter.line_segment([box_center_px, end_px], Stroke::new(1.5_f32, col));
            painter.text(
                end_px + vec2(3.0, -3.0),
                Align2::LEFT_BOTTOM,
                lbl,
                FontId::proportional(10.0),
                col,
            );
        }

        painter.circle_filled(box_center_px, 4.0, Color32::from_rgb(0x2D, 0xD4, 0xBF));
        painter.circle_stroke(
            box_center_px,
            7.0,
            Stroke::new(1.5_f32, Color32::from_rgba_unmultiplied(0xFF, 0xFF, 0xFF, 210)),
        );
    }

    if let Some(hi) = hovered_idx {
        if let Some(cand) = hover_candidates.get(hi) {
            if !cand.kind_lig && state.style == StructureStyle::Ribbon {
                painter.circle_stroke(cand.screen, 5.5, Stroke::new(1.5_f32, pal.ink));
            }
            let badge_pos = pos2(rect.left() + 10.0, rect.bottom() - 28.0);
            let galley = painter.layout_no_wrap(
                cand.label.clone(),
                FontId::proportional(11.5),
                pal.ink,
            );
            let bg_rect = Rect::from_min_size(
                badge_pos,
                galley.size() + vec2(14.0, 8.0),
            );
            painter.rect(
                bg_rect,
                CornerRadius::same(5),
                pal.bg_panel,
                Stroke::new(1.0_f32, pal.border_strong),
                egui::StrokeKind::Inside,
            );
            painter.galley(badge_pos + vec2(7.0, 4.0), galley, pal.ink);
        }
    }

    if state.color_mode == StructureColorMode::Hydrophobicity {
        let mut x_off = rect.left() + 10.0;
        let y_pos = rect.top() + 12.0;
        for (col, label) in [
            (Color32::from_rgb(0x38, 0xBD, 0xF8), "Polar"),
            (Color32::from_rgb(0xCB, 0xD5, 0xE1), "Neutral"),
            (Color32::from_rgb(0xF5, 0x9E, 0x0B), "Hydrophobic"),
        ] {
            painter.circle_filled(pos2(x_off + 5.0, y_pos + 5.0), 4.5, col);
            let galley = painter.layout_no_wrap(
                label.to_string(),
                FontId::proportional(11.0),
                pal.ink_secondary,
            );
            let step = galley.size().x + 22.0;
            painter.galley(pos2(x_off + 13.0, y_pos - 1.5), galley, pal.ink_secondary);
            x_off += step;
        }
    } else if state.color_mode == StructureColorMode::ByChain && !data.chains.is_empty() {
        let mut x_off = rect.left() + 10.0;
        let y_pos = rect.top() + 12.0;
        for (idx, ch) in data.chains.iter().take(6).enumerate() {
            let col = chain_palette_color(idx);
            painter.circle_filled(pos2(x_off + 5.0, y_pos + 5.0), 4.5, col);
            let galley = painter.layout_no_wrap(
                format!("Chain {}", ch.id),
                FontId::proportional(11.0),
                pal.ink_secondary,
            );
            let step = galley.size().x + 22.0;
            painter.galley(pos2(x_off + 13.0, y_pos - 1.5), galley, pal.ink_secondary);
            x_off += step;
        }
    }

    let hint_text = if box_spec.is_some() {
        "Click residue/ligand to center box · Drag to orbit · Scroll to zoom"
    } else {
        "Drag to orbit · Scroll to zoom · Double-click to reset"
    };
    painter.text(
        pos2(rect.right() - 10.0, rect.bottom() - 10.0),
        Align2::RIGHT_BOTTOM,
        hint_text,
        FontId::proportional(11.0),
        pal.ink_secondary,
    );
    pick_result
}

fn clustal_color(ch: char) -> Color32 {
    match ch.to_ascii_uppercase() {
        '-' | '.' | ' ' => Color32::from_rgb(0x47, 0x55, 0x69),
        // Hydrophobic
        'A' | 'I' | 'L' | 'M' | 'F' | 'W' | 'V' => Color32::from_rgb(0x4F, 0x8F, 0xE6),
        // Positive (Basic)
        'K' | 'R' => Color32::from_rgb(0xE0, 0x52, 0x52),
        // Negative (Acidic)
        'D' | 'E' => Color32::from_rgb(0xC0, 0x4E, 0xC9),
        // Polar uncharged
        'N' | 'Q' | 'S' | 'T' => Color32::from_rgb(0x34, 0xA8, 0x53),
        // Cysteine
        'C' => Color32::from_rgb(0xEA, 0x89, 0x9A),
        // Glycine
        'G' => Color32::from_rgb(0xE6, 0x91, 0x38),
        // Proline
        'P' => Color32::from_rgb(0xD4, 0xC2, 0x3B),
        // Aromatic / Histidine
        'H' | 'Y' => Color32::from_rgb(0x2B, 0xA6, 0xA8),
        _ => Color32::from_rgb(0x64, 0x74, 0x8B),
    }
}

fn hydrophobicity_color(ch: char) -> Color32 {
    // Normalized Kyte-Doolittle hydrophobicity [-4.5..+4.5] -> [0..1]
    let norm = match ch.to_ascii_uppercase() {
        'I' => Some(1.00),
        'V' => Some(0.97),
        'L' => Some(0.92),
        'F' => Some(0.81),
        'C' => Some(0.78),
        'M' => Some(0.71),
        'A' => Some(0.70),
        'G' => Some(0.46),
        'T' => Some(0.42),
        'W' => Some(0.40),
        'S' => Some(0.41),
        'Y' => Some(0.36),
        'P' => Some(0.32),
        'H' => Some(0.14),
        'E' | 'Q' | 'D' | 'N' => Some(0.11),
        'K' => Some(0.07),
        'R' => Some(0.00),
        _ => None,
    };
    match norm {
        Some(t) => lerp_color(
            Color32::from_rgb(0x25, 0x63, 0xEB),
            Color32::from_rgb(0xEF, 0x44, 0x44),
            t,
        ),
        None => Color32::from_rgb(0x47, 0x55, 0x69),
    }
}

fn contrast_ink(bg: Color32) -> Color32 {
    let lum = 0.299 * bg.r() as f32 + 0.587 * bg.g() as f32 + 0.114 * bg.b() as f32;
    if lum > 152.0 {
        Color32::from_rgb(0x0F, 0x17, 0x2A)
    } else {
        Color32::from_rgb(0xF8, 0xFA, 0xFC)
    }
}

fn semibold_font(ctx: &egui::Context, size: f32) -> FontId {
    let has_semi = ctx.fonts(|f| {
        f.definitions()
            .families
            .contains_key(&egui::FontFamily::Name("semibold".into()))
    });
    if has_semi {
        FontId::new(size, egui::FontFamily::Name("semibold".into()))
    } else {
        FontId::proportional(size)
    }
}

fn fit_text_ellipsis(painter: &egui::Painter, text: &str, font: &FontId, max_w: f32) -> String {
    if max_w <= 12.0 || text.is_empty() {
        return String::new();
    }
    let full = painter.layout_no_wrap(text.to_string(), font.clone(), Color32::WHITE);
    if full.size().x <= max_w {
        return text.to_string();
    }
    let chars: Vec<char> = text.chars().collect();
    let mut lo = 0usize;
    let mut hi = chars.len();
    while lo < hi {
        let mid = (lo + hi + 1) / 2;
        let cand: String = chars[..mid].iter().collect::<String>() + "…";
        let g = painter.layout_no_wrap(cand, font.clone(), Color32::WHITE);
        if g.size().x <= max_w {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    if lo == 0 {
        "…".to_string()
    } else {
        chars[..lo].iter().collect::<String>() + "…"
    }
}

fn aa_three_letter(ch: char) -> &'static str {
    match ch.to_ascii_uppercase() {
        'A' => "Ala",
        'R' => "Arg",
        'N' => "Asn",
        'D' => "Asp",
        'C' => "Cys",
        'Q' => "Gln",
        'E' => "Glu",
        'G' => "Gly",
        'H' => "His",
        'I' => "Ile",
        'L' => "Leu",
        'K' => "Lys",
        'M' => "Met",
        'F' => "Phe",
        'P' => "Pro",
        'S' => "Ser",
        'T' => "Thr",
        'W' => "Trp",
        'Y' => "Tyr",
        'V' => "Val",
        '-' | '.' => "Gap",
        _ => "Res",
    }
}

fn seq_identity_to_ref_pct(ref_seq: &str, seq: &str) -> f32 {
    let mut matches = 0usize;
    let mut compared = 0usize;
    for (a, b) in ref_seq.bytes().zip(seq.bytes()) {
        let ca = (a as char).to_ascii_uppercase();
        let cb = (b as char).to_ascii_uppercase();
        if (ca == '-' || ca == '.') && (cb == '-' || cb == '.') {
            continue;
        }
        compared += 1;
        if ca == cb && ca != '-' && ca != '.' {
            matches += 1;
        }
    }
    if compared == 0 {
        0.0
    } else {
        (matches as f32 / compared as f32) * 100.0
    }
}

fn ungapped_seq_metrics(seq: &str) -> (String, bool, f32) {
    let mut clean = String::with_capacity(seq.len());
    let mut nuc_count = 0usize;
    let mut gc_count = 0usize;
    let mut total_mass_da = 0.0_f32;
    for ch in seq.chars() {
        if ch == '-' || ch == '.' || ch.is_whitespace() {
            continue;
        }
        let up = ch.to_ascii_uppercase();
        clean.push(up);
        if matches!(up, 'A' | 'C' | 'G' | 'T' | 'U' | 'N') {
            nuc_count += 1;
            if up == 'G' || up == 'C' {
                gc_count += 1;
            }
        }
        total_mass_da += match up {
            'G' => 57.05,
            'A' => 71.08,
            'S' => 87.08,
            'P' => 97.12,
            'V' => 99.13,
            'T' => 101.11,
            'C' => 103.14,
            'I' | 'L' => 113.16,
            'N' => 114.10,
            'D' => 115.09,
            'Q' => 128.13,
            'K' => 128.17,
            'E' => 129.12,
            'M' => 131.20,
            'H' => 137.14,
            'F' => 147.18,
            'R' => 156.19,
            'Y' => 163.18,
            'W' => 186.21,
            _ => 110.0,
        };
    }
    let len = clean.len();
    let is_nuc = len >= 8 && (nuc_count as f32 / len as f32) > 0.92;
    if is_nuc {
        let gc_pct = if len > 0 {
            (gc_count as f32 / len as f32) * 100.0
        } else {
            0.0
        };
        (clean, true, gc_pct)
    } else {
        let kda = if len > 0 { (total_mass_da + 18.02) / 1000.0 } else { 0.0 };
        (clean, false, kda)
    }
}

/// Find motif occurrences (`X` matches any residue) across ungapped sequence positions,
/// returning a boolean mask indexed by original alignment column indices.
fn motif_column_mask(seq: &str, motif: &str) -> Vec<bool> {
    let pat: Vec<char> = motif
        .trim()
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .map(|c| c.to_ascii_uppercase())
        .collect();
    let mut mask = vec![false; seq.len()];
    if pat.len() < 2 {
        return mask;
    }
    let mut ug_chars = Vec::new();
    let mut ug_to_col = Vec::new();
    for (col_i, ch) in seq.chars().enumerate() {
        if ch != '-' && ch != '.' && !ch.is_whitespace() {
            ug_chars.push(ch.to_ascii_uppercase());
            ug_to_col.push(col_i);
        }
    }
    if ug_chars.len() < pat.len() {
        return mask;
    }
    for start in 0..=(ug_chars.len() - pat.len()) {
        if (0..pat.len()).all(|k| pat[k] == 'X' || ug_chars[start + k] == pat[k]) {
            for k in 0..pat.len() {
                mask[ug_to_col[start + k]] = true;
            }
        }
    }
    mask
}

fn clustal_symbol_at_col(sequences: &[&crate::models::AlignmentSeq], col: usize) -> char {
    let mut counts = [0u32; 26];
    let mut total = 0u32;
    for s in sequences {
        let ch = s.seq.as_bytes().get(col).copied().unwrap_or(b'-') as char;
        let up = ch.to_ascii_uppercase();
        if up.is_ascii_alphabetic() {
            counts[(up as u8 - b'A') as usize] += 1;
            total += 1;
        }
    }
    if total == 0 || sequences.len() < 2 {
        return ' ';
    }
    if counts.iter().any(|&c| c == sequences.len() as u32) {
        return '*';
    }
    let strong_groups: &[&[u8]] = &[
        b"STA", b"NEQK", b"NHQK", b"NDEQ", b"QHRK", b"MILV", b"MILF", b"HY", b"FYW",
    ];
    let weak_groups: &[&[u8]] = &[
        b"CSA", b"ATV", b"SAG", b"STNK", b"STPA", b"SGND", b"SNDEQK", b"NDEQHK", b"NEQHRK",
        b"FVLIM", b"HFY",
    ];
    let present: Vec<u8> = (0..26)
        .filter(|&i| counts[i] > 0)
        .map(|i| b'A' + i as u8)
        .collect();
    if total == sequences.len() as u32
        && strong_groups
            .iter()
            .any(|grp| present.iter().all(|aa| grp.contains(aa)))
    {
        return ':';
    }
    if total == sequences.len() as u32
        && weak_groups
            .iter()
            .any(|grp| present.iter().all(|aa| grp.contains(aa)))
    {
        return '.';
    }
    ' '
}

pub fn draw_alignment_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &AlignmentData,
    state: &mut AlignmentViewState,
) -> bool {
    let mut wants_raw = false;
    let multi_seq = data.sequences.len() > 1;
    let is_msa = data.is_aligned && multi_seq;

    let effective_mode = match state.layout_mode {
        SequenceLayoutMode::Auto => {
            if is_msa {
                SequenceLayoutMode::Matrix
            } else {
                SequenceLayoutMode::FastaCards
            }
        }
        other => other,
    };

    if !is_msa && state.color_scheme == AlignmentColorScheme::Conservation {
        state.color_scheme = AlignmentColorScheme::ClustalMega;
    }
    if !multi_seq && state.color_scheme == AlignmentColorScheme::IdentityToRef {
        state.color_scheme = AlignmentColorScheme::ClustalMega;
    }

    // Toolbar Row 1: Layout mode, Color scheme, Zoom slider bar, Stats summary
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "aln_view", |ui| {
            ui.label(RichText::new("View:").size(11.5).color(pal.ink_secondary));
            if ui
                .selectable_label(effective_mode == SequenceLayoutMode::Matrix, "Matrix")
                .clicked()
            {
                state.layout_mode = SequenceLayoutMode::Matrix;
            }
            if is_msa
                && ui
                    .selectable_label(
                        effective_mode == SequenceLayoutMode::WrappedBlocks,
                        "Wrapped",
                    )
                    .on_hover_text(
                        "Wrap wide alignments into stacked Clustal-style column blocks (all sequences shown per block).",
                    )
                    .clicked()
            {
                state.layout_mode = SequenceLayoutMode::WrappedBlocks;
            }
            if ui
                .selectable_label(
                    effective_mode == SequenceLayoutMode::FastaCards,
                    "FASTA Cards",
                )
                .clicked()
            {
                state.layout_mode = SequenceLayoutMode::FastaCards;
            }
            if ui.small_button("Raw text").clicked() {
                wants_raw = true;
            }
        });

        toolbar_group(ui, pal, "aln_color", |ui| {
            ui.label(RichText::new("Color:").size(11.5).color(pal.ink_secondary));
            ui.selectable_value(
                &mut state.color_scheme,
                AlignmentColorScheme::ClustalMega,
                "ClustalX",
            );
            if multi_seq {
                ui.selectable_value(
                    &mut state.color_scheme,
                    AlignmentColorScheme::IdentityToRef,
                    "vs Ref",
                )
                .on_hover_text("Dim residues matching the first reference sequence; highlight substitutions in full ClustalX colors.");
            }
            ui.selectable_value(
                &mut state.color_scheme,
                AlignmentColorScheme::Hydrophobicity,
                "Hydropathy",
            );
            if is_msa {
                ui.selectable_value(
                    &mut state.color_scheme,
                    AlignmentColorScheme::Conservation,
                    "Conservation",
                );
            }
        });

        toolbar_group(ui, pal, "aln_zoom", |ui| {
            ui.label(RichText::new("Zoom:").size(11.5).color(pal.ink_secondary));
            ui.add_sized(
                [108.0, 18.0],
                egui::Slider::new(&mut state.cell_w, 6.0..=24.0).show_value(false),
            );
            let zoom_pct = ((state.cell_w / 13.0) * 100.0).round() as u32;
            ui.label(
                RichText::new(format!("{zoom_pct}%"))
                    .monospace()
                    .size(11.0)
                    .color(pal.ink_secondary),
            );
        });

        toolbar_stat_group(ui, "aln_stats", |ui| {
            let mut summary = format!(
                "{} seq{} · {} {}",
                data.total_sequences,
                if data.total_sequences == 1 { "" } else { "s" },
                data.total_columns,
                if is_msa { "cols · Aligned" } else { "res" }
            );
            if data.truncated_seqs || data.truncated_cols {
                summary.push_str(&format!(
                    " (showing {}×{})",
                    data.sequences.len(),
                    data.consensus.len()
                ));
            }
            ui.label(RichText::new(summary).size(11.5).color(pal.ink_secondary));
        });
    });

    ui.add_space(4.0);

    // Toolbar Row 2: Live ID/Description Filter + Motif Highlighter
    let q_trim = state.search_query.trim().to_string();
    let q_lower = q_trim.to_ascii_lowercase();
    let is_motif_query = q_trim.len() >= 2 && q_trim.chars().all(|c| c.is_ascii_alphabetic());

    // Match sequences by ID/description, or by motif presence when query is alphabetic.
    let mut visible_indices: Vec<usize> = Vec::with_capacity(data.sequences.len());
    let mut motif_masks: Vec<Vec<bool>> = Vec::with_capacity(data.sequences.len());
    let mut motif_hit_count = 0usize;

    for (idx, seq) in data.sequences.iter().enumerate() {
        let mask = if is_motif_query {
            motif_column_mask(&seq.seq, &q_trim)
        } else {
            Vec::new()
        };
        let has_motif = mask.iter().any(|&m| m);
        if has_motif {
            motif_hit_count += 1;
        }
        let id_match = q_lower.is_empty()
            || seq.id.to_ascii_lowercase().contains(&q_lower)
            || seq.description.to_ascii_lowercase().contains(&q_lower);
        if q_lower.is_empty()
            || id_match
            || has_motif
            || (state.color_scheme == AlignmentColorScheme::IdentityToRef && idx == 0)
        {
            visible_indices.push(idx);
        }
        motif_masks.push(mask);
    }

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "aln_find", |ui| {
            ui.label(RichText::new("Find:").size(11.5).color(pal.ink_secondary));
            ui.add(
                egui::TextEdit::singleline(&mut state.search_query)
                    .hint_text("Filter ID, protein name, or motif (e.g. GXSXG)…")
                    .desired_width(240.0),
            );
            if !state.search_query.is_empty() && ui.small_button("×").clicked() {
                state.search_query.clear();
            }
        });
        if !q_lower.is_empty() {
            toolbar_stat_group(ui, "aln_find_status", |ui| {
                let status_txt = if is_motif_query && motif_hit_count > 0 {
                    format!(
                        "{motif_hit_count} seq(s) match motif '{}'",
                        q_trim.to_ascii_uppercase()
                    )
                } else {
                    format!(
                        "Showing {} of {} sequence(s)",
                        visible_indices.len(),
                        data.sequences.len()
                    )
                };
                ui.label(RichText::new(status_txt).size(11.0).color(pal.accent_ink));
            });
        }
    });

    ui.add_space(6.0);

    // Ctrl + Mouse Wheel smooth zoom inside viewer
    if ui.ctx().input(|i| i.modifiers.ctrl) {
        let scroll_y = ui.ctx().input(|i| i.smooth_scroll_delta.y);
        if scroll_y.abs() > 0.1 {
            state.cell_w = (state.cell_w + scroll_y * 0.04).clamp(6.0, 24.0);
        }
    }

    match effective_mode {
        SequenceLayoutMode::FastaCards => {
            draw_fasta_cards(ui, pal, data, &visible_indices, state, is_motif_query, &q_trim);
        }
        SequenceLayoutMode::WrappedBlocks => {
            draw_alignment_wrapped_blocks(
                ui,
                pal,
                data,
                &visible_indices,
                &motif_masks,
                state,
            );
        }
        SequenceLayoutMode::Matrix | SequenceLayoutMode::Auto => {
            draw_alignment_matrix(
                ui,
                pal,
                data,
                is_msa,
                &visible_indices,
                &motif_masks,
                state,
            );
        }
    }
    wants_raw
}

fn draw_fasta_cards(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &AlignmentData,
    visible_indices: &[usize],
    state: &AlignmentViewState,
    is_motif_query: bool,
    motif_query: &str,
) {
    let avail = ui.available_size();
    let max_h = if avail.y.is_finite() {
        (avail.y - 8.0).max(160.0)
    } else {
        420.0
    };
    let card_w = if avail.x.is_finite() {
        (avail.x - 16.0).max(240.0)
    } else {
        640.0
    };
    let mono_sz = (state.cell_w * 0.96).clamp(10.0, 17.0);
    let block_len = 10usize;
    let blocks_per_line = if card_w >= 820.0 {
        6
    } else if card_w >= 560.0 {
        5
    } else {
        3
    };
    let line_len = block_len * blocks_per_line;
    let mut copy_fasta: Option<String> = None;

    egui::ScrollArea::vertical()
        .max_height(max_h)
        .auto_shrink([false, false])
        .show(ui, |ui| {
            if visible_indices.is_empty() {
                ui.label(
                    RichText::new("No sequences match the current search filter.")
                        .size(12.5)
                        .color(pal.ink_secondary),
                );
                return;
            }
            for &seq_idx in visible_indices {
                let entry = &data.sequences[seq_idx];
                let (clean_seq, is_nuc, metric_val) = ungapped_seq_metrics(&entry.seq);
                let res_len = clean_seq.len();
                let stat_pill = if is_nuc {
                    format!("{res_len} nt · {metric_val:.1}% GC")
                } else {
                    format!("{res_len} aa · ~{metric_val:.1} kDa")
                };
                let motif_mask = if is_motif_query {
                    motif_column_mask(&clean_seq, motif_query)
                } else {
                    Vec::new()
                };

                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .stroke(Stroke::new(1.0_f32, pal.border))
                    .corner_radius(6)
                    .inner_margin(Margin::same(10))
                    .show(ui, |ui| {
                        ui.set_max_width(card_w);
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = vec2(6.0, 4.0);
                            egui::Frame::new()
                                .fill(pal.accent_dim)
                                .corner_radius(4)
                                .inner_margin(Margin::symmetric(6, 2))
                                .show(ui, |ui| {
                                    ui.label(
                                        RichText::new(format!("#{}", seq_idx + 1))
                                            .monospace()
                                            .size(11.0)
                                            .color(pal.accent_ink),
                                    );
                                });
                            ui.label(
                                RichText::new(&entry.id)
                                    .font(semibold_font(ui.ctx(), 13.0))
                                    .color(pal.ink),
                            );
                            if !entry.description.is_empty() {
                                ui.label(
                                    RichText::new(&entry.description)
                                        .size(11.5)
                                        .color(pal.ink_secondary),
                                );
                            }
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("Copy FASTA").clicked() {
                                    let hdr = if entry.description.is_empty() {
                                        entry.id.clone()
                                    } else {
                                        format!("{} {}", entry.id, entry.description)
                                    };
                                    let mut body = String::new();
                                    for chunk in clean_seq.as_bytes().chunks(80) {
                                        if let Ok(s) = std::str::from_utf8(chunk) {
                                            body.push_str(s);
                                            body.push('\n');
                                        }
                                    }
                                    copy_fasta = Some(format!(">{hdr}\n{body}"));
                                }
                                egui::Frame::new()
                                    .fill(pal.bg_surface)
                                    .stroke(Stroke::new(1.0_f32, pal.border))
                                    .corner_radius(4)
                                    .inner_margin(Margin::symmetric(6, 2))
                                    .show(ui, |ui| {
                                        ui.label(
                                            RichText::new(stat_pill)
                                                .monospace()
                                                .size(10.5)
                                                .color(pal.node_port_ink),
                                        );
                                    });
                            });
                        });

                        ui.add_space(6.0);
                        egui::Frame::new()
                            .fill(pal.bg_input)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(5)
                            .inner_margin(Margin::same(8))
                            .show(ui, |ui| {
                                let char_adv = (mono_sz * 0.64).max(7.0);
                                let line_h = (mono_sz + 6.0).max(16.0);
                                let num_lines = clean_seq.len().div_ceil(line_len).max(1);
                                let block_gap = (char_adv * 0.9).max(6.0);
                                let prefix_w = 54.0;
                                let total_w = (prefix_w
                                    + (line_len as f32) * char_adv
                                    + (blocks_per_line as f32) * block_gap
                                    + 12.0)
                                    .min(card_w - 22.0)
                                    .max(200.0);
                                let (rect, _) = ui.allocate_exact_size(
                                    vec2(total_w, num_lines as f32 * line_h),
                                    Sense::hover(),
                                );
                                let p = ui.painter_at(rect);
                                let num_font = FontId::monospace((mono_sz - 1.5).max(9.0));
                                let seq_font = FontId::monospace(mono_sz);
                                let bytes = clean_seq.as_bytes();

                                for li in 0..num_lines {
                                    let start = li * line_len;
                                    let end = (start + line_len).min(bytes.len());
                                    let y_mid = rect.top() + (li as f32 + 0.5) * line_h;
                                    p.text(
                                        pos2(rect.left() + prefix_w - 10.0, y_mid),
                                        Align2::RIGHT_CENTER,
                                        format!("{}", start + 1),
                                        num_font.clone(),
                                        pal.ink_secondary,
                                    );
                                    for (offset, ci) in (start..end).enumerate() {
                                        let blk = offset / block_len;
                                        let ch = bytes[ci] as char;
                                        let x = rect.left()
                                            + prefix_w
                                            + (offset as f32) * char_adv
                                            + (blk as f32) * block_gap;
                                        let is_hit =
                                            motif_mask.get(ci).copied().unwrap_or(false);
                                        let mut glyph_col = match state.color_scheme {
                                            AlignmentColorScheme::Hydrophobicity => {
                                                hydrophobicity_color(ch)
                                            }
                                            AlignmentColorScheme::IdentityToRef if seq_idx > 0 => {
                                                let rch = data.sequences[0]
                                                    .seq
                                                    .chars()
                                                    .filter(|c| *c != '-' && *c != '.')
                                                    .nth(ci)
                                                    .unwrap_or('-');
                                                if ch == rch.to_ascii_uppercase() {
                                                    pal.ink_secondary
                                                } else {
                                                    clustal_color(ch)
                                                }
                                            }
                                            _ => clustal_color(ch),
                                        };
                                        if is_hit {
                                            let hi_rect = Rect::from_min_size(
                                                pos2(x - 1.0, y_mid - line_h * 0.42),
                                                vec2(char_adv + 1.0, line_h * 0.84),
                                            );
                                            p.rect_filled(
                                                hi_rect,
                                                2.0,
                                                Color32::from_rgb(0xF5, 0x9E, 0x0B)
                                                    .gamma_multiply(0.35),
                                            );
                                            p.rect_stroke(
                                                hi_rect,
                                                2.0,
                                                Stroke::new(
                                                    1.0_f32,
                                                    Color32::from_rgb(0xF5, 0x9E, 0x0B),
                                                ),
                                                egui::StrokeKind::Inside,
                                            );
                                            glyph_col = pal.ink;
                                        }
                                        p.text(
                                            pos2(x + char_adv * 0.45, y_mid),
                                            Align2::CENTER_CENTER,
                                            ch,
                                            seq_font.clone(),
                                            glyph_col,
                                        );
                                    }
                                }
                            });
                    });
                ui.add_space(8.0);
            }
        });

    if let Some(txt) = copy_fasta {
        ui.ctx().copy_text(txt);
    }
}

fn draw_alignment_wrapped_blocks(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &AlignmentData,
    visible_indices: &[usize],
    motif_masks: &[Vec<bool>],
    state: &AlignmentViewState,
) {
    let avail = ui.available_size();
    let max_h = if avail.y.is_finite() {
        (avail.y - 28.0).max(160.0)
    } else {
        420.0
    };
    let avail_w = if avail.x.is_finite() {
        avail.x.max(300.0)
    } else {
        700.0
    };
    let cell_w = state.cell_w;
    let id_w = 170.0_f32;
    let end_w = 46.0_f32;
    let cols_per_block = (((avail_w - id_w - end_w - 32.0) / cell_w).floor() as usize)
        .clamp(20, 80);
    let total_cols = data.consensus.len().max(1);
    let num_blocks = total_cols.div_ceil(cols_per_block);
    let row_h = (cell_w + 5.0).clamp(15.0, 22.0);
    let mono_font = FontId::monospace((cell_w - 2.0).clamp(8.5, 13.0));
    let id_font = FontId::monospace(11.0);
    let show_letters = cell_w >= 9.0;
    let visible_refs: Vec<&crate::models::AlignmentSeq> =
        visible_indices.iter().map(|&i| &data.sequences[i]).collect();

    egui::Frame::new()
        .fill(pal.bg_input)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .inner_margin(Margin::same(8))
        .show(ui, |ui| {
            egui::ScrollArea::vertical()
                .max_height(max_h)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    for b in 0..num_blocks {
                        let c0 = b * cols_per_block;
                        let c1 = (c0 + cols_per_block).min(total_cols);
                        let span = c1 - c0;
                        let block_h = 20.0 + (visible_indices.len() as f32 + 1.0) * row_h + 12.0;
                        let block_w = (id_w + span as f32 * cell_w + end_w + 8.0).max(220.0);
                        let (rect, _) =
                            ui.allocate_exact_size(vec2(block_w, block_h), Sense::hover());
                        let p = ui.painter_at(rect);

                        p.text(
                            pos2(rect.left() + 4.0, rect.top() + 2.0),
                            Align2::LEFT_TOP,
                            format!(
                                "Block {}/{} · Cols {}–{} ({} seqs)",
                                b + 1,
                                num_blocks,
                                c0 + 1,
                                c1,
                                visible_indices.len()
                            ),
                            FontId::proportional(10.0),
                            pal.accent_ink,
                        );

                        // Ruler header
                        for c in c0..c1 {
                            let col_num = c + 1;
                            if col_num == c0 + 1 || col_num % 10 == 0 {
                                let x = rect.left() + id_w + (c - c0) as f32 * cell_w;
                                p.text(
                                    pos2(x + 2.0, rect.top() + 2.0),
                                    Align2::LEFT_TOP,
                                    col_num.to_string(),
                                    FontId::monospace(9.5),
                                    pal.ink_secondary,
                                );
                            }
                        }

                        // Rows
                        let ref_bytes = data
                            .sequences
                            .first()
                            .map(|s| s.seq.as_bytes())
                            .unwrap_or(&[]);
                        for (row_pos, &seq_idx) in visible_indices.iter().enumerate() {
                            let entry = &data.sequences[seq_idx];
                            let y = rect.top() + 18.0 + row_pos as f32 * row_h;
                            let fitted_id = fit_text_ellipsis(&p, &entry.id, &id_font, id_w - 10.0);
                            p.text(
                                pos2(rect.left() + 4.0, y + row_h * 0.5),
                                Align2::LEFT_CENTER,
                                fitted_id,
                                id_font.clone(),
                                if seq_idx == 0 { pal.accent_ink } else { pal.ink },
                            );

                            let seq_bytes = entry.seq.as_bytes();
                            let ug_so_far: usize = seq_bytes[..c1.min(seq_bytes.len())]
                                .iter()
                                .filter(|&&ch| ch != b'-' && ch != b'.' && ch != b' ')
                                .count();
                            for c in c0..c1 {
                                let ch = seq_bytes.get(c).copied().unwrap_or(b'-') as char;
                                let is_gap = ch == '-' || ch == '.' || ch == ' ';
                                let ref_ch = ref_bytes.get(c).copied().unwrap_or(b'-') as char;
                                let same_as_ref = seq_idx > 0
                                    && !is_gap
                                    && ch.eq_ignore_ascii_case(&ref_ch);
                                let fill = if is_gap {
                                    pal.bg_input
                                } else {
                                    match state.color_scheme {
                                        AlignmentColorScheme::ClustalMega => clustal_color(ch),
                                        AlignmentColorScheme::IdentityToRef => {
                                            if same_as_ref {
                                                pal.bg_surface
                                            } else {
                                                clustal_color(ch)
                                            }
                                        }
                                        AlignmentColorScheme::Hydrophobicity => {
                                            hydrophobicity_color(ch)
                                        }
                                        AlignmentColorScheme::Conservation => {
                                            let sc = data.conservation.get(c).copied().unwrap_or(0.0);
                                            lerp_color(pal.bg_surface, pal.accent, sc)
                                        }
                                    }
                                };
                                let crect = Rect::from_min_size(
                                    pos2(rect.left() + id_w + (c - c0) as f32 * cell_w, y),
                                    vec2(cell_w, row_h),
                                );
                                p.rect_filled(crect, CornerRadius::ZERO, fill);
                                if motif_masks[seq_idx].get(c).copied().unwrap_or(false) {
                                    p.rect_stroke(
                                        crect,
                                        CornerRadius::ZERO,
                                        Stroke::new(1.5_f32, Color32::from_rgb(0xF5, 0x9E, 0x0B)),
                                        egui::StrokeKind::Inside,
                                    );
                                }
                                if show_letters {
                                    let ink = if is_gap
                                        || (state.color_scheme == AlignmentColorScheme::IdentityToRef
                                            && same_as_ref)
                                    {
                                        pal.ink_secondary
                                    } else {
                                        contrast_ink(fill)
                                    };
                                    p.text(
                                        crect.center(),
                                        Align2::CENTER_CENTER,
                                        ch,
                                        mono_font.clone(),
                                        ink,
                                    );
                                }
                            }
                            p.text(
                                pos2(rect.left() + id_w + span as f32 * cell_w + 8.0, y + row_h * 0.5),
                                Align2::LEFT_CENTER,
                                format!("{ug_so_far}"),
                                FontId::monospace(10.0),
                                pal.ink_secondary,
                            );
                        }

                        // Clustal symbol row (* : .)
                        let sym_y = rect.top() + 18.0 + visible_indices.len() as f32 * row_h;
                        p.text(
                            pos2(rect.left() + 4.0, sym_y + row_h * 0.5),
                            Align2::LEFT_CENTER,
                            "Conservation",
                            FontId::proportional(10.5),
                            pal.ink_secondary,
                        );
                        if show_letters {
                            for c in c0..c1 {
                                let sym = clustal_symbol_at_col(&visible_refs, c);
                                if sym != ' ' {
                                    p.text(
                                        pos2(
                                            rect.left() + id_w + (c - c0) as f32 * cell_w + cell_w * 0.5,
                                            sym_y + row_h * 0.5,
                                        ),
                                        Align2::CENTER_CENTER,
                                        sym,
                                        mono_font.clone(),
                                        if sym == '*' { pal.accent_ink } else { pal.ink_secondary },
                                    );
                                }
                            }
                        }
                        ui.add_space(4.0);
                    }
                });
        });
}

fn draw_alignment_matrix(
    ui: &mut egui::Ui,
    pal: Palette,
    data: &AlignmentData,
    is_msa: bool,
    visible_indices: &[usize],
    motif_masks: &[Vec<bool>],
    state: &AlignmentViewState,
) {
    const ID_COL_W: f32 = 212.0;
    const RULER_H: f32 = 18.0;
    const CONS_HIST_H: f32 = 24.0;
    const CONSENSUS_H: f32 = 20.0;
    let header_h: f32 = if is_msa {
        RULER_H + CONS_HIST_H + CONSENSUS_H
    } else {
        RULER_H + 2.0
    };
    const ROW_H: f32 = 20.0;

    let cell_w = state.cell_w;
    let total_rows = visible_indices.len();
    let total_cols = data.consensus.len().max(1);
    let show_letters = cell_w >= 9.0;

    let mut hover_info: Option<String> = None;
    let avail = ui.available_size();
    let area_h = (avail.y - 26.0).max(160.0);

    let ref_seq_str = data.sequences.first().map(|s| s.seq.as_str()).unwrap_or("");
    let seq_badges: Vec<String> = visible_indices
        .iter()
        .map(|&idx| {
            let s = &data.sequences[idx];
            if is_msa && idx > 0 {
                format!("{:.0}%", seq_identity_to_ref_pct(ref_seq_str, &s.seq))
            } else {
                let ug = s
                    .seq
                    .bytes()
                    .filter(|&b| b != b'-' && b != b'.' && b != b' ')
                    .count();
                if is_msa {
                    format!("Ref·{ug}")
                } else {
                    format!("{ug} aa")
                }
            }
        })
        .collect();

    egui::Frame::new()
        .fill(pal.bg_input)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .inner_margin(Margin::ZERO)
        .show(ui, |ui| {
            ui.set_max_height(area_h);
            egui::ScrollArea::both()
                .auto_shrink([false, false])
                .show_viewport(ui, |ui, viewport| {
                    let content_size = vec2(
                        ID_COL_W + total_cols as f32 * cell_w + 16.0,
                        header_h + total_rows as f32 * ROW_H + 12.0,
                    );
                    let (rect, resp) = ui.allocate_exact_size(content_size, Sense::hover());
                    let painter = ui.painter_at(rect);

                    let c_start = ((viewport.min.x - ID_COL_W).max(0.0) / cell_w).floor() as usize;
                    let c_end = (((viewport.max.x - ID_COL_W).max(0.0) / cell_w).ceil() as usize
                        + 1)
                    .min(total_cols);
                    let r_start = ((viewport.min.y - header_h).max(0.0) / ROW_H).floor() as usize;
                    let r_end = (((viewport.max.y - header_h).max(0.0) / ROW_H).ceil() as usize
                        + 1)
                    .min(total_rows);

                    let sticky_x = rect.min.x + viewport.min.x;
                    let sticky_y = rect.min.y + viewport.min.y;
                    let ptr_pos = ui.ctx().pointer_hover_pos();

                    let hovered_rc = ptr_pos.and_then(|ptr| {
                        let grid_left = sticky_x + ID_COL_W;
                        let grid_top = sticky_y + header_h;
                        if ptr.x < grid_left
                            || ptr.y < grid_top
                            || ptr.x > rect.min.x + viewport.max.x
                            || ptr.y > rect.min.y + viewport.max.y
                        {
                            return None;
                        }
                        let col = ((ptr.x - rect.min.x - ID_COL_W) / cell_w).floor() as isize;
                        let row = ((ptr.y - rect.min.y - header_h) / ROW_H).floor() as isize;
                        if row >= 0
                            && (row as usize) < total_rows
                            && col >= 0
                            && (col as usize) < total_cols
                        {
                            Some((row as usize, col as usize))
                        } else {
                            None
                        }
                    });

                    let hovered_id_row = ptr_pos.and_then(|ptr| {
                        if ptr.x < sticky_x
                            || ptr.x > sticky_x + ID_COL_W
                            || ptr.y < sticky_y + header_h
                            || ptr.y > rect.min.y + viewport.max.y
                        {
                            return None;
                        }
                        let row = ((ptr.y - rect.min.y - header_h) / ROW_H).floor() as isize;
                        if row >= 0 && (row as usize) < total_rows {
                            Some(row as usize)
                        } else {
                            None
                        }
                    });

                    let mono_font = FontId::monospace((cell_w - 2.0).clamp(8.5, 12.5));
                    let cons_bytes = data.consensus.as_bytes();
                    let ref_bytes = ref_seq_str.as_bytes();

                    // 1. Scrollable sequence matrix cells (visible slice)
                    for r_vis in r_start..r_end {
                        let seq_idx = visible_indices[r_vis];
                        let seq_bytes = data.sequences[seq_idx].seq.as_bytes();
                        let row_y = rect.min.y + header_h + r_vis as f32 * ROW_H;
                        let row_hov = hovered_rc.map(|(hr, _)| hr == r_vis).unwrap_or(false)
                            || hovered_id_row == Some(r_vis);
                        for c in c_start..c_end {
                            if c >= seq_bytes.len() {
                                break;
                            }
                            let ch = seq_bytes[c] as char;
                            let is_gap = ch == '-' || ch == '.' || ch == ' ';
                            let ref_ch = ref_bytes.get(c).copied().unwrap_or(b'-') as char;
                            let same_as_ref =
                                seq_idx > 0 && !is_gap && ch.eq_ignore_ascii_case(&ref_ch);

                            let fill = if is_gap {
                                if r_vis % 2 == 0 {
                                    pal.bg_input
                                } else {
                                    pal.bg_panel
                                }
                            } else {
                                match state.color_scheme {
                                    AlignmentColorScheme::ClustalMega => clustal_color(ch),
                                    AlignmentColorScheme::IdentityToRef => {
                                        if same_as_ref {
                                            pal.bg_surface
                                        } else {
                                            clustal_color(ch)
                                        }
                                    }
                                    AlignmentColorScheme::Hydrophobicity => {
                                        hydrophobicity_color(ch)
                                    }
                                    AlignmentColorScheme::Conservation => {
                                        let score =
                                            data.conservation.get(c).copied().unwrap_or(0.0);
                                        lerp_color(pal.bg_surface, pal.accent, score)
                                    }
                                }
                            };

                            let cell_rect = Rect::from_min_size(
                                pos2(rect.min.x + ID_COL_W + c as f32 * cell_w, row_y),
                                vec2(cell_w, ROW_H),
                            );
                            painter.rect_filled(cell_rect, CornerRadius::ZERO, fill);
                            if row_hov && is_gap {
                                painter.rect_filled(
                                    cell_rect,
                                    CornerRadius::ZERO,
                                    pal.bg_hover.gamma_multiply(0.5),
                                );
                            }
                            if motif_masks[seq_idx].get(c).copied().unwrap_or(false) {
                                painter.rect_stroke(
                                    cell_rect,
                                    CornerRadius::ZERO,
                                    Stroke::new(1.5_f32, Color32::from_rgb(0xF5, 0x9E, 0x0B)),
                                    egui::StrokeKind::Inside,
                                );
                            }
                            if show_letters {
                                let ink = if is_gap
                                    || (state.color_scheme == AlignmentColorScheme::IdentityToRef
                                        && same_as_ref)
                                {
                                    pal.ink_secondary
                                } else {
                                    contrast_ink(fill)
                                };
                                painter.text(
                                    cell_rect.center(),
                                    Align2::CENTER_CENTER,
                                    ch,
                                    mono_font.clone(),
                                    ink,
                                );
                            }
                            if hovered_rc == Some((r_vis, c)) {
                                painter.rect_stroke(
                                    cell_rect,
                                    CornerRadius::ZERO,
                                    Stroke::new(1.5_f32, pal.ink),
                                    egui::StrokeKind::Inside,
                                );
                            }
                        }
                    }

                    // 2. Sticky left sequence-ID column (#idx + ID + %id / aa badge)
                    let left_bg = Rect::from_min_size(
                        pos2(sticky_x, sticky_y + header_h),
                        vec2(ID_COL_W, viewport.height() - header_h),
                    );
                    painter.rect_filled(left_bg, CornerRadius::ZERO, pal.bg_panel);
                    let id_font = FontId::monospace(11.0);
                    let idx_font = FontId::monospace(9.5);
                    for r_vis in r_start..r_end {
                        let seq_idx = visible_indices[r_vis];
                        let row_y = rect.min.y + header_h + r_vis as f32 * ROW_H;
                        let strip_rect = Rect::from_min_size(
                            pos2(sticky_x, row_y),
                            vec2(ID_COL_W, ROW_H),
                        );
                        if r_vis % 2 == 1 {
                            painter.rect_filled(strip_rect, CornerRadius::ZERO, pal.bg_input);
                        }
                        if hovered_rc.map(|(hr, _)| hr == r_vis).unwrap_or(false)
                            || hovered_id_row == Some(r_vis)
                        {
                            painter.rect_filled(strip_rect, CornerRadius::ZERO, pal.bg_hover);
                        }
                        painter.text(
                            pos2(sticky_x + 24.0, row_y + ROW_H * 0.5),
                            Align2::RIGHT_CENTER,
                            format!("{}", seq_idx + 1),
                            idx_font.clone(),
                            pal.ink_secondary,
                        );
                        let badge_txt = &seq_badges[r_vis];
                        let badge_w = 46.0;
                        let id_max_w = (ID_COL_W - 30.0 - badge_w - 6.0).max(40.0);
                        let fitted_id = fit_text_ellipsis(
                            &painter,
                            &data.sequences[seq_idx].id,
                            &id_font,
                            id_max_w,
                        );
                        painter.text(
                            pos2(sticky_x + 30.0, row_y + ROW_H * 0.5),
                            Align2::LEFT_CENTER,
                            fitted_id,
                            id_font.clone(),
                            if seq_idx == 0 { pal.accent_ink } else { pal.ink },
                        );
                        painter.text(
                            pos2(sticky_x + ID_COL_W - 7.0, row_y + ROW_H * 0.5),
                            Align2::RIGHT_CENTER,
                            badge_txt,
                            idx_font.clone(),
                            if seq_idx == 0 && is_msa {
                                pal.accent_ink
                            } else {
                                pal.ink_secondary
                            },
                        );
                    }
                    painter.line_segment(
                        [
                            pos2(sticky_x + ID_COL_W, sticky_y),
                            pos2(sticky_x + ID_COL_W, sticky_y + viewport.height()),
                        ],
                        Stroke::new(1.0_f32, pal.border_strong),
                    );

                    // 3. Sticky top ruler (+ conservation bars & consensus row for MSA)
                    let top_bg = Rect::from_min_size(
                        pos2(sticky_x + ID_COL_W, sticky_y),
                        vec2(viewport.width() - ID_COL_W, header_h),
                    );
                    painter.rect_filled(top_bg, CornerRadius::ZERO, pal.bg_surface);
                    let ruler_font = FontId::monospace(10.0);
                    let mut last_tick_x = f32::NEG_INFINITY;
                    for c in c_start..c_end {
                        let cx = rect.min.x + ID_COL_W + c as f32 * cell_w;
                        let col_num = c + 1;
                        if col_num == 1 || col_num % 10 == 0 {
                            painter.line_segment(
                                [
                                    pos2(cx + cell_w * 0.5, sticky_y + RULER_H - 5.0),
                                    pos2(cx + cell_w * 0.5, sticky_y + RULER_H),
                                ],
                                Stroke::new(1.0_f32, pal.border_strong),
                            );
                            if cx - last_tick_x >= 34.0 {
                                painter.text(
                                    pos2(cx + 2.0, sticky_y + 2.0),
                                    Align2::LEFT_TOP,
                                    col_num.to_string(),
                                    ruler_font.clone(),
                                    pal.ink_secondary,
                                );
                                last_tick_x = cx;
                            }
                        }

                        if is_msa {
                            let score = data.conservation.get(c).copied().unwrap_or(0.0);
                            let bar_h = (score * (CONS_HIST_H - 4.0)).max(1.0);
                            let bar_col = lerp_color(pal.border_strong, pal.accent, score);
                            let bar_rect = Rect::from_min_size(
                                pos2(
                                    cx + 0.5,
                                    sticky_y + RULER_H + CONS_HIST_H - 2.0 - bar_h,
                                ),
                                vec2((cell_w - 1.0).max(1.0), bar_h),
                            );
                            painter.rect_filled(bar_rect, CornerRadius::ZERO, bar_col);

                            if show_letters && c < cons_bytes.len() {
                                let cons_ch = cons_bytes[c] as char;
                                painter.text(
                                    pos2(
                                        cx + cell_w * 0.5,
                                        sticky_y + RULER_H + CONS_HIST_H + CONSENSUS_H * 0.5,
                                    ),
                                    Align2::CENTER_CENTER,
                                    cons_ch,
                                    mono_font.clone(),
                                    pal.ink,
                                );
                            }
                        }
                    }

                    // 4. Sticky top-left corner cell
                    let corner_rect = Rect::from_min_size(
                        pos2(sticky_x, sticky_y),
                        vec2(ID_COL_W, header_h),
                    );
                    painter.rect_filled(corner_rect, CornerRadius::ZERO, pal.bg_surface);
                    painter.text(
                        pos2(sticky_x + 8.0, sticky_y + RULER_H * 0.5),
                        Align2::LEFT_CENTER,
                        "Sequence",
                        FontId::proportional(11.5),
                        pal.ink_secondary,
                    );
                    painter.text(
                        pos2(sticky_x + ID_COL_W - 7.0, sticky_y + RULER_H * 0.5),
                        Align2::RIGHT_CENTER,
                        if is_msa { "% Id" } else { "Len" },
                        FontId::proportional(10.5),
                        pal.ink_secondary,
                    );
                    if is_msa {
                        painter.text(
                            pos2(sticky_x + 8.0, sticky_y + RULER_H + CONS_HIST_H * 0.5),
                            Align2::LEFT_CENTER,
                            "Conservation",
                            FontId::proportional(11.0),
                            pal.ink_secondary,
                        );
                        painter.text(
                            pos2(
                                sticky_x + 8.0,
                                sticky_y + RULER_H + CONS_HIST_H + CONSENSUS_H * 0.5,
                            ),
                            Align2::LEFT_CENTER,
                            "Consensus",
                            FontId::proportional(11.0),
                            pal.ink,
                        );
                    }
                    painter.line_segment(
                        [
                            pos2(sticky_x, sticky_y + header_h),
                            pos2(sticky_x + viewport.width(), sticky_y + header_h),
                        ],
                        Stroke::new(1.0_f32, pal.border_strong),
                    );
                    painter.line_segment(
                        [
                            pos2(sticky_x + ID_COL_W, sticky_y),
                            pos2(sticky_x + ID_COL_W, sticky_y + header_h),
                        ],
                        Stroke::new(1.0_f32, pal.border_strong),
                    );

                    if let Some((r_vis, c)) = hovered_rc {
                        let seq_idx = visible_indices[r_vis];
                        let entry = &data.sequences[seq_idx];
                        let seq_bytes = entry.seq.as_bytes();
                        let ch = seq_bytes.get(c).copied().unwrap_or(b'-') as char;
                        let ug_pos = seq_bytes[..=c.min(seq_bytes.len().saturating_sub(1))]
                            .iter()
                            .filter(|&&b| b != b'-' && b != b'.' && b != b' ')
                            .count();
                        if is_msa {
                            let pct = (data.conservation.get(c).copied().unwrap_or(0.0) * 100.0)
                                .round() as u32;
                            let cons = cons_bytes.get(c).copied().unwrap_or(b'-') as char;
                            hover_info = Some(format!(
                                "{} · Col {} (Seq pos {}) · {} '{}' · {}% conserved (Consensus '{}') · {} vs Ref",
                                entry.id,
                                c + 1,
                                ug_pos,
                                aa_three_letter(ch),
                                ch,
                                pct,
                                cons,
                                seq_badges[r_vis]
                            ));
                        } else {
                            hover_info = Some(format!(
                                "{} · Position {} · {} '{}'",
                                entry.id,
                                ug_pos,
                                aa_three_letter(ch),
                                ch
                            ));
                        }
                    } else if let Some(r_vis) = hovered_id_row {
                        let entry = &data.sequences[visible_indices[r_vis]];
                        if entry.description.is_empty() {
                            hover_info = Some(format!("{} ({})", entry.id, seq_badges[r_vis]));
                        } else {
                            hover_info = Some(format!("{} — {}", entry.id, entry.description));
                        }
                        resp.on_hover_text(hover_info.clone().unwrap_or_default());
                    }
                });
        });

    ui.add_space(4.0);
    ui.label(
        RichText::new(hover_info.unwrap_or_else(|| {
            "Hover any residue or sequence ID to inspect position, amino acid, and conservation."
                .to_string()
        }))
        .size(11.5)
        .color(pal.ink_secondary),
    );
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ConservationMetric {
    EntropyBits,
    ConservationScore,
}

#[derive(Clone, Debug)]
pub struct ConservationRow {
    pub pos: usize,
    pub ref_aa: String,
    pub consensus_aa: String,
    pub gap_fraction: f32,
    pub entropy_bits: f32,
    pub conservation: f32,
    #[allow(dead_code)]
    pub classification: String,
}

#[derive(Clone)]
pub struct ConservationPlotState {
    pub metric: ConservationMetric,
    pub bar_w: f32,
    pub entropy_cutoff_bits: f32,
    pub conserved_cutoff: f32,
    pub entropy_text: String,
    pub score_text: String,
    pub paper_theme: bool,
    pub color_by_region: bool,
    pub auto_y_scale: bool,
}

impl Default for ConservationPlotState {
    fn default() -> Self {
        Self {
            metric: ConservationMetric::EntropyBits,
            bar_w: 4.5,
            entropy_cutoff_bits: 1.0,
            conserved_cutoff: 0.77,
            entropy_text: "1.00".to_string(),
            score_text: "0.77".to_string(),
            paper_theme: true,
            color_by_region: true,
            auto_y_scale: true,
        }
    }
}

fn viridis_color(t: f32) -> Color32 {
    const STOPS: [(u8, u8, u8); 8] = [
        (0x44, 0x01, 0x54),
        (0x46, 0x32, 0x7E),
        (0x36, 0x5C, 0x8D),
        (0x27, 0x7F, 0x8E),
        (0x1F, 0xA1, 0x87),
        (0x4A, 0xC1, 0x6D),
        (0xA0, 0xDA, 0x39),
        (0xFD, 0xE7, 0x25),
    ];
    let clamped = t.clamp(0.0, 1.0);
    let scaled = clamped * ((STOPS.len() - 1) as f32);
    let i0 = (scaled.floor() as usize).min(STOPS.len() - 2);
    let f = scaled - (i0 as f32);
    let c0 = Color32::from_rgb(STOPS[i0].0, STOPS[i0].1, STOPS[i0].2);
    let c1 = Color32::from_rgb(STOPS[i0 + 1].0, STOPS[i0 + 1].1, STOPS[i0 + 1].2);
    lerp_color(c0, c1, f)
}

fn plot_canvas_colors(pal: Palette, paper_theme: bool) -> (Color32, Color32, Color32, Color32, Color32) {
    if paper_theme {
        (
            Color32::from_rgb(0xFF, 0xFF, 0xFF),
            Color32::from_rgb(0xFF, 0xFF, 0xFF),
            Color32::from_rgb(0x0F, 0x17, 0x2A),
            Color32::from_rgb(0x47, 0x55, 0x69),
            Color32::from_rgb(0xE2, 0xE8, 0xF0),
        )
    } else {
        (
            pal.bg_input,
            pal.bg_panel,
            pal.ink,
            pal.ink_secondary,
            pal.border.gamma_multiply(0.55),
        )
    }
}

fn shannon_region_color(idx: usize, total: usize) -> Color32 {
    let b1 = ((0.12 * total as f32).round() as usize).max(1);
    let b2 = ((0.45 * total as f32).round() as usize).max(b1 + 1);
    let b3 = ((0.90 * total as f32).round() as usize).max(b2 + 1);
    if idx < b1 {
        Color32::from_rgb(0x7B, 0x3F, 0x8D)
    } else if idx < b2 {
        Color32::from_rgb(0x2B, 0x5B, 0xA8)
    } else if idx < b3 {
        Color32::from_rgb(0x38, 0x6B, 0x2C)
    } else {
        Color32::from_rgb(0x9C, 0xD0, 0x3B)
    }
}

const SHANNON_BITS_PRESETS: &[(&str, f32)] = &[
    ("Strongly conserved (H ≤ 1.0 · PVS)", 1.0),
    ("Moderate (H ≤ 2.0 · Litwin & Jores)", 2.0),
    ("Mild / variable (H ≤ 3.0 bits)", 3.0),
];

const CONSERVATION_SCORE_PRESETS: &[(&str, f32)] = &[
    ("Strongly conserved (≥ 0.77 · H≤1)", 0.77),
    ("Moderately conserved (≥ 0.54 · H≤2)", 0.54),
    ("Mild conservation (≥ 0.31 · H≤3)", 0.31),
];

const DCA_APC_PRESETS: &[(&str, f32)] = &[
    ("High-confidence contact (≥ 0.50)", 0.50),
    ("Strong 3D coupling (≥ 0.30)", 0.30),
    ("Moderate coupling (≥ 0.20)", 0.20),
    ("Exploratory (≥ 0.10)", 0.10),
    ("All couplings (≥ 0.00)", 0.00),
];

const DCA_HUB_PRESETS: &[(&str, f32)] = &[
    ("Primary hub (≥ 0.70)", 0.70),
    ("Strong hub (≥ 0.50)", 0.50),
    ("Moderate hub (≥ 0.25)", 0.25),
];

fn draw_cutoff_control(
    ui: &mut egui::Ui,
    pal: Palette,
    id_salt: &str,
    label: &str,
    prefix: &str,
    suffix: &str,
    value: &mut f32,
    text_buf: &mut String,
    min: f32,
    max: f32,
    presets: &[(&str, f32)],
) -> bool {
    let mut changed = false;
    ui.label(RichText::new(label).size(11.5).color(pal.ink_secondary));
    if !prefix.is_empty() {
        ui.label(RichText::new(prefix).monospace().size(11.5).color(pal.accent_ink));
    }
    let resp = ui.add(
        egui::TextEdit::singleline(text_buf)
            .desired_width(46.0)
            .font(FontId::monospace(11.5)),
    );
    if resp.changed() {
        let norm = text_buf.trim().replace(',', ".");
        if let Ok(parsed) = norm.parse::<f32>() {
            if parsed.is_finite() {
                *value = parsed.clamp(min, max);
                changed = true;
            }
        }
    }
    if resp.lost_focus() {
        *text_buf = format!("{:.2}", *value);
    }
    if !suffix.is_empty() {
        ui.label(RichText::new(suffix).size(11.0).color(pal.ink_secondary));
    }
    let selected_lbl = presets
        .iter()
        .find(|(_, v)| (*value - *v).abs() <= 0.015)
        .map(|(lbl, _)| *lbl)
        .unwrap_or("Custom preset");
    let mut picked: Option<f32> = None;
    egui::ComboBox::from_id_salt(id_salt)
        .selected_text(selected_lbl)
        .width(168.0)
        .show_ui(ui, |ui| {
            for (lbl, pv) in presets {
                let is_cur = (*value - *pv).abs() <= 0.015;
                if ui.selectable_label(is_cur, *lbl).clicked() {
                    picked = Some((*pv).clamp(min, max));
                }
            }
        });
    if let Some(pv) = picked {
        *value = pv;
        *text_buf = format!("{pv:.2}");
        changed = true;
    }
    changed
}

pub fn parse_conservation_tsv(content: &str) -> Option<Vec<ConservationRow>> {
    let mut lines = content.lines().filter(|l| !l.trim().is_empty());
    let header = lines.next()?;
    let cols: Vec<&str> = header.split('\t').map(|s| s.trim()).collect();
    let idx_pos = cols.iter().position(|&c| c == "pos")?;
    let idx_ent = cols.iter().position(|&c| c == "shannon_entropy_bits")?;
    let idx_cons = cols.iter().position(|&c| c == "conservation_score")?;
    let idx_ref = cols.iter().position(|&c| c == "ref_aa");
    let idx_con_aa = cols.iter().position(|&c| c == "consensus_aa");
    let idx_gap = cols.iter().position(|&c| c == "gap_fraction");
    let idx_cls = cols.iter().position(|&c| c == "classification");

    let mut rows = Vec::new();
    for line in lines {
        let parts: Vec<&str> = line.split('\t').collect();
        let pos: usize = parts.get(idx_pos)?.trim().parse().ok()?;
        let entropy_bits: f32 = parts.get(idx_ent)?.trim().parse().ok()?;
        let conservation: f32 = parts.get(idx_cons)?.trim().parse().ok()?;
        let ref_aa = idx_ref
            .and_then(|i| parts.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "-".to_string());
        let consensus_aa = idx_con_aa
            .and_then(|i| parts.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "-".to_string());
        let gap_fraction = idx_gap
            .and_then(|i| parts.get(i))
            .and_then(|s| s.trim().parse().ok())
            .unwrap_or(0.0);
        let classification = idx_cls
            .and_then(|i| parts.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_default();
        rows.push(ConservationRow {
            pos,
            ref_aa,
            consensus_aa,
            gap_fraction,
            entropy_bits,
            conservation,
            classification,
        });
    }
    (!rows.is_empty()).then_some(rows)
}

pub fn export_conservation_filtered(
    rows: &[ConservationRow],
    metric: ConservationMetric,
    cutoff: f32,
) -> (usize, String) {
    let mut out = String::from(
        "pos\tref_aa\tconsensus_aa\tgap_fraction\tshannon_entropy_bits\tconservation_score\tclassification\n",
    );
    let mut count = 0usize;
    for r in rows {
        let keep = match metric {
            // Lower Shannon entropy (bits) = more conserved -> export positions below cutoff
            ConservationMetric::EntropyBits => r.entropy_bits <= cutoff + 1e-6,
            // Higher conservation score (0-1) = more conserved -> export positions above cutoff
            ConservationMetric::ConservationScore => r.conservation >= cutoff - 1e-6,
        };
        if keep {
            out.push_str(&format!(
                "{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\n",
                r.pos,
                r.ref_aa,
                r.consensus_aa,
                r.gap_fraction,
                r.entropy_bits,
                r.conservation,
                r.classification
            ));
            count += 1;
        }
    }
    (count, out)
}

pub fn draw_conservation_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    rows: &[ConservationRow],
    state: &mut ConservationPlotState,
) -> Option<(String, String)> {
    let mut export_req: Option<(String, String)> = None;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "cons_metric", |ui| {
            ui.label(RichText::new("Metric:").size(12.0).color(pal.ink_secondary));
            ui.selectable_value(
                &mut state.metric,
                ConservationMetric::EntropyBits,
                "Shannon Entropy (bits)",
            );
            ui.selectable_value(
                &mut state.metric,
                ConservationMetric::ConservationScore,
                "Conservation Score (0-1)",
            );
        });

        toolbar_group(ui, pal, "cons_cutoff", |ui| match state.metric {
            ConservationMetric::EntropyBits => {
                if draw_cutoff_control(
                    ui,
                    pal,
                    "shannon_bits_cutoff",
                    "Cutoff:",
                    "≤",
                    "bits",
                    &mut state.entropy_cutoff_bits,
                    &mut state.entropy_text,
                    0.0,
                    4.32,
                    SHANNON_BITS_PRESETS,
                ) {
                    state.conserved_cutoff =
                        (1.0 - state.entropy_cutoff_bits / 4.3219_f32).clamp(0.0, 1.0);
                    state.score_text = format!("{:.2}", state.conserved_cutoff);
                }
            }
            ConservationMetric::ConservationScore => {
                if draw_cutoff_control(
                    ui,
                    pal,
                    "conservation_score_cutoff",
                    "Cutoff:",
                    "≥",
                    "",
                    &mut state.conserved_cutoff,
                    &mut state.score_text,
                    0.0,
                    1.0,
                    CONSERVATION_SCORE_PRESETS,
                ) {
                    state.entropy_cutoff_bits =
                        (4.3219_f32 * (1.0 - state.conserved_cutoff)).clamp(0.0, 4.3219);
                    state.entropy_text = format!("{:.2}", state.entropy_cutoff_bits);
                }
            }
        });

        toolbar_group(ui, pal, "cons_style", |ui| {
            ui.label(RichText::new("Color:").size(11.5).color(pal.ink_secondary));
            ui.selectable_value(&mut state.color_by_region, true, "Regions");
            ui.selectable_value(&mut state.color_by_region, false, "Cutoff");
            if state.metric == ConservationMetric::EntropyBits {
                ui.separator();
                ui.label(RichText::new("Y:").size(11.5).color(pal.ink_secondary));
                ui.selectable_value(&mut state.auto_y_scale, true, "Auto");
                ui.selectable_value(&mut state.auto_y_scale, false, "4.32");
            }
            ui.separator();
            ui.selectable_value(&mut state.paper_theme, true, "Paper");
            ui.selectable_value(&mut state.paper_theme, false, "Dark");
        });

        toolbar_group(ui, pal, "cons_spacing", |ui| {
            ui.label(RichText::new("Spacing:").size(12.0).color(pal.ink_secondary));
            ui.add_sized(
                [74.0, 18.0],
                egui::Slider::new(&mut state.bar_w, 2.5..=14.0).show_value(false),
            );
        });

        toolbar_group(ui, pal, "cons_export", |ui| {
            let (btn_label, export_tip) = match state.metric {
                ConservationMetric::EntropyBits => {
                    let lim = state.entropy_cutoff_bits;
                    let cnt = rows.iter().filter(|r| r.entropy_bits <= lim + 1e-6).count();
                    (
                        format!("Export ≤ Cutoff ({cnt})..."),
                        format!(
                            "Export {cnt} position(s) with Shannon entropy ≤ {lim:.2} bits as TSV"
                        ),
                    )
                }
                ConservationMetric::ConservationScore => {
                    let lim = state.conserved_cutoff;
                    let cnt = rows.iter().filter(|r| r.conservation >= lim - 1e-6).count();
                    (
                        format!("Export ≥ Cutoff ({cnt})..."),
                        format!(
                            "Export {cnt} position(s) with conservation score ≥ {lim:.2} as TSV"
                        ),
                    )
                }
            };
            if ui
                .small_button(btn_label)
                .on_hover_text(export_tip)
                .clicked()
            {
                match state.metric {
                    ConservationMetric::EntropyBits => {
                        let (_n, tsv) = export_conservation_filtered(
                            rows,
                            ConservationMetric::EntropyBits,
                            state.entropy_cutoff_bits,
                        );
                        export_req = Some((
                            format!("shannon_entropy_below_{:.2}bits.tsv", state.entropy_cutoff_bits),
                            tsv,
                        ));
                    }
                    ConservationMetric::ConservationScore => {
                        let (_n, tsv) = export_conservation_filtered(
                            rows,
                            ConservationMetric::ConservationScore,
                            state.conserved_cutoff,
                        );
                        export_req = Some((
                            format!("conservation_above_{:.2}.tsv", state.conserved_cutoff),
                            tsv,
                        ));
                    }
                }
            }
            if ui
                .small_button("Plot Script (.py)...")
                .on_hover_text("Save a standalone Python script to reproduce this 300-DPI Shannon entropy figure")
                .clicked()
            {
                let scheme = if state.color_by_region {
                    "sequence_regions"
                } else {
                    "conservation_threshold"
                };
                let script = format!(
                    "#!/usr/bin/env python3\n\
\"\"\"Standalone reproduction script for the Per-Position Shannon Entropy Bar Plot.\n\n\
Generated by LocalBiolab. Requires: pip install matplotlib numpy\n\
Place next to shannon_conservation.tsv and run: python reproduce_shannon_entropy.py\n\
\"\"\"\n\n\
import math\n\
from pathlib import Path\n\
import matplotlib.pyplot as plt\n\
from matplotlib.patches import Patch\n\
import numpy as np\n\n\
HERE = Path(__file__).resolve().parent\n\
positions, entropies, cons_scores, gap_fracs = [], [], [], []\n\
with (HERE / \"shannon_conservation.tsv\").open(\"r\", encoding=\"utf-8\") as fh:\n\
    _ = fh.readline()\n\
    for line in fh:\n\
        cols = line.rstrip(\"\\n\").split(\"\\t\")\n\
        if len(cols) >= 6:\n\
            positions.append(int(cols[0]))\n\
            gap_fracs.append(float(cols[3]))\n\
            entropies.append(float(cols[4]))\n\
            cons_scores.append(float(cols[5]))\n\n\
pos_arr = np.asarray(positions, dtype=int)\n\
ent_arr = np.asarray(entropies, dtype=float)\n\
cons_arr = np.asarray(cons_scores, dtype=float)\n\
gap_arr = np.asarray(gap_fracs, dtype=float)\n\
n_cols = len(pos_arr)\n\n\
plt.rcParams.update({{\"figure.dpi\": 300, \"savefig.dpi\": 300, \"font.family\": \"sans-serif\", \"svg.fonttype\": \"none\"}})\n\
fig, ax = plt.subplots(figsize=(11.2, 4.8), dpi=300, facecolor=\"#FFFFFF\")\n\
ax.spines[\"top\"].set_visible(False)\n\
ax.spines[\"right\"].set_visible(False)\n\
ax.set_axisbelow(True)\n\
ax.grid(axis=\"y\", color=\"#EAECEF\", linestyle=\"-\", linewidth=0.65, zorder=0)\n\n\
scheme = \"{scheme}\"\n\
if scheme == \"conservation_threshold\":\n\
    is_cons = (cons_arr >= {cutoff:.3}) & (gap_arr <= 0.5)\n\
    bar_colors = np.where(is_cons, \"#1B9E77\", np.where(gap_arr > 0.5, \"#94A3B8\", \"#2B5BA8\"))\n\
    handles = [\n\
        Patch(facecolor=\"#1B9E77\", label=\"Conserved (>= {cutoff:.2})\"),\n\
        Patch(facecolor=\"#2B5BA8\", label=\"Variable / Moderate\"),\n\
        Patch(facecolor=\"#94A3B8\", label=\"High Gap (> 50%)\"),\n\
    ]\n\
else:\n\
    pal = [\"#7B3F8D\", \"#2B5BA8\", \"#386B2C\", \"#9CD03B\"]\n\
    b1, b2, b3 = max(1, round(0.12 * n_cols)), max(2, round(0.45 * n_cols)), max(3, round(0.90 * n_cols))\n\
    bar_colors = [pal[0] if i < b1 else pal[1] if i < b2 else pal[2] if i < b3 else pal[3] for i in range(n_cols)]\n\
    handles = [Patch(facecolor=pal[0], label=\"N-Term\"), Patch(facecolor=pal[1], label=\"Region II\"), Patch(facecolor=pal[2], label=\"Core\"), Patch(facecolor=pal[3], label=\"C-Term\")]\n\n\
ax.bar(pos_arr, ent_arr, width=0.72, color=bar_colors, edgecolor=\"none\", zorder=3)\n\
ymax = min(4.5, max(2.5, math.ceil(max(float(ent_arr.max()) * 1.12, 0.5) * 2.0) / 2.0))\n\
ax.set_yticks(np.arange(0.0, ymax + 0.01, 0.5))\n\
ax.set_ylim(0.0, ymax)\n\
ax.set_ylabel(\"Shannon Entropy\", fontsize=13.0, fontweight=\"bold\")\n\
ax.set_xlabel(\"Positions\", fontsize=13.0, fontweight=\"bold\")\n\
ax.legend(handles=handles, loc=\"upper right\", ncol=len(handles), frameon=True, facecolor=\"#FFFFFF\", edgecolor=\"#CBD5E1\", fontsize=8.2)\n\
fig.savefig(HERE / \"shannon_entropy.png\", dpi=300, facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n\
fig.savefig(HERE / \"shannon_entropy.svg\", facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n",
                    cutoff = state.conserved_cutoff,
                );
                export_req = Some(("reproduce_shannon_entropy.py".to_string(), script));
            }
        });

        toolbar_stat_group(ui, "cons_stats", |ui| {
            let status = match state.metric {
                ConservationMetric::EntropyBits => {
                    let cnt = rows
                        .iter()
                        .filter(|r| {
                            r.entropy_bits <= state.entropy_cutoff_bits + 1e-6
                                && r.gap_fraction <= 0.5
                        })
                        .count();
                    format!(
                        "{} pos · {} conserved (≤{:.2} bits)",
                        rows.len(),
                        cnt,
                        state.entropy_cutoff_bits,
                    )
                }
                ConservationMetric::ConservationScore => {
                    let cnt = rows
                        .iter()
                        .filter(|r| {
                            r.conservation >= state.conserved_cutoff - 1e-6
                                && r.gap_fraction <= 0.5
                        })
                        .count();
                    format!(
                        "{} pos · {} conserved (≥{:.2})",
                        rows.len(),
                        cnt,
                        state.conserved_cutoff,
                    )
                }
            };
            ui.label(RichText::new(status).size(11.5).color(pal.ink_secondary));
        });
    });

    ui.add_space(6.0);
    let mut hovered_row: Option<&ConservationRow> = None;
    let avail = ui.available_size();
    let plot_h = if avail.y.is_finite() {
        (avail.y - 34.0).clamp(200.0, 440.0)
    } else {
        280.0
    };
    let (frame_bg, _plot_bg, axis_ink, muted_ink, grid_col) =
        plot_canvas_colors(pal, state.paper_theme);
    let spine_col = if state.paper_theme {
        Color32::from_rgb(0x11, 0x18, 0x27)
    } else {
        pal.border_strong
    };

    egui::Frame::new()
        .fill(frame_bg)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .show(ui, |ui| {
            egui::ScrollArea::horizontal()
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    let left_pad = 64.0;
                    let top_pad = 16.0;
                    let bot_pad = 40.0;
                    let bar_w = state.bar_w.clamp(2.5, 14.0);
                    let content_w = (left_pad + (rows.len() as f32) * bar_w + 22.0)
                        .max(if avail.x.is_finite() { avail.x - 12.0 } else { 420.0 });
                    let (rect, resp) =
                        ui.allocate_exact_size(vec2(content_w, plot_h), Sense::hover());
                    let painter = ui.painter_at(rect);

                    let y_top = rect.top() + top_pad;
                    let y_bot = rect.bottom() - bot_pad;
                    let x_left = rect.left() + left_pad;
                    let x_right = rect.right() - 12.0;
                    let chart_h = (y_bot - y_top).max(40.0);

                    let max_obs = rows
                        .iter()
                        .map(|r| r.entropy_bits)
                        .fold(0.5_f32, f32::max);
                    let max_val = match state.metric {
                        ConservationMetric::EntropyBits => {
                            if state.auto_y_scale {
                                ((max_obs * 1.12 * 2.0).ceil().max(5.0) * 0.5).min(4.5)
                            } else {
                                4.3219_f32
                            }
                        }
                        ConservationMetric::ConservationScore => 1.0_f32,
                    };

                    // Grid lines and Y-axis ticks (0.5 bit intervals in Entropy auto mode)
                    let y_ticks: Vec<f32> = match state.metric {
                        ConservationMetric::EntropyBits if state.auto_y_scale => {
                            let n_half = (max_val * 2.0).round() as usize;
                            (0..=n_half).map(|k| (k as f32) * 0.5).collect()
                        }
                        ConservationMetric::EntropyBits => {
                            (0..=4).map(|k| (k as f32 / 4.0) * max_val).collect()
                        }
                        ConservationMetric::ConservationScore => {
                            (0..=4).map(|k| k as f32 / 4.0).collect()
                        }
                    };
                    for val in y_ticks {
                        let frac = (val / max_val).clamp(0.0, 1.0);
                        let y = y_bot - frac * chart_h;
                        painter.line_segment(
                            [pos2(x_left, y), pos2(x_right, y)],
                            Stroke::new(0.8_f32, grid_col),
                        );
                        let lbl = if state.metric == ConservationMetric::EntropyBits {
                            format!("{val:.1}")
                        } else {
                            format!("{val:.2}")
                        };
                        painter.text(
                            pos2(x_left - 7.0, y),
                            Align2::RIGHT_CENTER,
                            lbl,
                            FontId::monospace(10.0),
                            muted_ink,
                        );
                    }

                    // Despined publication axes (left + bottom only)
                    painter.line_segment(
                        [pos2(x_left, y_top), pos2(x_left, y_bot)],
                        Stroke::new(1.1_f32, spine_col),
                    );
                    painter.line_segment(
                        [pos2(x_left, y_bot), pos2(x_right, y_bot)],
                        Stroke::new(1.1_f32, spine_col),
                    );

                    // Cutoff guide line
                    let (thresh_val, cut_label) = match state.metric {
                        ConservationMetric::EntropyBits => (
                            state.entropy_cutoff_bits.clamp(0.0, max_val),
                            format!("Cutoff ≤{:.2} bits", state.entropy_cutoff_bits),
                        ),
                        ConservationMetric::ConservationScore => (
                            state.conserved_cutoff.clamp(0.0, 1.0),
                            format!("Cutoff ≥{:.2}", state.conserved_cutoff),
                        ),
                    };
                    if !state.color_by_region || state.metric == ConservationMetric::ConservationScore {
                        let y_cut = y_bot - (thresh_val / max_val) * chart_h;
                        let cut_col = if state.paper_theme {
                            Color32::from_rgb(0xDC, 0x26, 0x26)
                        } else {
                            pal.accent_ink
                        };
                        let mut dx = x_left;
                        while dx < x_right - 2.0 {
                            let x2 = (dx + 6.0).min(x_right);
                            painter.line_segment(
                                [pos2(dx, y_cut), pos2(x2, y_cut)],
                                Stroke::new(1.2_f32, cut_col),
                            );
                            dx += 10.0;
                        }
                        painter.text(
                            pos2(x_right - 4.0, (y_cut - 8.0).max(y_top + 6.0)),
                            Align2::RIGHT_CENTER,
                            cut_label,
                            FontId::monospace(9.5),
                            cut_col,
                        );
                    }

                    // Draw crisp vertical bars
                    let thin_w = (bar_w * 0.68).clamp(1.8, 7.5);
                    let ptr = resp.hover_pos();
                    let n_rows = rows.len().max(1);
                    for (idx, row) in rows.iter().enumerate() {
                        let bx = x_left + (idx as f32) * bar_w;
                        let val = match state.metric {
                            ConservationMetric::EntropyBits => row.entropy_bits.clamp(0.0, max_val),
                            ConservationMetric::ConservationScore => row.conservation.clamp(0.0, 1.0),
                        };
                        let bh = ((val / max_val) * chart_h).max(1.2);
                        let x_mid = bx + bar_w * 0.5;
                        let bar_rect = Rect::from_min_max(
                            pos2(x_mid - thin_w * 0.5, y_bot - bh),
                            pos2(x_mid + thin_w * 0.5, y_bot),
                        );

                        let is_hov = ptr
                            .map(|p| p.x >= bx && p.x < bx + bar_w && p.y >= rect.top() && p.y <= rect.bottom())
                            .unwrap_or(false);
                        if is_hov {
                            hovered_row = Some(row);
                            painter.rect_filled(
                                Rect::from_min_max(pos2(bx, y_top), pos2(bx + bar_w, y_bot)),
                                CornerRadius::ZERO,
                                if state.paper_theme {
                                    Color32::from_rgba_unmultiplied(15, 23, 42, 18)
                                } else {
                                    pal.bg_hover
                                },
                            );
                        }

                        let col = if state.color_by_region {
                            shannon_region_color(idx, n_rows)
                        } else {
                            let is_conserved_bar = match state.metric {
                                ConservationMetric::EntropyBits => {
                                    row.entropy_bits <= state.entropy_cutoff_bits + 1e-6
                                }
                                ConservationMetric::ConservationScore => {
                                    row.conservation >= state.conserved_cutoff - 1e-6
                                }
                            };
                            if row.gap_fraction > 0.5 {
                                Color32::from_rgb(0x94, 0xA3, 0xB8)
                            } else if is_conserved_bar {
                                Color32::from_rgb(0x1B, 0x9E, 0x77)
                            } else {
                                Color32::from_rgb(0x2B, 0x5B, 0xA8)
                            }
                        };
                        painter.rect_filled(bar_rect, CornerRadius::same(1), col);

                        let tick_step = if bar_w >= 8.0 {
                            5
                        } else if bar_w >= 4.0 {
                            10
                        } else {
                            20
                        };
                        if row.pos == 1 || row.pos % tick_step == 0 {
                            painter.text(
                                pos2(x_mid, y_bot + 10.0),
                                Align2::CENTER_CENTER,
                                row.pos.to_string(),
                                FontId::monospace(10.0),
                                muted_ink,
                            );
                        }
                    }

                    // Axis titles
                    painter.text(
                        pos2((x_left + x_right) * 0.5, y_bot + 26.0),
                        Align2::CENTER_CENTER,
                        "Positions",
                        FontId::proportional(11.5),
                        axis_ink,
                    );
                    let y_title = match state.metric {
                        ConservationMetric::EntropyBits => "Shannon Entropy (bits)",
                        ConservationMetric::ConservationScore => "Conservation",
                    };
                    painter.text(
                        pos2(rect.left() + 8.0, y_top),
                        Align2::LEFT_TOP,
                        y_title,
                        FontId::proportional(10.5),
                        axis_ink,
                    );
                });
        });

    ui.add_space(4.0);
    let hover_txt = if let Some(r) = hovered_row {
        let dyn_cls = if r.gap_fraction > 0.5 {
            "Gappy"
        } else if r.conservation >= state.conserved_cutoff {
            "Highly Conserved"
        } else if r.conservation >= 0.45 {
            "Moderately Conserved"
        } else {
            "Variable"
        };
        format!(
            "Pos {} ({} · cons {}) · Entropy: {:.3} bits · Conservation: {:.3} · Gaps: {:.0}% · {}",
            r.pos,
            r.ref_aa,
            r.consensus_aa,
            r.entropy_bits,
            r.conservation,
            r.gap_fraction * 100.0,
            dyn_cls
        )
    } else {
        "Hover any bar to inspect position, Shannon entropy (bits), conservation score, and gap fraction."
            .to_string()
    };
    ui.label(RichText::new(hover_txt).size(11.5).color(pal.ink_secondary));
    export_req
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum TableDomain {
    Conservation,
    DcaCouplings,
    DcaHubs,
    DockingAffinity,
    DifferentialExpression,
    PathwayEnrichment,
    GroupStats,
    EnzymeKinetics,
    ProteinTopology,
    RnaSeqQuant,
    AntibodyCdr,
    General,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ColKind {
    IndexInt,
    AminoAcid,
    FractionPct,
    ScoreBarPositive,
    EntropyBits,
    DcaIntensity,
    SeqSeparation,
    EnergyNeg,
    Classification,
    NumericPlain,
    Text,
}

struct ParsedTable {
    headers: Vec<String>,
    col_kinds: Vec<ColKind>,
    numeric_cols: Vec<bool>,
    col_max_abs: Vec<f64>,
    rows: Vec<Vec<String>>,
    domain: TableDomain,
}

fn split_csv_row(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '"' => {
                if in_quotes && chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = !in_quotes;
                }
            }
            ',' if !in_quotes => {
                out.push(cur.trim().to_string());
                cur.clear();
            }
            _ => cur.push(ch),
        }
    }
    out.push(cur.trim().to_string());
    out
}

fn detect_table_domain(headers: &[String]) -> TableDomain {
    let has = |name: &str| headers.iter().any(|h| h.eq_ignore_ascii_case(name));
    if has("shannon_entropy_bits") && has("conservation_score") {
        TableDomain::Conservation
    } else if has("pos_i") && has("pos_j") && has("dca_apc_score") {
        TableDomain::DcaCouplings
    } else if has("dca_hub_score") && has("top_partner_pos") {
        TableDomain::DcaHubs
    } else if has("binding_energy_kcal_mol") || has("cyscore") {
        TableDomain::DockingAffinity
    } else if (has("log2foldchange") || has("log2fc")) && (has("padj") || has("pvalue")) {
        TableDomain::DifferentialExpression
    } else if has("term") && (has("adjusted p-value") || has("combined score") || has("overlap")) {
        TableDomain::PathwayEnrichment
    } else if has("group_1") && has("group_2") && (has("padj_bh") || has("significance")) {
        TableDomain::GroupStats
    } else if has("series") && has("r_squared") {
        TableDomain::EnzymeKinetics
    } else if has("predicted_localization") && has("tm_helix_count") {
        TableDomain::ProteinTopology
    } else if has("transcript") && has("tpm") && has("num_reads") {
        TableDomain::RnaSeqQuant
    } else if has("cdr1") && has("cdr2") && has("cdr3") && has("chain_type") {
        TableDomain::AntibodyCdr
    } else {
        TableDomain::General
    }
}

fn classify_column(raw_name: &str, col_vals: &[&str]) -> (ColKind, bool) {
    let low = raw_name.trim().to_ascii_lowercase();
    let is_num = !col_vals.is_empty()
        && col_vals
            .iter()
            .filter(|&&v| !v.is_empty() && !v.eq_ignore_ascii_case("n/a") && v != "-")
            .all(|v| v.parse::<f64>().is_ok())
        && col_vals
            .iter()
            .any(|v| v.parse::<f64>().is_ok());

    let kind = match low.as_str() {
        "ref_aa" | "consensus_aa" | "ref_aa_i" | "ref_aa_j" => ColKind::AminoAcid,
        "gap_fraction" => ColKind::FractionPct,
        "conservation_score" | "normalized_hub_score" | "r_squared" | "ecoli_solubility_score" => {
            ColKind::ScoreBarPositive
        }
        "shannon_entropy_bits" => ColKind::EntropyBits,
        "dca_apc_score" | "dca_hub_score" | "top_partner_score" | "mi_bits" => {
            ColKind::DcaIntensity
        }
        "seq_separation" => ColKind::SeqSeparation,
        "classification" | "status" | "direction" | "significance" | "predicted_localization"
        | "signal_peptide" | "chain_type" => ColKind::Classification,
        "binding_energy_kcal_mol" | "cluster_mean_energy_kcal_mol" | "adgpu_energy_kcal_mol"
        | "cyscore" => ColKind::EnergyNeg,
        "rank" | "cyscore_rank" | "cluster_id" | "run_id" | "pos" | "pos_i" | "pos_j"
        | "top_partner_pos" | "pose_index" | "cluster_size" | "total_runs"
        | "ligand_heavy_atoms" | "length" | "tm_helix_count" => ColKind::IndexInt,
        _ if is_num => ColKind::NumericPlain,
        _ => ColKind::Text,
    };
    (kind, is_num)
}

fn pretty_header_name(raw: &str) -> String {
    match raw.trim() {
        "pos" => "Pos".to_string(),
        "ref_aa" => "Ref AA".to_string(),
        "consensus_aa" => "Consensus".to_string(),
        "gap_fraction" => "Gaps (%)".to_string(),
        "shannon_entropy_bits" => "Entropy (bits)".to_string(),
        "conservation_score" => "Conservation".to_string(),
        "classification" => "Class".to_string(),
        "rank" => "Rank".to_string(),
        "pos_i" => "Pos i".to_string(),
        "ref_aa_i" => "AA i".to_string(),
        "pos_j" => "Pos j".to_string(),
        "ref_aa_j" => "AA j".to_string(),
        "seq_separation" => "|i − j| Sep".to_string(),
        "dca_apc_score" => "DCA (APC)".to_string(),
        "mi_bits" => "MI (bits)".to_string(),
        "dca_hub_score" => "Hub Score".to_string(),
        "normalized_hub_score" => "Norm Hub".to_string(),
        "top_partner_pos" => "Top Partner".to_string(),
        "top_partner_score" => "Partner APC".to_string(),
        "binding_energy_kcal_mol" => "ΔG (kcal/mol)".to_string(),
        "cluster_mean_energy_kcal_mol" => "Mean ΔG".to_string(),
        "adgpu_energy_kcal_mol" => "ADGPU ΔG".to_string(),
        "cluster_size" => "Size".to_string(),
        "total_runs" => "Runs".to_string(),
        "estimated_ki" => "Est. Ki".to_string(),
        "ligand_heavy_atoms" => "Heavy Atoms".to_string(),
        "cyscore_rank" => "Rank".to_string(),
        "pose_index" => "Pose".to_string(),
        "cluster_runs" => "Cluster".to_string(),
        "cyscore" => "Cyscore".to_string(),
        "hydrophobic" => "Hydrophobic".to_string(),
        "vdw" => "VdW".to_string(),
        "hbond" => "H-Bond".to_string(),
        "entropy" => "Entropy".to_string(),
        "log2FoldChange" | "log2fc" => "log2FC".to_string(),
        "baseMean" => "Base Mean".to_string(),
        "padj" | "padj_bh" | "Adjusted P-value" => "Adj. p-val".to_string(),
        "pvalue" | "P-value" => "p-value".to_string(),
        "Combined Score" => "Combined".to_string(),
        "Odds Ratio" => "Odds Ratio".to_string(),
        "fold_change_2_over_1" => "Fold Change".to_string(),
        "significance" => "Sig.".to_string(),
        "r_squared" => "R²".to_string(),
        "predicted_localization" => "Localization".to_string(),
        "signal_peptide" => "Signal Pep.".to_string(),
        "sp_cleavage_pos" => "SP Cleave".to_string(),
        "sp_score" => "SP Score".to_string(),
        "tm_helix_count" => "TM Helices".to_string(),
        "tm_helices" => "TM Spans".to_string(),
        "effective_length" => "Eff. Len".to_string(),
        "num_reads" => "Est. Reads".to_string(),
        "tpm" => "TPM".to_string(),
        "ecoli_solubility_score" => "E. coli Sol.".to_string(),
        "cdr1" => "CDR1".to_string(),
        "cdr2" => "CDR2".to_string(),
        "cdr3" => "CDR3".to_string(),
        "fr1" => "FR1".to_string(),
        "fr2" => "FR2".to_string(),
        "fr3" => "FR3".to_string(),
        "fr4" => "FR4".to_string(),
        "v_gene" => "V Gene".to_string(),
        "j_gene" => "J Gene".to_string(),
        other => other
            .split('_')
            .filter(|p| !p.is_empty())
            .map(|p| {
                let mut chs = p.chars();
                match chs.next() {
                    Some(first) => first.to_ascii_uppercase().to_string() + chs.as_str(),
                    None => String::new(),
                }
            })
            .collect::<Vec<_>>()
            .join(" "),
    }
}

fn parse_structured_table(filename: &str, content: &str) -> Option<ParsedTable> {
    let is_csv = filename.to_ascii_lowercase().ends_with(".csv");
    let non_empty: Vec<&str> = content.lines().filter(|l| !l.trim().is_empty()).collect();
    if non_empty.is_empty() {
        return None;
    }

    // Separate comment lines (# ...) from data lines (needed for HMMER --tblout)
    let data_lines: Vec<&str> = non_empty
        .iter()
        .copied()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect();
    if data_lines.is_empty() {
        return None;
    }

    let first_has_tab = data_lines[0].contains('\t');
    let first_has_csv = is_csv && data_lines[0].contains(',');

    let mut raw_rows: Vec<Vec<String>> = Vec::with_capacity(data_lines.len());
    if first_has_csv {
        for ln in &data_lines {
            raw_rows.push(split_csv_row(ln));
        }
    } else if first_has_tab {
        for ln in &data_lines {
            raw_rows.push(ln.split('\t').map(|s| s.trim().to_string()).collect());
        }
    } else {
        // Whitespace-delimited fallback (e.g. HMMER --tblout with optional comment header)
        for ln in &data_lines {
            let parts: Vec<&str> = ln.split_whitespace().collect();
            if parts.len() >= 19 {
                let mut row: Vec<String> = parts[..18].iter().map(|s| (*s).to_string()).collect();
                row.push(parts[18..].join(" "));
                raw_rows.push(row);
            } else {
                raw_rows.push(parts.into_iter().map(|s| s.to_string()).collect());
            }
        }
    }

    if raw_rows.is_empty() {
        return None;
    }

    let (headers, body_rows) = if !first_has_tab && !first_has_csv && raw_rows[0].len() == 19 {
        let hmmer_headers = vec![
            "target".into(),
            "accession".into(),
            "query".into(),
            "q_acc".into(),
            "evalue".into(),
            "score".into(),
            "bias".into(),
            "dom_evalue".into(),
            "dom_score".into(),
            "dom_bias".into(),
            "exp".into(),
            "reg".into(),
            "clu".into(),
            "ov".into(),
            "env".into(),
            "dom".into(),
            "rep".into(),
            "inc".into(),
            "description".into(),
        ];
        (hmmer_headers, raw_rows)
    } else {
        let mut iter = raw_rows.into_iter();
        let hdr = iter.next()?;
        let body: Vec<Vec<String>> = iter.collect();
        (hdr, body)
    };

    let n_cols = headers.len().max(1);
    let mut rows = body_rows;
    for r in &mut rows {
        while r.len() < n_cols {
            r.push(String::new());
        }
        r.truncate(n_cols);
    }

    let domain = detect_table_domain(&headers);
    let mut col_kinds = Vec::with_capacity(n_cols);
    let mut numeric_cols = Vec::with_capacity(n_cols);
    let mut col_max_abs = Vec::with_capacity(n_cols);

    for ci in 0..n_cols {
        let sample: Vec<&str> = rows.iter().take(200).map(|r| r[ci].as_str()).collect();
        let (kind, is_num) = classify_column(&headers[ci], &sample);
        let mut max_abs = 0.0_f64;
        if is_num {
            for r in &rows {
                if let Ok(v) = r[ci].parse::<f64>() {
                    max_abs = max_abs.max(v.abs());
                }
            }
        }
        col_kinds.push(kind);
        numeric_cols.push(is_num);
        col_max_abs.push(if max_abs > 1e-12 { max_abs } else { 1.0 });
    }

    Some(ParsedTable {
        headers,
        col_kinds,
        numeric_cols,
        col_max_abs,
        rows,
        domain,
    })
}

fn find_col(headers: &[String], name: &str) -> Option<usize> {
    headers.iter().position(|h| h.eq_ignore_ascii_case(name))
}

fn format_numeric_display(kind: ColKind, raw: &str) -> String {
    match kind {
        ColKind::FractionPct => {
            if let Ok(v) = raw.parse::<f64>() {
                return format!("{:.1}%", v * 100.0);
            }
        }
        ColKind::ScoreBarPositive | ColKind::DcaIntensity | ColKind::EntropyBits => {
            if let Ok(v) = raw.parse::<f64>() {
                return if kind == ColKind::DcaIntensity && v.abs() < 1.0 {
                    format!("{v:.4}")
                } else {
                    format!("{v:.3}")
                };
            }
        }
        ColKind::EnergyNeg => {
            if let Ok(v) = raw.parse::<f64>() {
                return format!("{v:.3}");
            }
        }
        _ => {}
    }
    raw.to_string()
}

fn draw_kpi_pill(ui: &mut egui::Ui, pal: Palette, label: &str, value: &str, highlight: bool) {
    let _ = draw_kpi_pill_btn(ui, pal, label, value, highlight, false, None);
}

fn draw_kpi_pill_btn(
    ui: &mut egui::Ui,
    pal: Palette,
    label: &str,
    value: &str,
    highlight: bool,
    interactive: bool,
    tooltip: Option<&str>,
) -> bool {
    let (fill, stroke, val_col) = if highlight {
        (pal.accent_dim, pal.accent, pal.accent_ink)
    } else {
        (pal.bg_surface, pal.border, pal.ink)
    };
    let width_id = ui.make_persistent_id(("kpi_pill_w", label, value));
    let resp = pre_wrap_cached_width(ui, width_id, |ui| {
        egui::Frame::new()
            .fill(fill)
            .stroke(Stroke::new(1.0_f32, stroke))
            .corner_radius(5)
            .inner_margin(Margin::symmetric(8, 4))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 5.0;
                    ui.label(RichText::new(label).size(11.0).color(pal.ink_secondary));
                    ui.label(
                        RichText::new(value)
                            .font(semibold_font(ui.ctx(), 11.5))
                            .color(val_col),
                    );
                });
            })
    })
    .response;
    if !interactive {
        return false;
    }
    let hit = ui.interact(
        resp.rect,
        ui.make_persistent_id(("kpi_pill", label, value)),
        Sense::click(),
    );
    if hit.hovered() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        ui.painter().rect_stroke(
            resp.rect,
            CornerRadius::same(5),
            Stroke::new(1.2_f32, pal.accent),
            egui::StrokeKind::Inside,
        );
    }
    let clicked = if let Some(tip) = tooltip {
        hit.on_hover_text(tip).clicked()
    } else {
        hit.clicked()
    };
    clicked
}

fn draw_domain_kpi_strip(
    ui: &mut egui::Ui,
    pal: Palette,
    table: &ParsedTable,
    shown: usize,
    state: &mut TableViewState,
) {
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 4.0);
        match table.domain {
            TableDomain::Conservation => {
                let c_cls = find_col(&table.headers, "classification");
                let c_cons = find_col(&table.headers, "conservation_score");
                let high_cnt = c_cls
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].eq_ignore_ascii_case("Highly Conserved"))
                            .count()
                    })
                    .unwrap_or(0);
                let mod_cnt = c_cls
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].eq_ignore_ascii_case("Moderately Conserved"))
                            .count()
                    })
                    .unwrap_or(0);
                let var_cnt = c_cls
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].eq_ignore_ascii_case("Variable"))
                            .count()
                    })
                    .unwrap_or(0);
                let gappy_cnt = c_cls
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].eq_ignore_ascii_case("Gappy"))
                            .count()
                    })
                    .unwrap_or(0);
                let mean_cons = c_cons
                    .map(|c| {
                        let vals: Vec<f64> = table
                            .rows
                            .iter()
                            .filter_map(|r| r[c].parse::<f64>().ok())
                            .collect();
                        if vals.is_empty() {
                            0.0
                        } else {
                            vals.iter().sum::<f64>() / vals.len() as f64
                        }
                    })
                    .unwrap_or(0.0);
                draw_kpi_pill(ui, pal, "Positions", &format!("{}", table.rows.len()), false);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Highly Conserved",
                    &format!("{high_cnt}"),
                    state.quick_filter == 1 || high_cnt > 0,
                    true,
                    Some("Click to filter Highly Conserved residues"),
                ) {
                    state.quick_filter = if state.quick_filter == 1 { 0 } else { 1 };
                }
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Moderate",
                    &format!("{mod_cnt}"),
                    state.quick_filter == 2,
                    true,
                    Some("Click to filter Moderately Conserved residues"),
                ) {
                    state.quick_filter = if state.quick_filter == 2 { 0 } else { 2 };
                }
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Variable",
                    &format!("{var_cnt}"),
                    state.quick_filter == 3,
                    true,
                    Some("Click to filter Variable residues"),
                ) {
                    state.quick_filter = if state.quick_filter == 3 { 0 } else { 3 };
                }
                if gappy_cnt > 0 {
                    draw_kpi_pill(ui, pal, "Gappy", &format!("{gappy_cnt}"), false);
                }
                draw_kpi_pill(ui, pal, "Mean Score", &format!("{mean_cons:.3}"), false);
            }
            TableDomain::DcaCouplings => {
                let ci = find_col(&table.headers, "pos_i");
                let caai = find_col(&table.headers, "ref_aa_i");
                let cj = find_col(&table.headers, "pos_j");
                let caaj = find_col(&table.headers, "ref_aa_j");
                let csep = find_col(&table.headers, "seq_separation");
                let cscore = find_col(&table.headers, "dca_apc_score");

                let top_pair = table
                    .rows
                    .iter()
                    .max_by(|a, b| {
                        let va = cscore.and_then(|c| a[c].parse::<f64>().ok()).unwrap_or(0.0);
                        let vb = cscore.and_then(|c| b[c].parse::<f64>().ok()).unwrap_or(0.0);
                        va.partial_cmp(&vb).unwrap_or(Ordering::Equal)
                    })
                    .map(|r| {
                        let p1 = ci.map(|c| r[c].as_str()).unwrap_or("?");
                        let a1 = caai.map(|c| r[c].as_str()).unwrap_or("");
                        let p2 = cj.map(|c| r[c].as_str()).unwrap_or("?");
                        let a2 = caaj.map(|c| r[c].as_str()).unwrap_or("");
                        let sc = cscore
                            .and_then(|c| r[c].parse::<f64>().ok())
                            .map(|v| format!("{v:.3}"))
                            .unwrap_or_default();
                        format!("{a1}{p1} ↔ {a2}{p2} ({sc})")
                    })
                    .unwrap_or_else(|| "—".to_string());
                let long_range = csep
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].parse::<i64>().unwrap_or(0) >= 12)
                            .count()
                    })
                    .unwrap_or(0);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Showing Pairs",
                    &format!("{shown} / {}", table.rows.len()),
                    state.quick_filter == 0,
                    true,
                    Some("Click to show all pairs"),
                ) {
                    state.quick_filter = 0;
                }
                draw_kpi_pill(ui, pal, "Top Coupling", &top_pair, true);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Long-Range |i−j|≥12",
                    &format!("{long_range}"),
                    state.quick_filter == 1,
                    true,
                    Some("Click to filter long-range 3D contact pairs (|i−j| ≥ 12)"),
                ) {
                    state.quick_filter = if state.quick_filter == 1 { 0 } else { 1 };
                }
            }
            TableDomain::DcaHubs => {
                let cpos = find_col(&table.headers, "pos");
                let caa = find_col(&table.headers, "ref_aa");
                let chub = find_col(&table.headers, "dca_hub_score");
                let cnorm = find_col(&table.headers, "normalized_hub_score");

                let top_hub = table
                    .rows
                    .iter()
                    .max_by(|a, b| {
                        let va = chub.and_then(|c| a[c].parse::<f64>().ok()).unwrap_or(0.0);
                        let vb = chub.and_then(|c| b[c].parse::<f64>().ok()).unwrap_or(0.0);
                        va.partial_cmp(&vb).unwrap_or(Ordering::Equal)
                    })
                    .map(|r| {
                        let pos = cpos.map(|c| r[c].as_str()).unwrap_or("?");
                        let aa = caa.map(|c| r[c].as_str()).unwrap_or("");
                        let sc = chub
                            .and_then(|c| r[c].parse::<f64>().ok())
                            .map(|v| format!("{v:.3}"))
                            .unwrap_or_default();
                        format!("{aa}{pos} ({sc})")
                    })
                    .unwrap_or_else(|| "—".to_string());
                let strong_cnt = cnorm
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].parse::<f64>().unwrap_or(0.0) >= 0.5)
                            .count()
                    })
                    .unwrap_or(0);
                draw_kpi_pill(ui, pal, "Residues", &format!("{}", table.rows.len()), false);
                draw_kpi_pill(ui, pal, "Top Coevolution Hub", &top_hub, true);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Strong Hubs ≥0.50",
                    &format!("{strong_cnt}"),
                    state.quick_filter == 1,
                    true,
                    Some("Click to filter Strong Hubs (≥ 0.50)"),
                ) {
                    state.quick_filter = if state.quick_filter == 1 { 0 } else { 1 };
                }
            }
            TableDomain::DockingAffinity => {
                let c_e = find_col(&table.headers, "cyscore")
                    .or_else(|| find_col(&table.headers, "binding_energy_kcal_mol"));
                let best_val = c_e.and_then(|c| {
                    table
                        .rows
                        .iter()
                        .filter_map(|r| r[c].parse::<f64>().ok())
                        .min_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal))
                });
                draw_kpi_pill(ui, pal, "Poses", &format!("{}", table.rows.len()), false);
                if let Some(best) = best_val {
                    draw_kpi_pill(ui, pal, "Best Score", &format!("{best:.3}"), true);
                }
            }
            TableDomain::DifferentialExpression => {
                let c_lfc = find_col(&table.headers, "log2FoldChange")
                    .or_else(|| find_col(&table.headers, "log2fc"));
                let c_padj = find_col(&table.headers, "padj")
                    .or_else(|| find_col(&table.headers, "pvalue"));
                let mut up = 0usize;
                let mut down = 0usize;
                let mut ns = 0usize;
                for r in &table.rows {
                    let lfc = c_lfc.and_then(|c| r[c].parse::<f64>().ok()).unwrap_or(0.0);
                    let padj = c_padj.and_then(|c| r[c].parse::<f64>().ok()).unwrap_or(1.0);
                    if padj <= state.volcano_padj_cutoff as f64 && lfc >= state.volcano_lfc_cutoff as f64 {
                        up += 1;
                    } else if padj <= state.volcano_padj_cutoff as f64 && lfc <= -(state.volcano_lfc_cutoff as f64) {
                        down += 1;
                    } else {
                        ns += 1;
                    }
                }
                draw_kpi_pill(ui, pal, "Features", &format!("{}", table.rows.len()), false);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Up",
                    &format!("{up}"),
                    state.quick_filter == 1 || up > 0,
                    true,
                    Some("Filter significantly up-regulated features"),
                ) {
                    state.quick_filter = if state.quick_filter == 1 { 0 } else { 1 };
                }
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Down",
                    &format!("{down}"),
                    state.quick_filter == 2,
                    true,
                    Some("Filter significantly down-regulated features"),
                ) {
                    state.quick_filter = if state.quick_filter == 2 { 0 } else { 2 };
                }
                draw_kpi_pill(ui, pal, "NS", &format!("{ns}"), false);
            }
            TableDomain::PathwayEnrichment => {
                let c_padj = find_col(&table.headers, "Adjusted P-value");
                let c_term = find_col(&table.headers, "Term");
                let sig_cnt = c_padj
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].parse::<f64>().unwrap_or(1.0) < 0.05)
                            .count()
                    })
                    .unwrap_or(0);
                let top_term = c_term
                    .and_then(|c| table.rows.first().map(|r| r[c].as_str()))
                    .unwrap_or("—");
                draw_kpi_pill(ui, pal, "Terms", &format!("{}", table.rows.len()), false);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "FDR < 0.05",
                    &format!("{sig_cnt}"),
                    state.quick_filter == 1 || sig_cnt > 0,
                    true,
                    Some("Filter pathways with Adjusted P-value < 0.05"),
                ) {
                    state.quick_filter = if state.quick_filter == 1 { 0 } else { 1 };
                }
                draw_kpi_pill(ui, pal, "Top Term", &top_term.chars().take(28).collect::<String>(), false);
            }
            TableDomain::GroupStats => {
                let c_sig = find_col(&table.headers, "significance");
                let c_padj = find_col(&table.headers, "padj_bh");
                let sig_cnt = table
                    .rows
                    .iter()
                    .filter(|r| {
                        if let Some(cs) = c_sig {
                            !r[cs].eq_ignore_ascii_case("ns") && !r[cs].trim().is_empty()
                        } else if let Some(cp) = c_padj {
                            r[cp].parse::<f64>().unwrap_or(1.0) < 0.05
                        } else {
                            false
                        }
                    })
                    .count();
                draw_kpi_pill(ui, pal, "Pairs", &format!("{}", table.rows.len()), false);
                if draw_kpi_pill_btn(
                    ui,
                    pal,
                    "Significant",
                    &format!("{sig_cnt}"),
                    state.quick_filter == 1 || sig_cnt > 0,
                    true,
                    Some("Filter statistically significant group comparisons"),
                ) {
                    state.quick_filter = if state.quick_filter == 1 { 0 } else { 1 };
                }
            }
            TableDomain::EnzymeKinetics => {
                let c_r2 = find_col(&table.headers, "r_squared");
                let r2s: Vec<f64> = c_r2
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter_map(|r| r[c].parse::<f64>().ok())
                            .collect()
                    })
                    .unwrap_or_default();
                let best_r2 = r2s.iter().copied().fold(0.0_f64, f64::max);
                let mean_r2 = if r2s.is_empty() {
                    0.0
                } else {
                    r2s.iter().sum::<f64>() / r2s.len() as f64
                };
                draw_kpi_pill(ui, pal, "Curves", &format!("{}", table.rows.len()), false);
                draw_kpi_pill(ui, pal, "Best R²", &format!("{best_r2:.4}"), true);
                draw_kpi_pill(ui, pal, "Mean R²", &format!("{mean_r2:.4}"), false);
            }
            TableDomain::ProteinTopology => {
                let c_loc = find_col(&table.headers, "predicted_localization");
                let mut secreted = 0usize;
                let mut tm = 0usize;
                let mut soluble = 0usize;
                if let Some(cl) = c_loc {
                    for r in &table.rows {
                        let low = r[cl].to_ascii_lowercase();
                        if low.contains("secreted") {
                            secreted += 1;
                        } else if low.contains("transmembrane") {
                            tm += 1;
                        } else {
                            soluble += 1;
                        }
                    }
                }
                draw_kpi_pill(ui, pal, "Proteins", &format!("{}", table.rows.len()), false);
                draw_kpi_pill(ui, pal, "Secreted", &format!("{secreted}"), secreted > 0);
                draw_kpi_pill(ui, pal, "Transmembrane", &format!("{tm}"), tm > 0);
                draw_kpi_pill(ui, pal, "Soluble", &format!("{soluble}"), false);
            }
            TableDomain::RnaSeqQuant => {
                let c_tpm = find_col(&table.headers, "tpm");
                let c_reads = find_col(&table.headers, "num_reads");
                let expressed = c_tpm
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].parse::<f64>().unwrap_or(0.0) > 0.0)
                            .count()
                    })
                    .unwrap_or(0);
                let total_reads: f64 = c_reads
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter_map(|r| r[c].parse::<f64>().ok())
                            .sum()
                    })
                    .unwrap_or(0.0);
                draw_kpi_pill(ui, pal, "Transcripts", &format!("{}", table.rows.len()), false);
                draw_kpi_pill(ui, pal, "Expressed", &format!("{expressed}"), expressed > 0);
                draw_kpi_pill(ui, pal, "Total Reads", &format!("{total_reads:.0}"), false);
            }
            TableDomain::AntibodyCdr => {
                let c_chain = find_col(&table.headers, "chain_type");
                let c_cdr3 = find_col(&table.headers, "cdr3");
                let heavy = c_chain
                    .map(|c| table.rows.iter().filter(|r| r[c].eq_ignore_ascii_case("H")).count())
                    .unwrap_or(0);
                let light = c_chain
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .filter(|r| r[c].eq_ignore_ascii_case("K") || r[c].eq_ignore_ascii_case("L"))
                            .count()
                    })
                    .unwrap_or(0);
                let uniq_cdr3: HashSet<&str> = c_cdr3
                    .map(|c| {
                        table
                            .rows
                            .iter()
                            .map(|r| r[c].as_str())
                            .filter(|s| !s.is_empty() && *s != "-")
                            .collect()
                    })
                    .unwrap_or_default();
                draw_kpi_pill(ui, pal, "Chains", &format!("{}", table.rows.len()), false);
                draw_kpi_pill(ui, pal, "Heavy", &format!("{heavy}"), heavy > 0);
                if light > 0 {
                    draw_kpi_pill(ui, pal, "Light", &format!("{light}"), false);
                }
                draw_kpi_pill(ui, pal, "Unique CDR3s", &format!("{}", uniq_cdr3.len()), true);
            }
            TableDomain::General => {
                draw_kpi_pill(
                    ui,
                    pal,
                    "Rows",
                    &format!("{shown} / {}", table.rows.len()),
                    false,
                );
                draw_kpi_pill(ui, pal, "Columns", &format!("{}", table.headers.len()), false);
            }
        }
    });
}

pub fn export_table_above_cutoff(
    filename: &str,
    content: &str,
    cutoff: f64,
) -> Option<(usize, String)> {
    let table = parse_structured_table(filename, content)?;
    let target_col = match table.domain {
        TableDomain::Conservation => find_col(&table.headers, "conservation_score")?,
        TableDomain::DcaCouplings => find_col(&table.headers, "dca_apc_score")?,
        TableDomain::DcaHubs => find_col(&table.headers, "normalized_hub_score")?,
        _ => return None,
    };
    let mut out = String::new();
    out.push_str(&table.headers.join("\t"));
    out.push('\n');
    let mut count = 0usize;
    for row in &table.rows {
        if let Some(val) = row.get(target_col).and_then(|s| s.parse::<f64>().ok()) {
            if val >= cutoff - 1e-9 {
                out.push_str(&row.join("\t"));
                out.push('\n');
                count += 1;
            }
        }
    }
    Some((count, out))
}

pub fn draw_table_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) -> Option<(String, String)> {
    let Some(table) = parse_structured_table(filename, content) else {
        ui.label(
            RichText::new("Unable to parse structured table columns — switch to 'Raw text' to inspect.")
                .size(12.5)
                .color(pal.ink_secondary),
        );
        return None;
    };
    let mut export_req: Option<(String, String)> = None;

    // Quick domain filter chips
    let filter_labels: &[&str] = match table.domain {
        TableDomain::Conservation => &[
            "All",
            "Highly Conserved",
            "Moderate",
            "Variable",
            "Non-Gap Ref",
        ],
        TableDomain::DcaCouplings => &["All Pairs", "Long-Range |i−j|≥12", "Medium 6–11"],
        TableDomain::DcaHubs => &["All Residues", "Strong Hubs ≥0.50", "Low Gap ≤20%"],
        TableDomain::DifferentialExpression => &[
            "All",
            "Up-regulated",
            "Down-regulated",
            "Significant (FDR < 0.05)",
        ],
        TableDomain::PathwayEnrichment => &["All", "FDR < 0.05", "Top 20"],
        TableDomain::GroupStats => &["All Pairs", "Significant (*–****)"],
        TableDomain::ProteinTopology => &["All", "Secreted (SP)", "Transmembrane", "Soluble"],
        TableDomain::RnaSeqQuant => &["All", "Expressed (TPM > 0)", "TPM ≥ 10"],
        TableDomain::DockingAffinity
        | TableDomain::EnzymeKinetics
        | TableDomain::AntibodyCdr
        | TableDomain::General => &[],
    };

    // Toolbar controls (indivisible pill groups so resizing wraps whole groups cleanly)
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "tbl_filter", |ui| {
            ui.label(RichText::new("Filter:").size(11.5).color(pal.ink_secondary));
            ui.add(
                egui::TextEdit::singleline(&mut state.search_query)
                    .hint_text("Search residue, pos, ID, class…")
                    .desired_width(185.0),
            );
            if !state.search_query.is_empty() && ui.small_button("×").clicked() {
                state.search_query.clear();
            }
        });

        if !filter_labels.is_empty() {
            toolbar_group(ui, pal, "tbl_quick_filters", |ui| {
                for (fi, lbl) in filter_labels.iter().enumerate() {
                    ui.selectable_value(&mut state.quick_filter, fi, *lbl);
                }
            });
        }

        if table.domain == TableDomain::DcaCouplings {
            let max_view = find_col(&table.headers, "dca_apc_score")
                .map(|c| (table.col_max_abs[c] as f32).clamp(0.5, 4.0))
                .unwrap_or(2.0);
            toolbar_group(ui, pal, "tbl_dca_show", |ui| {
                draw_cutoff_control(
                    ui,
                    pal,
                    "dca_tbl_view_cut",
                    "Show:",
                    "≥",
                    "",
                    &mut state.dca_view_cutoff,
                    &mut state.dca_view_text,
                    0.0,
                    max_view,
                    DCA_APC_PRESETS,
                );
            });
        }

        toolbar_group(ui, pal, "tbl_zoom", |ui| {
            ui.label(RichText::new("Zoom:").size(11.5).color(pal.ink_secondary));
            ui.add_sized(
                [92.0, 18.0],
                egui::Slider::new(&mut state.zoom, 0.85..=1.35).show_value(false),
            );
            let pct = (state.zoom * 100.0).round() as u32;
            ui.label(
                RichText::new(format!("{pct}%"))
                    .monospace()
                    .size(11.0)
                    .color(pal.ink_secondary),
            );
        });

        if state.sort_col.is_some() {
            toolbar_group(ui, pal, "tbl_reset_sort", |ui| {
                if ui.small_button("Reset sort").clicked() {
                    state.sort_col = None;
                }
            });
        }

        if let Some((score_col, label_prefix, max_lim, presets, id_salt)) = match table.domain {
            TableDomain::Conservation => find_col(&table.headers, "conservation_score")
                .map(|c| (c, "conservation_above", 1.0_f32, CONSERVATION_SCORE_PRESETS, "cons_tbl_exp_cut")),
            TableDomain::DcaCouplings => find_col(&table.headers, "dca_apc_score").map(|c| {
                let mx = (table.col_max_abs[c] as f32).clamp(0.5, 4.0);
                (c, "dca_couplings_above", mx, DCA_APC_PRESETS, "dca_tbl_exp_cut")
            }),
            TableDomain::DcaHubs => find_col(&table.headers, "normalized_hub_score")
                .map(|c| (c, "dca_hubs_above", 1.0_f32, DCA_HUB_PRESETS, "hub_tbl_exp_cut")),
            _ => None,
        } {
            toolbar_group(ui, pal, "tbl_export", |ui| {
                draw_cutoff_control(
                    ui,
                    pal,
                    id_salt,
                    "Export:",
                    "≥",
                    "",
                    &mut state.export_cutoff,
                    &mut state.export_cutoff_text,
                    0.0,
                    max_lim,
                    presets,
                );
                let cut_val = state.export_cutoff.clamp(0.0, max_lim);
                let above_cnt = table
                    .rows
                    .iter()
                    .filter(|r| {
                        r.get(score_col)
                            .and_then(|s| s.parse::<f64>().ok())
                            .map(|v| v >= (cut_val as f64) - 1e-9)
                            .unwrap_or(false)
                    })
                    .count();
                if ui
                    .small_button(format!("Export ≥ Cutoff ({above_cnt})..."))
                    .on_hover_text(format!(
                        "Export {above_cnt} row(s) with score ≥ {cut_val:.2} as TSV (independent of Show filter)"
                    ))
                    .clicked()
                {
                    if let Some((_n, tsv)) =
                        export_table_above_cutoff(filename, content, cut_val as f64)
                    {
                        export_req = Some((format!("{label_prefix}_{cut_val:.2}.tsv"), tsv));
                    }
                }
            });
        }
    });

    ui.add_space(6.0);

    // Filter rows
    let q_lower = state.search_query.trim().to_ascii_lowercase();
    let c_cls = find_col(&table.headers, "classification");
    let c_ref = find_col(&table.headers, "ref_aa");
    let c_sep = find_col(&table.headers, "seq_separation");
    let c_dca_score = find_col(&table.headers, "dca_apc_score");
    let c_norm_hub = find_col(&table.headers, "normalized_hub_score");
    let c_gap = find_col(&table.headers, "gap_fraction");
    let c_lfc = find_col(&table.headers, "log2FoldChange")
        .or_else(|| find_col(&table.headers, "log2fc"));
    let c_padj = find_col(&table.headers, "padj")
        .or_else(|| find_col(&table.headers, "pvalue"))
        .or_else(|| find_col(&table.headers, "Adjusted P-value"))
        .or_else(|| find_col(&table.headers, "padj_bh"));
    let c_sig = find_col(&table.headers, "significance");
    let c_loc = find_col(&table.headers, "predicted_localization");
    let c_tpm = find_col(&table.headers, "tpm");

    let mut filtered_indices: Vec<usize> = (0..table.rows.len())
        .filter(|&ri| {
            let row = &table.rows[ri];
            if !q_lower.is_empty()
                && !row
                    .iter()
                    .any(|cell| cell.to_ascii_lowercase().contains(&q_lower))
            {
                return false;
            }
            if table.domain == TableDomain::DcaCouplings {
                if let Some(cs) = c_dca_score {
                    let sc = row[cs].parse::<f64>().unwrap_or(0.0);
                    if sc < (state.dca_view_cutoff as f64) - 1e-9 {
                        return false;
                    }
                }
            }
            match (table.domain, state.quick_filter) {
                (TableDomain::Conservation, 1) => c_cls
                    .map(|c| row[c].eq_ignore_ascii_case("Highly Conserved"))
                    .unwrap_or(true),
                (TableDomain::Conservation, 2) => c_cls
                    .map(|c| row[c].eq_ignore_ascii_case("Moderately Conserved"))
                    .unwrap_or(true),
                (TableDomain::Conservation, 3) => c_cls
                    .map(|c| row[c].eq_ignore_ascii_case("Variable"))
                    .unwrap_or(true),
                (TableDomain::Conservation, 4) => {
                    c_ref.map(|c| row[c] != "-" && !row[c].is_empty()).unwrap_or(true)
                }
                (TableDomain::DcaCouplings, 1) => {
                    c_sep.and_then(|c| row[c].parse::<i64>().ok()).unwrap_or(0) >= 12
                }
                (TableDomain::DcaCouplings, 2) => {
                    let s = c_sep.and_then(|c| row[c].parse::<i64>().ok()).unwrap_or(0);
                    (6..=11).contains(&s)
                }
                (TableDomain::DcaHubs, 1) => {
                    c_norm_hub.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0) >= 0.50
                }
                (TableDomain::DcaHubs, 2) => {
                    c_gap.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(1.0) <= 0.20
                }
                (TableDomain::DifferentialExpression, 1) => {
                    let lfc = c_lfc.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0);
                    let padj = c_padj.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(1.0);
                    padj <= state.volcano_padj_cutoff as f64 && lfc >= state.volcano_lfc_cutoff as f64
                }
                (TableDomain::DifferentialExpression, 2) => {
                    let lfc = c_lfc.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0);
                    let padj = c_padj.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(1.0);
                    padj <= state.volcano_padj_cutoff as f64 && lfc <= -(state.volcano_lfc_cutoff as f64)
                }
                (TableDomain::DifferentialExpression, 3) => {
                    let lfc = c_lfc.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0);
                    let padj = c_padj.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(1.0);
                    padj < 0.05 && lfc.abs() >= state.volcano_lfc_cutoff as f64
                }
                (TableDomain::PathwayEnrichment, 1) => {
                    c_padj.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(1.0) < 0.05
                }
                (TableDomain::PathwayEnrichment, 2) => ri < 20,
                (TableDomain::GroupStats, 1) => {
                    if let Some(cs) = c_sig {
                        !row[cs].eq_ignore_ascii_case("ns") && !row[cs].trim().is_empty()
                    } else {
                        c_padj.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(1.0) < 0.05
                    }
                }
                (TableDomain::ProteinTopology, 1) => c_loc
                    .map(|c| row[c].to_ascii_lowercase().contains("secreted"))
                    .unwrap_or(true),
                (TableDomain::ProteinTopology, 2) => c_loc
                    .map(|c| row[c].to_ascii_lowercase().contains("transmembrane"))
                    .unwrap_or(true),
                (TableDomain::ProteinTopology, 3) => c_loc
                    .map(|c| row[c].to_ascii_lowercase().contains("soluble"))
                    .unwrap_or(true),
                (TableDomain::RnaSeqQuant, 1) => {
                    c_tpm.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0) > 0.0
                }
                (TableDomain::RnaSeqQuant, 2) => {
                    c_tpm.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0) >= 10.0
                }
                _ => true,
            }
        })
        .collect();

    // Apply active sort
    if let Some(sc) = state.sort_col {
        if sc < table.headers.len() {
            let is_num = table.numeric_cols[sc];
            let asc = state.sort_asc;
            filtered_indices.sort_by(|&a, &b| {
                let va = &table.rows[a][sc];
                let vb = &table.rows[b][sc];
                let ord = if is_num {
                    let fa = va.parse::<f64>().ok();
                    let fb = vb.parse::<f64>().ok();
                    match (fa, fb) {
                        (Some(x), Some(y)) => x.partial_cmp(&y).unwrap_or(Ordering::Equal),
                        (Some(_), None) => Ordering::Less,
                        (None, Some(_)) => Ordering::Greater,
                        (None, None) => va.cmp(vb),
                    }
                } else {
                    va.to_ascii_lowercase().cmp(&vb.to_ascii_lowercase())
                };
                if asc { ord } else { ord.reverse() }
            });
        }
    }

    draw_domain_kpi_strip(ui, pal, &table, filtered_indices.len(), state);
    ui.add_space(6.0);

    let zoom = state.zoom.clamp(0.85, 1.35);
    let header_h = (28.0 * zoom).round();
    let row_h = (25.0 * zoom).round();
    let hdr_font = semibold_font(ui.ctx(), 11.5 * zoom);
    let mono_font = FontId::monospace(11.5 * zoom);
    let small_font = FontId::proportional(11.0 * zoom);

    let display_headers: Vec<String> = table
        .headers
        .iter()
        .map(|h| pretty_header_name(h))
        .collect();
    let mut col_widths: Vec<f32> = (0..table.headers.len())
        .map(|ci| {
            let mut max_chars = display_headers[ci].chars().count() + 3;
            for r in table.rows.iter().take(120) {
                let shown = format_numeric_display(table.col_kinds[ci], &r[ci]);
                max_chars = max_chars.max(shown.chars().count() + 2);
            }
            let base_w = match table.col_kinds[ci] {
                ColKind::AminoAcid => 58.0,
                ColKind::Classification => 152.0,
                ColKind::ScoreBarPositive | ColKind::EntropyBits | ColKind::DcaIntensity
                | ColKind::FractionPct => (max_chars as f32 * 7.8 + 38.0).clamp(108.0, 154.0),
                _ => (max_chars as f32 * 7.6 + 20.0).clamp(62.0, 320.0),
            };
            (base_w * zoom).round()
        })
        .collect();

    let avail = ui.available_size();
    let avail_w = if avail.x.is_finite() {
        (avail.x - 16.0).max(260.0)
    } else {
        640.0
    };
    let natural_w: f32 = col_widths.iter().sum::<f32>().max(260.0);
    if natural_w < avail_w {
        let scale = avail_w / natural_w;
        for cw in &mut col_widths {
            *cw = (*cw * scale).round();
        }
    }
    let total_w: f32 = col_widths.iter().sum::<f32>().max(avail_w);
    let total_h: f32 = header_h + (filtered_indices.len() as f32 * row_h) + 8.0;
    let area_h = if avail.y.is_finite() {
        (avail.y - 8.0).max(220.0)
    } else {
        420.0
    };

    let mut toggle_sort_col: Option<usize> = None;

    egui::Frame::new()
        .fill(pal.bg_input)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .inner_margin(Margin::ZERO)
        .show(ui, |ui| {
            ui.set_min_size(vec2(avail_w, area_h));
            ui.set_max_height(area_h);
            egui::ScrollArea::both()
                .auto_shrink([false, false])
                .show_viewport(ui, |ui, viewport| {
                    let display_w = total_w.max(viewport.width());
                    let display_h = total_h.max(area_h);
                    let (rect, _) = ui.allocate_exact_size(
                        vec2(display_w, display_h),
                        Sense::hover(),
                    );
                    let painter = ui.painter_at(rect);

                    let r_start =
                        ((viewport.min.y - header_h).max(0.0) / row_h).floor() as usize;
                    let r_end = (((viewport.max.y - header_h).max(0.0) / row_h).ceil() as usize
                        + 1)
                    .min(filtered_indices.len());
                    let ptr_pos = ui.ctx().pointer_hover_pos();

                    // 1. Render visible body rows
                    for vr in r_start..r_end {
                        let row_idx = filtered_indices[vr];
                        let row = &table.rows[row_idx];
                        let y = rect.top() + header_h + vr as f32 * row_h;
                        let row_rect = Rect::from_min_size(pos2(rect.left(), y), vec2(total_w, row_h));
                        let is_hovered = ptr_pos
                            .map(|p| {
                                p.y >= rect.top() + viewport.min.y + header_h
                                    && row_rect.contains(p)
                            })
                            .unwrap_or(false);
                        let row_bg = if is_hovered {
                            pal.bg_hover
                        } else if vr % 2 == 1 {
                            pal.bg_panel
                        } else {
                            pal.bg_input
                        };
                        painter.rect_filled(row_rect, CornerRadius::ZERO, row_bg);

                        let mut cx = rect.left();
                        for ci in 0..table.headers.len() {
                            let cw = col_widths[ci];
                            let cell_rect =
                                Rect::from_min_size(pos2(cx, y), vec2(cw, row_h));
                            let raw_val = row[ci].as_str();
                            let kind = table.col_kinds[ci];

                            match kind {
                                ColKind::AminoAcid => {
                                    let ch = raw_val.chars().next().unwrap_or('-');
                                    let pill_bg = if ch == '-' || ch == '.' {
                                        pal.bg_surface
                                    } else {
                                        clustal_color(ch)
                                    };
                                    let pill_fg = if ch == '-' || ch == '.' {
                                        pal.ink_secondary
                                    } else {
                                        contrast_ink(pill_bg)
                                    };
                                    let badge = Rect::from_center_size(
                                        cell_rect.center(),
                                        vec2(22.0 * zoom, 17.0 * zoom),
                                    );
                                    painter.rect_filled(badge, 4.0, pill_bg);
                                    painter.text(
                                        badge.center(),
                                        Align2::CENTER_CENTER,
                                        ch,
                                        mono_font.clone(),
                                        pill_fg,
                                    );
                                }
                                ColKind::Classification => {
                                    let low = raw_val.trim().to_ascii_lowercase();
                                    let (bg, fg) = if low.contains("highly")
                                        || low == "yes"
                                        || low == "h"
                                        || low.starts_with('*')
                                    {
                                        (pal.accent_dim, pal.accent_ink)
                                    } else if low == "up" || low == "up-regulated" {
                                        (
                                            Color32::from_rgb(0x45, 0x1A, 0x1A),
                                            Color32::from_rgb(0xF8, 0x71, 0x71),
                                        )
                                    } else if low.contains("moderately")
                                        || low == "down"
                                        || low == "down-regulated"
                                        || low.contains("transmembrane")
                                    {
                                        (
                                            Color32::from_rgb(0x16, 0x33, 0x4A),
                                            Color32::from_rgb(0x38, 0xBD, 0xF8),
                                        )
                                    } else if low.contains("gappy") || low.contains("secreted") {
                                        (
                                            Color32::from_rgb(0x3A, 0x2B, 0x10),
                                            pal.warn,
                                        )
                                    } else {
                                        (pal.bg_surface, pal.ink_secondary)
                                    };
                                    let badge = Rect::from_min_max(
                                        pos2(cell_rect.left() + 8.0, cell_rect.top() + 3.5),
                                        pos2(cell_rect.right() - 8.0, cell_rect.bottom() - 3.5),
                                    );
                                    painter.rect_filled(badge, 4.0, bg);
                                    painter.text(
                                        badge.center(),
                                        Align2::CENTER_CENTER,
                                        fit_text_ellipsis(
                                            &painter,
                                            raw_val,
                                            &small_font,
                                            badge.width() - 8.0,
                                        ),
                                        small_font.clone(),
                                        fg,
                                    );
                                }
                                ColKind::ScoreBarPositive
                                | ColKind::EntropyBits
                                | ColKind::DcaIntensity
                                | ColKind::FractionPct => {
                                    let num = raw_val.parse::<f64>().unwrap_or(0.0);
                                    let denom = match kind {
                                        ColKind::FractionPct => 1.0,
                                        ColKind::ScoreBarPositive => {
                                            table.col_max_abs[ci].max(1.0)
                                        }
                                        ColKind::EntropyBits => 4.3219,
                                        _ => table.col_max_abs[ci].max(1e-6),
                                    };
                                    let frac = (num.max(0.0) / denom).clamp(0.0, 1.0) as f32;
                                    let bar_color = match kind {
                                        ColKind::FractionPct => Color32::from_rgb(0xF5, 0x9E, 0x0B),
                                        ColKind::ScoreBarPositive => pal.accent,
                                        ColKind::EntropyBits => {
                                            Color32::from_rgb(0x38, 0xBD, 0xF8)
                                        }
                                        ColKind::DcaIntensity => {
                                            lerp_color(
                                                Color32::from_rgb(0xF5, 0x9E, 0x0B),
                                                Color32::from_rgb(0xEC, 0x48, 0x99),
                                                frac,
                                            )
                                        }
                                        _ => pal.accent,
                                    };
                                    let track = Rect::from_min_max(
                                        pos2(cell_rect.left() + 8.0, cell_rect.bottom() - 5.5),
                                        pos2(cell_rect.right() - 8.0, cell_rect.bottom() - 2.5),
                                    );
                                    painter.rect_filled(track, 1.5, pal.bg_surface);
                                    if frac > 0.01 {
                                        let fill_w = (track.width() * frac).max(2.0);
                                        painter.rect_filled(
                                            Rect::from_min_size(
                                                track.min,
                                                vec2(fill_w, track.height()),
                                            ),
                                            1.5,
                                            bar_color,
                                        );
                                    }
                                    let disp = format_numeric_display(kind, raw_val);
                                    painter.text(
                                        pos2(cell_rect.right() - 8.0, cell_rect.center().y - 1.5),
                                        Align2::RIGHT_CENTER,
                                        disp,
                                        mono_font.clone(),
                                        pal.ink,
                                    );
                                }
                                ColKind::SeqSeparation => {
                                    let sep = raw_val.parse::<i64>().unwrap_or(0);
                                    let col = if sep >= 12 {
                                        Color32::from_rgb(0x38, 0xBD, 0xF8)
                                    } else {
                                        pal.node_port_ink
                                    };
                                    painter.text(
                                        pos2(cell_rect.right() - 10.0, cell_rect.center().y),
                                        Align2::RIGHT_CENTER,
                                        raw_val,
                                        mono_font.clone(),
                                        col,
                                    );
                                }
                                ColKind::EnergyNeg => {
                                    let val = raw_val.parse::<f64>().unwrap_or(0.0);
                                    let col = if val <= -7.0 {
                                        pal.accent_ink
                                    } else if val <= -4.5 {
                                        pal.ink
                                    } else {
                                        pal.node_port_ink
                                    };
                                    let disp = format_numeric_display(kind, raw_val);
                                    painter.text(
                                        pos2(cell_rect.right() - 10.0, cell_rect.center().y),
                                        Align2::RIGHT_CENTER,
                                        disp,
                                        mono_font.clone(),
                                        col,
                                    );
                                }
                                ColKind::IndexInt | ColKind::NumericPlain => {
                                    painter.text(
                                        pos2(cell_rect.right() - 10.0, cell_rect.center().y),
                                        Align2::RIGHT_CENTER,
                                        fit_text_ellipsis(
                                            &painter,
                                            raw_val,
                                            &mono_font,
                                            cw - 16.0,
                                        ),
                                        mono_font.clone(),
                                        pal.node_port_ink,
                                    );
                                }
                                ColKind::Text => {
                                    painter.text(
                                        pos2(cell_rect.left() + 10.0, cell_rect.center().y),
                                        Align2::LEFT_CENTER,
                                        fit_text_ellipsis(
                                            &painter,
                                            raw_val,
                                            &small_font,
                                            cw - 16.0,
                                        ),
                                        small_font.clone(),
                                        pal.ink,
                                    );
                                }
                            }
                            cx += cw;
                        }
                        painter.line_segment(
                            [pos2(rect.left(), y + row_h), pos2(rect.left() + total_w, y + row_h)],
                            Stroke::new(0.5_f32, pal.border.gamma_multiply(0.55)),
                        );
                    }

                    // 2. Sticky sortable header bar
                    let sticky_y = rect.top() + viewport.min.y;
                    let hdr_bar =
                        Rect::from_min_size(pos2(rect.left(), sticky_y), vec2(total_w, header_h));
                    painter.rect_filled(hdr_bar, CornerRadius::ZERO, pal.bg_surface);
                    painter.line_segment(
                        [
                            pos2(hdr_bar.left(), hdr_bar.bottom()),
                            pos2(hdr_bar.right(), hdr_bar.bottom()),
                        ],
                        Stroke::new(1.0_f32, pal.border_strong),
                    );

                    let mut hx = rect.left();
                    for ci in 0..table.headers.len() {
                        let cw = col_widths[ci];
                        let hrect = Rect::from_min_size(pos2(hx, sticky_y), vec2(cw, header_h));
                        let hresp = ui.interact(
                            hrect,
                            ui.id().with(("tbl_hdr", &table.headers[ci], ci)),
                            Sense::click(),
                        );
                        if hresp.hovered() {
                            painter.rect_filled(hrect, CornerRadius::ZERO, pal.bg_hover);
                        }
                        if hresp.clicked() {
                            toggle_sort_col = Some(ci);
                        }
                        let sort_arrow = if state.sort_col == Some(ci) {
                            if state.sort_asc { " ▲" } else { " ▼" }
                        } else {
                            ""
                        };
                        let label = format!("{}{}", display_headers[ci], sort_arrow);
                        let is_right = table.numeric_cols[ci];
                        if is_right {
                            painter.text(
                                pos2(hrect.right() - 8.0, hrect.center().y),
                                Align2::RIGHT_CENTER,
                                fit_text_ellipsis(&painter, &label, &hdr_font, cw - 12.0),
                                hdr_font.clone(),
                                if state.sort_col == Some(ci) {
                                    pal.accent_ink
                                } else {
                                    pal.ink
                                },
                            );
                        } else {
                            painter.text(
                                pos2(hrect.left() + 8.0, hrect.center().y),
                                Align2::LEFT_CENTER,
                                fit_text_ellipsis(&painter, &label, &hdr_font, cw - 12.0),
                                hdr_font.clone(),
                                if state.sort_col == Some(ci) {
                                    pal.accent_ink
                                } else {
                                    pal.ink
                                },
                            );
                        }
                        painter.line_segment(
                            [
                                pos2(hrect.right(), hrect.top() + 5.0),
                                pos2(hrect.right(), hrect.bottom() - 5.0),
                            ],
                            Stroke::new(1.0_f32, pal.border),
                        );
                        hresp.on_hover_text(format!(
                            "{} (raw column: {})\nClick to sort",
                            display_headers[ci], table.headers[ci]
                        ));
                        hx += cw;
                    }
                });
        });

    if let Some(ci) = toggle_sort_col {
        if state.sort_col == Some(ci) {
            state.sort_asc = !state.sort_asc;
        } else {
            state.sort_col = Some(ci);
            state.sort_asc = matches!(
                table.col_kinds[ci],
                ColKind::IndexInt | ColKind::EnergyNeg | ColKind::Text
            );
        }
    }
    export_req
}

pub fn is_dca_couplings_tsv(filename: &str, content: &str) -> bool {
    parse_structured_table(filename, content)
        .map(|t| t.domain == TableDomain::DcaCouplings)
        .unwrap_or(false)
}

pub fn draw_dca_contact_map(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) -> Option<(String, String)> {
    let Some(table) = parse_structured_table(filename, content) else {
        ui.label(
            RichText::new("Unable to parse DCA couplings table — switch to 'Raw text' to inspect.")
                .size(12.5)
                .color(pal.ink_secondary),
        );
        return None;
    };
    if table.domain != TableDomain::DcaCouplings {
        return draw_table_viewer(ui, pal, filename, content, state);
    }

    let Some(ci) = find_col(&table.headers, "pos_i") else {
        return None;
    };
    let Some(cj) = find_col(&table.headers, "pos_j") else {
        return None;
    };
    let Some(cscore) = find_col(&table.headers, "dca_apc_score") else {
        return None;
    };
    let mut export_req: Option<(String, String)> = None;
    let caai = find_col(&table.headers, "ref_aa_i");
    let caaj = find_col(&table.headers, "ref_aa_j");
    let csep = find_col(&table.headers, "seq_separation");
    let cmi = find_col(&table.headers, "mi_bits");
    let cpdb_dist = find_col(&table.headers, "pdb_distance_a");
    let cstatus = find_col(&table.headers, "contact_status");

    struct ContactPt {
        rank: usize,
        i: usize,
        j: usize,
        aa_i: String,
        aa_j: String,
        sep: i64,
        score: f64,
        mi: f64,
        pdb_dist: Option<f64>,
        status: String,
    }

    let mut all_pts = Vec::with_capacity(table.rows.len());
    let mut max_res_pos = 1usize;
    let mut max_score = 1e-6_f64;
    let mut has_pdb_status = false;
    for (idx, row) in table.rows.iter().enumerate() {
        let Ok(pi) = row[ci].parse::<usize>() else {
            continue;
        };
        let Ok(pj) = row[cj].parse::<usize>() else {
            continue;
        };
        let Ok(sc) = row[cscore].parse::<f64>() else {
            continue;
        };
        let sep = csep
            .and_then(|c| row[c].parse::<i64>().ok())
            .unwrap_or((pi as i64 - pj as i64).abs());
        let aa_i = caai.map(|c| row[c].clone()).unwrap_or_default();
        let aa_j = caaj.map(|c| row[c].clone()).unwrap_or_default();
        let mi = cmi.and_then(|c| row[c].parse::<f64>().ok()).unwrap_or(0.0);
        let pdb_dist = cpdb_dist.and_then(|c| row[c].parse::<f64>().ok());
        let status = cstatus
            .map(|c| row[c].trim().to_string())
            .unwrap_or_else(|| "predicted".to_string());
        if status == "TP" || status == "FP" {
            has_pdb_status = true;
        }
        max_res_pos = max_res_pos.max(pi).max(pj);
        max_score = max_score.max(sc.abs());
        all_pts.push(ContactPt {
            rank: idx + 1,
            i: pi,
            j: pj,
            aa_i,
            aa_j,
            sep,
            score: sc,
            mi,
            pdb_dist,
            status,
        });
    }

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "dca_map_sep", |ui| {
            ui.label(RichText::new("Min |i−j|:").size(11.5).color(pal.ink_secondary));
            for (v, lbl) in [(1, "All"), (5, "≥5"), (12, "≥12 (Long-Range)"), (24, "≥24")] {
                ui.selectable_value(&mut state.dca_min_sep, v, lbl);
            }
        });

        let max_cut = (max_score as f32).clamp(0.5, 4.0);
        toolbar_group(ui, pal, "dca_map_show", |ui| {
            draw_cutoff_control(
                ui,
                pal,
                "dca_map_view_cut",
                "Show:",
                "≥",
                "",
                &mut state.dca_view_cutoff,
                &mut state.dca_view_text,
                0.0,
                max_cut,
                DCA_APC_PRESETS,
            );
        });

        toolbar_group(ui, pal, "dca_map_theme", |ui| {
            ui.selectable_value(&mut state.paper_theme, true, "Paper");
            ui.selectable_value(&mut state.paper_theme, false, "Dark");
        });

        toolbar_group(ui, pal, "dca_map_export", |ui| {
            draw_cutoff_control(
                ui,
                pal,
                "dca_map_exp_cut",
                "Export:",
                "≥",
                "",
                &mut state.export_cutoff,
                &mut state.export_cutoff_text,
                0.0,
                max_cut,
                DCA_APC_PRESETS,
            );
            let cut_val = state.export_cutoff.clamp(0.0, max_cut);
            let above_cnt = all_pts
                .iter()
                .filter(|p| p.score >= (cut_val as f64) - 1e-9)
                .count();
            if ui
                .small_button(format!("Export ≥ Cutoff ({above_cnt})..."))
                .on_hover_text(format!(
                    "Export {above_cnt} DCA pair(s) with dca_apc_score ≥ {cut_val:.2} as TSV"
                ))
                .clicked()
            {
                if let Some((_n, tsv)) = export_table_above_cutoff(filename, content, cut_val as f64)
                {
                    export_req = Some((format!("dca_couplings_above_{cut_val:.2}.tsv"), tsv));
                }
            }
            if ui
                .small_button("Plot Script (.py)...")
                .on_hover_text("Save a standalone Python script to reproduce this 300-DPI contact map")
                .clicked()
            {
                let script = format!(
                    "#!/usr/bin/env python3\n\
\"\"\"Standalone reproduction script for the DCA Contact Map (Origin Bottom-Left).\n\n\
Generated by LocalBiolab. Requires: pip install matplotlib numpy\n\
Place next to dca_top_couplings.tsv and run: python reproduce_dca_contact_map.py\n\
\"\"\"\n\n\
from pathlib import Path\n\
import matplotlib.pyplot as plt\n\
import matplotlib.lines as mlines\n\n\
HERE = Path(__file__).resolve().parent\n\
tp_x, tp_y, fp_x, fp_y, pred_x, pred_y, scores = [], [], [], [], [], [], []\n\
has_pdb = {has_pdb}\n\
with (HERE / \"dca_top_couplings.tsv\").open(\"r\", encoding=\"utf-8\") as fh:\n\
    headers = fh.readline().rstrip(\"\\n\").split(\"\\t\")\n\
    col = {{h: i for i, h in enumerate(headers)}}\n\
    for line in fh:\n\
        parts = line.rstrip(\"\\n\").split(\"\\t\")\n\
        pi, pj = int(parts[col[\"pos_i\"]]), int(parts[col[\"pos_j\"]])\n\
        sc = float(parts[col[\"dca_apc_score\"]])\n\
        if abs(pi - pj) < {min_sep} or sc < {view_cut:.3}:\n\
            continue\n\
        st = parts[col[\"contact_status\"]].strip() if \"contact_status\" in col else \"predicted\"\n\
        if st == \"TP\":\n\
            tp_x.append(max(pi, pj)); tp_y.append(min(pi, pj))\n\
        elif st == \"FP\":\n\
            fp_x.append(max(pi, pj)); fp_y.append(min(pi, pj))\n\
        else:\n\
            pred_x.append(max(pi, pj)); pred_y.append(min(pi, pj)); scores.append(sc)\n\n\
plt.rcParams.update({{\"figure.dpi\": 300, \"savefig.dpi\": 300, \"font.family\": \"sans-serif\", \"svg.fonttype\": \"none\"}})\n\
fig, ax = plt.subplots(figsize=(6.4, 6.8), dpi=300, facecolor=\"#FFFFFF\")\n\
L = {max_res_pos}\n\
if has_pdb:\n\
    nat_tsv = HERE / \"dca_native_contacts.tsv\"\n\
    if nat_tsv.is_file():\n\
        nx, ny = [], []\n\
        with nat_tsv.open(\"r\", encoding=\"utf-8\") as fh:\n\
            _ = fh.readline()\n\
            for ln in fh:\n\
                p = ln.split(\"\\t\")\n\
                nx.append(min(int(p[0]), int(p[1]))); ny.append(max(int(p[0]), int(p[1])))\n\
        ax.scatter(nx, ny, s=13, c=\"#808080\", edgecolors=\"none\")\n\
    if fp_x: ax.scatter(fp_x, fp_y, s=14, c=\"#EE0000\", edgecolors=\"none\", label=\"False Positive\")\n\
    if tp_x: ax.scatter(tp_x, tp_y, s=15, c=\"#008000\", edgecolors=\"none\", label=\"True Positive\")\n\
else:\n\
    sc_plot = ax.scatter(pred_x + pred_y, pred_y + pred_x, s=16, c=scores + scores, cmap=\"viridis\", edgecolors=\"none\")\n\
    fig.colorbar(sc_plot, ax=ax, fraction=0.046, pad=0.04, label=\"mfDCA APC Score\")\n\
ax.set_xlim(-0.04 * L, 1.04 * L); ax.set_ylim(-0.04 * L, 1.04 * L)\n\
ax.set_aspect(\"equal\", adjustable=\"box\")\n\
ax.set_xlabel(\"residue position\", fontsize=12.5, fontweight=\"bold\")\n\
ax.set_ylabel(\"residue position\", fontsize=12.5, fontweight=\"bold\")\n\
fig.savefig(HERE / \"dca_contact_map.png\", dpi=300, facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n\
fig.savefig(HERE / \"dca_contact_map.svg\", facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n",
                    has_pdb = if has_pdb_status { "True" } else { "False" },
                    min_sep = state.dca_min_sep,
                    view_cut = state.dca_view_cutoff,
                    max_res_pos = max_res_pos,
                );
                export_req = Some(("reproduce_dca_contact_map.py".to_string(), script));
            }
        });
    });

    let visible_pts: Vec<&ContactPt> = all_pts
        .iter()
        .filter(|p| {
            p.sep >= state.dca_min_sep && p.score >= (state.dca_view_cutoff as f64) - 1e-9
        })
        .collect();

    let tp_cnt = visible_pts.iter().filter(|p| p.status == "TP").count();
    let fp_cnt = visible_pts.iter().filter(|p| p.status == "FP").count();

    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 4.0);
        draw_kpi_pill(
            ui,
            pal,
            "Plotted Contacts",
            &format!("{} / {}", visible_pts.len(), all_pts.len()),
            false,
        );
        draw_kpi_pill(ui, pal, "Sequence Span", &format!("1–{max_res_pos}"), false);
        if has_pdb_status && (tp_cnt + fp_cnt) > 0 {
            let ppv = (tp_cnt as f64) / ((tp_cnt + fp_cnt) as f64);
            draw_kpi_pill(
                ui,
                pal,
                "PPV (TP / Eval)",
                &format!("{ppv:.3} ({tp_cnt}/{})", tp_cnt + fp_cnt),
                true,
            );
        }
        if let Some(best) = visible_pts.first() {
            draw_kpi_pill(
                ui,
                pal,
                "Strongest Contact",
                &format!(
                    "{}{} ↔ {}{} ({:.3})",
                    best.aa_i, best.i, best.aa_j, best.j, best.score
                ),
                true,
            );
        }
    });
    ui.add_space(6.0);

    let avail = ui.available_size();
    let plot_h = if avail.y.is_finite() {
        (avail.y - 34.0).clamp(240.0, 620.0)
    } else {
        420.0
    };
    let plot_w = if avail.x.is_finite() {
        (avail.x - 16.0).max(260.0)
    } else {
        540.0
    };
    let extra_top = if has_pdb_status { 38.0 } else { 14.0 };
    let side = (plot_h - 46.0 - extra_top).min(plot_w - 140.0).clamp(180.0, 540.0);
    let mut hovered_pt: Option<&ContactPt> = None;
    let (frame_bg, plot_bg, axis_ink, muted_ink, grid_col) =
        plot_canvas_colors(pal, state.paper_theme);
    let spine_col = if state.paper_theme {
        Color32::from_rgb(0x11, 0x18, 0x27)
    } else {
        pal.border_strong
    };

    egui::Frame::new()
        .fill(frame_bg)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .inner_margin(Margin::same(10))
        .show(ui, |ui| {
            let total_w = side + 120.0;
            let total_h = side + 44.0 + extra_top;
            let (outer_rect, resp) =
                ui.allocate_exact_size(vec2(total_w, total_h), Sense::hover());
            let painter = ui.painter_at(outer_rect);

            let map_rect = Rect::from_min_size(
                pos2(outer_rect.left() + 52.0, outer_rect.top() + extra_top),
                vec2(side, side),
            );
            painter.rect(
                map_rect,
                CornerRadius::ZERO,
                plot_bg,
                Stroke::new(1.1_f32, spine_col),
                egui::StrokeKind::Inside,
            );

            if has_pdb_status && (tp_cnt + fp_cnt) > 0 {
                let ppv = (tp_cnt as f64) / ((tp_cnt + fp_cnt) as f64);
                painter.text(
                    pos2(map_rect.center().x, outer_rect.top() + 2.0),
                    Align2::CENTER_TOP,
                    format!(
                        "Min chain dist: {} res · DCA contacts: {} · Fraction true positives: {:.3}",
                        state.dca_min_sep,
                        tp_cnt + fp_cnt,
                        ppv
                    ),
                    FontId::proportional(11.0),
                    axis_ink,
                );
                painter.text(
                    pos2(map_rect.center().x, outer_rect.top() + 18.0),
                    Align2::CENTER_TOP,
                    "Upper-left: PDB Reference / True Contacts (Grey)   ·   Lower-right: DCA TP (Green) / FP (Red)",
                    FontId::proportional(10.0),
                    muted_ink,
                );
            }

            // Bottom-left (0, 0) standard scientific contact map origin
            let span = (max_res_pos as f32).max(1.0);
            let to_px = |pos_val: usize| -> f32 {
                map_rect.left() + ((pos_val as f32 - 0.5) / span) * map_rect.width()
            };
            let to_py = |pos_val: usize| -> f32 {
                map_rect.bottom() - ((pos_val as f32 - 0.5) / span) * map_rect.height()
            };

            let tick_step = if max_res_pos > 220 {
                50
            } else if max_res_pos > 90 {
                25
            } else {
                10
            };
            for tick in (tick_step..=max_res_pos).step_by(tick_step) {
                let gx = to_px(tick);
                let gy = to_py(tick);
                painter.line_segment(
                    [pos2(gx, map_rect.top()), pos2(gx, map_rect.bottom())],
                    Stroke::new(0.7_f32, grid_col),
                );
                painter.line_segment(
                    [pos2(map_rect.left(), gy), pos2(map_rect.right(), gy)],
                    Stroke::new(0.7_f32, grid_col),
                );
                painter.text(
                    pos2(gx, map_rect.bottom() + 6.0),
                    Align2::CENTER_TOP,
                    tick.to_string(),
                    FontId::monospace(9.5),
                    muted_ink,
                );
                painter.text(
                    pos2(map_rect.left() - 6.0, gy),
                    Align2::RIGHT_CENTER,
                    tick.to_string(),
                    FontId::monospace(9.5),
                    muted_ink,
                );
            }
            painter.line_segment(
                [map_rect.left_bottom(), map_rect.right_top()],
                Stroke::new(1.0_f32, spine_col.gamma_multiply(0.45)),
            );

            let base_r = (side / span * 1.45).clamp(2.3, 6.0);
            let ptr = resp.hover_pos();
            let mut best_dist = 14.0_f32;
            for pt in visible_pts.iter().rev() {
                let t = (pt.score.max(0.0) / max_score).clamp(0.0, 1.0) as f32;
                let lo = pt.i.min(pt.j);
                let hi = pt.i.max(pt.j);
                let p_upper_left = pos2(to_px(lo), to_py(hi));
                let p_lower_right = pos2(to_px(hi), to_py(lo));

                if has_pdb_status && (pt.status == "TP" || pt.status == "FP") {
                    if pt.status == "TP" {
                        // Upper-left native contact mirror (grey) + lower-right TP (green)
                        painter.circle_filled(p_upper_left, base_r * 0.85, Color32::from_rgb(0x80, 0x80, 0x80));
                        painter.circle_filled(p_lower_right, base_r, Color32::from_rgb(0x00, 0x80, 0x00));
                    } else {
                        painter.circle_filled(p_lower_right, base_r * 0.95, Color32::from_rgb(0xEE, 0x00, 0x00));
                    }
                    for p in [p_upper_left, p_lower_right] {
                        if let Some(cursor) = ptr {
                            let d = p.distance(cursor);
                            if d < best_dist {
                                best_dist = d;
                                hovered_pt = Some(pt);
                            }
                        }
                    }
                } else {
                    let col = viridis_color(t);
                    let r_dot = base_r * (0.72 + 0.50 * t);
                    for p in [p_upper_left, p_lower_right] {
                        painter.circle_filled(p, r_dot, col);
                        if let Some(cursor) = ptr {
                            let d = p.distance(cursor);
                            if d < best_dist {
                                best_dist = d;
                                hovered_pt = Some(pt);
                            }
                        }
                    }
                }
            }

            if let Some(hp) = hovered_pt {
                let lo = hp.i.min(hp.j);
                let hi = hp.i.max(hp.j);
                for (px_p, py_p) in [
                    (to_px(lo), to_py(hi)),
                    (to_px(hi), to_py(lo)),
                ] {
                    painter.circle_stroke(pos2(px_p, py_p), base_r + 3.0, Stroke::new(1.6_f32, axis_ink));
                }
            }

            painter.text(
                pos2(map_rect.center().x, map_rect.bottom() + 24.0),
                Align2::CENTER_TOP,
                "residue position",
                FontId::proportional(11.5),
                axis_ink,
            );

            // Legend (PDB TP/FP mode) or Viridis colorbar (MSA-only mode)
            if has_pdb_status && (tp_cnt + fp_cnt) > 0 {
                let leg_x = map_rect.left() + 10.0;
                let leg_y = map_rect.top() + 8.0;
                let items = [
                    (Color32::from_rgb(0x80, 0x80, 0x80), "Native PDB contacts"),
                    (Color32::from_rgb(0x00, 0x80, 0x00), "True Positive (TP)"),
                    (Color32::from_rgb(0xEE, 0x00, 0x00), "False Positive (FP)"),
                ];
                let leg_rect = Rect::from_min_size(pos2(leg_x, leg_y), vec2(148.0, 56.0));
                painter.rect(
                    leg_rect,
                    CornerRadius::same(4),
                    plot_bg.gamma_multiply(0.95),
                    Stroke::new(0.9_f32, pal.border),
                    egui::StrokeKind::Inside,
                );
                for (li, (col, lbl)) in items.iter().enumerate() {
                    let cy = leg_y + 11.0 + (li as f32) * 16.0;
                    painter.circle_filled(pos2(leg_x + 12.0, cy), 4.0, *col);
                    painter.text(
                        pos2(leg_x + 22.0, cy),
                        Align2::LEFT_CENTER,
                        *lbl,
                        FontId::proportional(10.0),
                        axis_ink,
                    );
                }
            } else {
                let bar_x = map_rect.right() + 16.0;
                let bar_h = (side * 0.68).max(80.0);
                let bar_top = map_rect.center().y - bar_h * 0.5;
                let steps = 20usize;
                for s in 0..steps {
                    let frac = 1.0 - (s as f32 / (steps - 1) as f32);
                    let c = viridis_color(frac);
                    let seg_y = bar_top + (s as f32 / steps as f32) * bar_h;
                    painter.rect_filled(
                        Rect::from_min_size(pos2(bar_x, seg_y), vec2(12.0, bar_h / steps as f32 + 1.0)),
                        CornerRadius::ZERO,
                        c,
                    );
                }
                painter.rect_stroke(
                    Rect::from_min_size(pos2(bar_x, bar_top), vec2(12.0, bar_h)),
                    CornerRadius::ZERO,
                    Stroke::new(0.8_f32, spine_col),
                    egui::StrokeKind::Inside,
                );
                painter.text(
                    pos2(bar_x + 16.0, bar_top),
                    Align2::LEFT_TOP,
                    format!("{max_score:.2}"),
                    FontId::monospace(9.5),
                    axis_ink,
                );
                painter.text(
                    pos2(bar_x + 16.0, bar_top + bar_h),
                    Align2::LEFT_BOTTOM,
                    "0.00",
                    FontId::monospace(9.5),
                    muted_ink,
                );
            }
        });

    ui.add_space(4.0);
    let hover_txt = if let Some(hp) = hovered_pt {
        if let Some(d) = hp.pdb_dist {
            format!(
                "Rank #{} · {}{} ↔ {}{} · |i−j| = {} · DCA APC: {:.4} · PDB dist: {:.2} Å ({})",
                hp.rank, hp.aa_i, hp.i, hp.aa_j, hp.j, hp.sep, hp.score, d, hp.status
            )
        } else {
            format!(
                "Rank #{} · {}{} ↔ {}{} · |i−j| = {} · DCA APC: {:.4} · MI: {:.3} bits",
                hp.rank, hp.aa_i, hp.i, hp.aa_j, hp.j, hp.sep, hp.score, hp.mi
            )
        }
    } else {
        "Hover any predicted contact dot to inspect residue pair, sequence separation |i−j|, PDB distance, and DCA score.".to_string()
    };
    ui.label(RichText::new(hover_txt).size(11.5).color(pal.ink_secondary));
    export_req
}

pub fn is_differential_expression_tsv(filename: &str, content: &str) -> bool {
    parse_structured_table(filename, content)
        .map(|t| t.domain == TableDomain::DifferentialExpression)
        .unwrap_or(false)
}

fn draw_dashed_segment(painter: &egui::Painter, a: Pos2, b: Pos2, stroke: Stroke) {
    let delta = b - a;
    let dist = delta.length();
    if dist < 1.0 || !dist.is_finite() {
        return;
    }
    let dir = delta / dist;
    let mut t = 0.0_f32;
    while t < dist {
        let t_end = (t + 6.0).min(dist);
        painter.line_segment([a + dir * t, a + dir * t_end], stroke);
        t += 11.0;
    }
}

pub fn draw_volcano_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) -> Option<(String, String)> {
    let Some(table) = parse_structured_table(filename, content) else {
        ui.label(
            RichText::new("Unable to parse differential expression table — switch to 'Raw text' to inspect.")
                .size(12.5)
                .color(pal.ink_secondary),
        );
        return None;
    };

    let c_gene = find_col(&table.headers, "gene")
        .or_else(|| find_col(&table.headers, "feature"))
        .or_else(|| find_col(&table.headers, "id"))
        .unwrap_or(0);
    let Some(c_lfc) = find_col(&table.headers, "log2FoldChange")
        .or_else(|| find_col(&table.headers, "log2fc"))
    else {
        return draw_table_viewer(ui, pal, filename, content, state);
    };
    let Some(c_padj) = find_col(&table.headers, "padj")
        .or_else(|| find_col(&table.headers, "pvalue"))
    else {
        return draw_table_viewer(ui, pal, filename, content, state);
    };

    struct VolcanoPt {
        row_idx: usize,
        gene: String,
        lfc: f64,
        padj: f64,
        neg_log10: f64,
    }

    let mut pts: Vec<VolcanoPt> = Vec::with_capacity(table.rows.len());
    for (ri, r) in table.rows.iter().enumerate() {
        let Some(lfc) = r.get(c_lfc).and_then(|s| s.parse::<f64>().ok()) else {
            continue;
        };
        let Some(padj) = r.get(c_padj).and_then(|s| s.parse::<f64>().ok()) else {
            continue;
        };
        if !lfc.is_finite() || !padj.is_finite() {
            continue;
        }
        let clamped_p = padj.clamp(1e-300, 1.0);
        pts.push(VolcanoPt {
            row_idx: ri,
            gene: r.get(c_gene).cloned().unwrap_or_else(|| format!("row_{}", ri + 1)),
            lfc,
            padj,
            neg_log10: -clamped_p.log10(),
        });
    }

    if pts.is_empty() {
        return draw_table_viewer(ui, pal, filename, content, state);
    }

    let mut export_req: Option<(String, String)> = None;
    let lfc_cut = state.volcano_lfc_cutoff.clamp(0.0, 5.0) as f64;
    let padj_cut = state.volcano_padj_cutoff.clamp(1e-6, 0.25) as f64;
    let y_cut = -padj_cut.log10();

    let mut up_cnt = 0usize;
    let mut down_cnt = 0usize;
    let mut fc_only_cnt = 0usize;
    let mut p_only_cnt = 0usize;
    let mut ns_cnt = 0usize;
    for pt in &pts {
        let sig_p = pt.padj <= padj_cut;
        let sig_fc = pt.lfc.abs() >= lfc_cut;
        if sig_p && pt.lfc >= lfc_cut {
            up_cnt += 1;
        } else if sig_p && pt.lfc <= -lfc_cut {
            down_cnt += 1;
        } else if sig_fc {
            fc_only_cnt += 1;
        } else if sig_p {
            p_only_cnt += 1;
        } else {
            ns_cnt += 1;
        }
    }

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "vol_lfc", |ui| {
            ui.label(RichText::new("|log2FC| ≥").size(11.5).color(pal.ink_secondary));
            ui.add_sized(
                [95.0, 18.0],
                egui::Slider::new(&mut state.volcano_lfc_cutoff, 0.0..=4.0).show_value(false),
            );
            ui.label(
                RichText::new(format!("{:.2}", state.volcano_lfc_cutoff))
                    .monospace()
                    .size(11.5)
                    .color(pal.accent_ink),
            );
        });
        toolbar_group(ui, pal, "vol_fdr", |ui| {
            ui.label(RichText::new("FDR ≤").size(11.5).color(pal.ink_secondary));
            for &(lbl, val) in &[
                ("0.001", 0.001_f32),
                ("0.01", 0.01_f32),
                ("0.05", 0.05_f32),
                ("0.10", 0.10_f32),
            ] {
                let active = (state.volcano_padj_cutoff - val).abs() < 1e-4;
                if ui.selectable_label(active, lbl).clicked() {
                    state.volcano_padj_cutoff = val;
                }
            }
        });
        toolbar_group(ui, pal, "vol_theme", |ui| {
            ui.selectable_value(&mut state.paper_theme, true, "Paper");
            ui.selectable_value(&mut state.paper_theme, false, "Dark");
        });
        toolbar_group(ui, pal, "vol_export", |ui| {
            let sig_total = up_cnt + down_cnt;
            if ui
                .small_button(format!("Export Significant ({sig_total})..."))
                .clicked()
            {
                let mut out = String::new();
                out.push_str(&table.headers.join("\t"));
                out.push('\n');
                for pt in &pts {
                    if pt.padj <= padj_cut && pt.lfc.abs() >= lfc_cut {
                        out.push_str(&table.rows[pt.row_idx].join("\t"));
                        out.push('\n');
                    }
                }
                export_req = Some(("significant_volcano_hits.tsv".to_string(), out));
            }
            if ui
                .small_button("Plot Script (.py)...")
                .on_hover_text("Save a standalone Python script to reproduce this 300-DPI Volcano plot")
                .clicked()
            {
                let mut tsv_buf = String::from("gene\tlog2FC\tpval\n");
                for pt in &pts {
                    tsv_buf.push_str(&format!("{}\t{}\t{}\n", pt.gene, pt.lfc, pt.padj));
                }
                let script = format!(
                    "#!/usr/bin/env python3\n\
\"\"\"Standalone EnhancedVolcano-style Differential Expression Volcano Plot.\n\n\
Generated by LocalBiolab. Requires: pip install matplotlib numpy\n\
Run directly (data embedded from your current interactive view): python reproduce_volcano_plot.py\n\
\"\"\"\n\n\
import math\n\
from pathlib import Path\n\
import matplotlib.pyplot as plt\n\
import numpy as np\n\n\
HERE = Path(__file__).resolve().parent\n\
LFC_CUTOFF = {lfc_cut:.3}\n\
PVAL_CUTOFF = {padj_cut:.6}\n\
RAW_TSV = '''{tsv_buf}'''\n\n\
genes, lfcs, pvals = [], [], []\n\
for line in RAW_TSV.strip().splitlines()[1:]:\n\
    g, x, p = line.split(\"\\t\")\n\
    genes.append(g); lfcs.append(float(x)); pvals.append(float(p))\n\n\
lfc = np.asarray(lfcs, dtype=float)\n\
pv = np.asarray(pvals, dtype=float)\n\
nlogp = -np.log10(np.clip(pv, 1e-300, 1.0))\n\n\
sig_p = pv <= PVAL_CUTOFF\n\
up = sig_p & (lfc >= LFC_CUTOFF)\n\
dn = sig_p & (lfc <= -LFC_CUTOFF)\n\
fc_only = (~sig_p) & (np.abs(lfc) >= LFC_CUTOFF)\n\
p_only = sig_p & (np.abs(lfc) < LFC_CUTOFF)\n\
ns = ~(up | dn | fc_only | p_only)\n\n\
plt.rcParams.update({{\"figure.dpi\": 300, \"savefig.dpi\": 300, \"font.family\": \"sans-serif\", \"svg.fonttype\": \"none\"}})\n\
fig, ax = plt.subplots(figsize=(8.6, 7.0), dpi=300, facecolor=\"#FFFFFF\")\n\
ax.spines[\"top\"].set_visible(False); ax.spines[\"right\"].set_visible(False)\n\
ax.grid(True, color=\"#E2E8F0\", lw=0.6, zorder=0)\n\
ax.scatter(lfc[ns], nlogp[ns], s=16, c=\"#94A3B8\", alpha=0.45, label=f\"NS ({{int(ns.sum())}})\")\n\
ax.scatter(lfc[fc_only], nlogp[fc_only], s=20, c=\"#2E7D32\", alpha=0.60, label=f\"|log2FC| only ({{int(fc_only.sum())}})\")\n\
ax.scatter(lfc[p_only], nlogp[p_only], s=20, c=\"#2563EB\", alpha=0.62, label=f\"P-val only ({{int(p_only.sum())}})\")\n\
ax.scatter(lfc[dn], nlogp[dn], s=26, c=\"#0284C7\", alpha=0.88, edgecolors=\"#FFFFFF\", lw=0.35, label=f\"Down ({{int(dn.sum())}})\")\n\
ax.scatter(lfc[up], nlogp[up], s=26, c=\"#DC2626\", alpha=0.88, edgecolors=\"#FFFFFF\", lw=0.35, label=f\"Up ({{int(up.sum())}})\")\n\
ax.axvline(LFC_CUTOFF, color=\"#334155\", ls=\"--\", lw=0.9)\n\
ax.axvline(-LFC_CUTOFF, color=\"#334155\", ls=\"--\", lw=0.9)\n\
ax.axhline(-math.log10(PVAL_CUTOFF), color=\"#334155\", ls=\"--\", lw=0.9)\n\
ax.set_xlabel(r\"$\\log_2$ Fold Change\", fontsize=11.5, fontweight=\"bold\")\n\
ax.set_ylabel(r\"$-\\log_{{10}}$ (Adjusted P-value)\", fontsize=11.5, fontweight=\"bold\")\n\
ax.set_title(\"Differential Expression Volcano Plot\", fontsize=12.5, fontweight=\"bold\", pad=24)\n\
ax.legend(bbox_to_anchor=(0.5, 1.01), loc=\"lower center\", ncol=5, frameon=False, fontsize=8.4)\n\
fig.savefig(HERE / \"volcano_plot.png\", dpi=300, facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n\
fig.savefig(HERE / \"volcano_plot.svg\", facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n",
                );
                export_req = Some(("reproduce_volcano_plot.py".to_string(), script));
            }
        });
    });

    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 4.0);
        draw_kpi_pill(ui, pal, "Total", &format!("{}", pts.len()), false);
        draw_kpi_pill(ui, pal, "Up", &format!("{up_cnt}"), up_cnt > 0);
        draw_kpi_pill(ui, pal, "Down", &format!("{down_cnt}"), down_cnt > 0);
        draw_kpi_pill(ui, pal, "|log2FC| only", &format!("{fc_only_cnt}"), false);
        draw_kpi_pill(ui, pal, "P-val only", &format!("{p_only_cnt}"), false);
        draw_kpi_pill(ui, pal, "NS", &format!("{ns_cnt}"), false);
    });
    ui.add_space(6.0);

    let max_abs_x = pts
        .iter()
        .map(|p| p.lfc.abs())
        .fold(1.5_f64, f64::max)
        .max(lfc_cut + 0.5)
        * 1.08;
    let max_y = pts
        .iter()
        .map(|p| p.neg_log10)
        .fold(2.0_f64, f64::max)
        .max(y_cut + 0.5)
        * 1.14;

    let mut hovered: Option<(usize, Pos2)> = None;
    let (frame_bg, plot_bg, axis_ink, muted_ink, grid_col) =
        plot_canvas_colors(pal, state.paper_theme);
    let spine_col = if state.paper_theme {
        Color32::from_rgb(0x11, 0x18, 0x27)
    } else {
        pal.border_strong
    };

    egui::Frame::new()
        .fill(frame_bg)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .inner_margin(Margin::same(10))
        .show(ui, |ui| {
            let avail = ui.available_size();
            let total_w = if avail.x.is_finite() { avail.x.clamp(280.0, 960.0) } else { 560.0 };
            let total_h = if avail.y.is_finite() {
                (avail.y - 36.0).clamp(250.0, 480.0)
            } else {
                360.0
            };
            let (rect, _) = ui.allocate_exact_size(vec2(total_w, total_h), Sense::hover());
            let painter = ui.painter_at(rect);

            let pad_l = 52.0;
            let pad_r = 22.0;
            let pad_t = 28.0;
            let pad_b = 38.0;
            let plot = Rect::from_min_max(
                pos2(rect.left() + pad_l, rect.top() + pad_t),
                pos2(
                    (rect.right() - pad_r).max(rect.left() + pad_l + 60.0),
                    (rect.bottom() - pad_b).max(rect.top() + pad_t + 60.0),
                ),
            );

            painter.rect_filled(plot, 0.0, plot_bg);
            painter.line_segment([plot.left_top(), plot.left_bottom()], Stroke::new(1.0_f32, spine_col));
            painter.line_segment([plot.left_bottom(), plot.right_bottom()], Stroke::new(1.0_f32, spine_col));

            let to_px = |x: f64| -> f32 {
                let frac = ((x + max_abs_x) / (2.0 * max_abs_x)).clamp(0.0, 1.0) as f32;
                plot.left() + frac * plot.width()
            };
            let to_py = |y: f64| -> f32 {
                let frac = (y / max_y).clamp(0.0, 1.0) as f32;
                plot.bottom() - frac * plot.height()
            };

            // Grid lines + ticks
            for &frac in &[0.0_f64, 0.25, 0.5, 0.75, 1.0] {
                let xv = -max_abs_x + frac * 2.0 * max_abs_x;
                let px = to_px(xv);
                painter.line_segment([pos2(px, plot.top()), pos2(px, plot.bottom())], Stroke::new(0.7_f32, grid_col));
                painter.text(
                    pos2(px, plot.bottom() + 6.0),
                    Align2::CENTER_TOP,
                    format!("{xv:.1}"),
                    FontId::monospace(9.5),
                    muted_ink,
                );
                let yv = frac * max_y;
                let py = to_py(yv);
                painter.line_segment([pos2(plot.left(), py), pos2(plot.right(), py)], Stroke::new(0.7_f32, grid_col));
                painter.text(
                    pos2(plot.left() - 6.0, py),
                    Align2::RIGHT_CENTER,
                    format!("{yv:.1}"),
                    FontId::monospace(9.5),
                    muted_ink,
                );
            }

            let cut_stroke = Stroke::new(1.0_f32, Color32::from_rgb(0x47, 0x55, 0x69));
            if lfc_cut > 0.0 {
                let x_hi = to_px(lfc_cut);
                let x_lo = to_px(-lfc_cut);
                draw_dashed_segment(&painter, pos2(x_hi, plot.top()), pos2(x_hi, plot.bottom()), cut_stroke);
                draw_dashed_segment(&painter, pos2(x_lo, plot.top()), pos2(x_lo, plot.bottom()), cut_stroke);
            }
            let y_thr = to_py(y_cut);
            draw_dashed_segment(&painter, pos2(plot.left(), y_thr), pos2(plot.right(), y_thr), cut_stroke);

            let col_up = Color32::from_rgb(0xDC, 0x26, 0x26);
            let col_down = Color32::from_rgb(0x02, 0x84, 0xC7);
            let col_fc = Color32::from_rgb(0x2E, 0x7D, 0x32);
            let col_pval = Color32::from_rgb(0x25, 0x63, 0xEB);
            let col_ns = Color32::from_rgb(0x94, 0xA3, 0xB8).gamma_multiply(0.55);

            // Legend row above plot
            let leg_items = [
                (col_ns, "NS"),
                (col_fc, "|log2FC|"),
                (col_pval, "P-val"),
                (col_down, "Down"),
                (col_up, "Up"),
            ];
            let mut lx_leg = plot.center().x - 165.0;
            for (c, lbl) in leg_items {
                painter.circle_filled(pos2(lx_leg, rect.top() + 8.0), 3.6, c);
                painter.text(
                    pos2(lx_leg + 7.0, rect.top() + 8.0),
                    Align2::LEFT_CENTER,
                    lbl,
                    FontId::proportional(9.5),
                    muted_ink,
                );
                lx_leg += 68.0;
            }

            let ptr = ui.ctx().pointer_hover_pos();
            let mut best_dist = 14.0_f32;
            for (idx, pt) in pts.iter().enumerate() {
                let pos = pos2(to_px(pt.lfc), to_py(pt.neg_log10));
                let sig_p = pt.padj <= padj_cut;
                let sig_fc = pt.lfc.abs() >= lfc_cut;
                let (col, r) = if sig_p && pt.lfc >= lfc_cut {
                    (col_up, 4.3)
                } else if sig_p && pt.lfc <= -lfc_cut {
                    (col_down, 4.3)
                } else if sig_fc {
                    (col_fc, 3.4)
                } else if sig_p {
                    (col_pval, 3.4)
                } else {
                    (col_ns, 2.8)
                };
                painter.circle_filled(pos, r, col);
                if let Some(c) = ptr {
                    let d = pos.distance(c);
                    if d < best_dist {
                        best_dist = d;
                        hovered = Some((idx, pos));
                    }
                }
            }

            // Repel top 12 significant gene labels so labels never collide
            let mut sig_idx: Vec<usize> = pts
                .iter()
                .enumerate()
                .filter(|(_, p)| p.padj <= padj_cut && p.lfc.abs() >= lfc_cut)
                .map(|(i, _)| i)
                .collect();
            sig_idx.sort_by(|&a, &b| {
                let sa = pts[a].neg_log10 + 0.25 * pts[a].lfc.abs();
                let sb = pts[b].neg_log10 + 0.25 * pts[b].lfc.abs();
                sb.partial_cmp(&sa).unwrap_or(Ordering::Equal)
            });
            sig_idx.truncate(12);
            if !sig_idx.is_empty() {
                let mut anchors = Vec::with_capacity(sig_idx.len());
                let mut lpos = Vec::with_capacity(sig_idx.len());
                let mut half_w = Vec::with_capacity(sig_idx.len());
                for (k, &idx) in sig_idx.iter().enumerate() {
                    let pt = &pts[idx];
                    let a = pos2(to_px(pt.lfc), to_py(pt.neg_log10));
                    anchors.push(a);
                    let nudge_x = if k % 2 == 0 { 8.0 } else { -8.0 };
                    lpos.push(pos2(
                        (a.x + nudge_x).clamp(plot.left() + 26.0, plot.right() - 26.0),
                        (a.y - 16.0).clamp(plot.top() + 10.0, plot.bottom() - 10.0),
                    ));
                    half_w.push((pt.gene.len() as f32 * 3.1 + 6.0).clamp(16.0, 56.0));
                }
                let half_h = 8.0_f32;
                for _ in 0..40 {
                    for a_i in 0..lpos.len() {
                        for b_i in (a_i + 1)..lpos.len() {
                            let need_x = half_w[a_i] + half_w[b_i] + 4.0;
                            let need_y = half_h * 2.0 + 3.0;
                            let ox = need_x - (lpos[a_i].x - lpos[b_i].x).abs();
                            let oy = need_y - (lpos[a_i].y - lpos[b_i].y).abs();
                            if ox > 0.0 && oy > 0.0 {
                                if oy <= ox {
                                    let sgn = if lpos[a_i].y >= lpos[b_i].y { 1.0 } else { -1.0 };
                                    lpos[a_i].y += sgn * 0.52 * oy;
                                    lpos[b_i].y -= sgn * 0.52 * oy;
                                } else {
                                    let sgn = if lpos[a_i].x >= lpos[b_i].x { 1.0 } else { -1.0 };
                                    lpos[a_i].x += sgn * 0.52 * ox;
                                    lpos[b_i].x -= sgn * 0.52 * ox;
                                }
                            }
                        }
                        lpos[a_i].x = lpos[a_i].x.clamp(plot.left() + half_w[a_i], plot.right() - half_w[a_i]);
                        lpos[a_i].y = lpos[a_i].y.clamp(plot.top() + half_h, plot.bottom() - half_h);
                    }
                }
                for (k, &idx) in sig_idx.iter().enumerate() {
                    painter.line_segment(
                        [anchors[k], lpos[k]],
                        Stroke::new(0.7_f32, Color32::from_rgb(0x64, 0x74, 0x8B)),
                    );
                    painter.text(
                        lpos[k],
                        Align2::CENTER_CENTER,
                        &pts[idx].gene,
                        FontId::proportional(10.0),
                        axis_ink,
                    );
                }
            }

            if let Some((_idx, hpos)) = hovered {
                painter.circle_stroke(hpos, 6.5, Stroke::new(1.6_f32, axis_ink));
            }

            painter.text(
                pos2(plot.center().x, plot.bottom() + 22.0),
                Align2::CENTER_TOP,
                "log2 Fold Change",
                FontId::proportional(11.0),
                axis_ink,
            );
            painter.text(
                pos2(plot.left() + 8.0, plot.top() + 6.0),
                Align2::LEFT_TOP,
                "-log10(Adj. p-value)",
                FontId::proportional(10.0),
                muted_ink,
            );
        });

    ui.add_space(4.0);
    let hover_txt = if let Some((idx, _)) = hovered {
        let pt = &pts[idx];
        format!(
            "{} · log2FC: {:+.3} · Adj. p-val: {:.3e} · -log10(p): {:.2}",
            pt.gene, pt.lfc, pt.padj, pt.neg_log10
        )
    } else {
        "Hover any point to inspect gene/feature, log2 fold change, and adjusted p-value.".to_string()
    };
    ui.label(RichText::new(hover_txt).size(11.5).color(pal.ink_secondary));
    export_req
}

pub fn is_length_distribution_tsv(filename: &str, content: &str) -> bool {
    let lower = filename.to_ascii_lowercase();
    if lower.contains("length_bins") || lower.contains("sequence_lengths") {
        return true;
    }
    let first_line = content.lines().next().unwrap_or("");
    let has_tab = first_line.contains('\t');
    has_tab
        && ((first_line.contains("range_label") && first_line.contains("share_pct"))
            || (first_line.contains("sequence_id") && first_line.contains("raw_length")))
}

pub fn draw_length_histogram_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) -> Option<(String, String)> {
    let Some(table) = parse_structured_table(filename, content) else {
        return draw_table_viewer(ui, pal, filename, content, state);
    };

    struct HistBin {
        lo: f64,
        hi: f64,
        freq_pct: f64,
        count: usize,
        label: String,
    }

    let mut bins: Vec<HistBin> = Vec::new();
    let mut total_seqs = 0usize;
    let mut weighted_sum = 0.0_f64;

    if let (Some(c_seq), Some(c_len)) = (
        find_col(&table.headers, "sequence_id"),
        find_col(&table.headers, "length"),
    ) {
        let _ = c_seq;
        let lengths: Vec<f64> = table
            .rows
            .iter()
            .filter_map(|r| r.get(c_len).and_then(|s| s.parse::<f64>().ok()))
            .filter(|v| v.is_finite())
            .collect();
        if lengths.is_empty() {
            return draw_table_viewer(ui, pal, filename, content, state);
        }
        total_seqs = lengths.len();
        weighted_sum = lengths.iter().sum();
        let min_v = lengths.iter().copied().fold(f64::INFINITY, f64::min);
        let max_v = lengths.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let span = (max_v - min_v).max(20.0);
        let n_bins = 16usize;
        let start = if max_v == min_v { (min_v - 10.0).max(0.0) } else { min_v };
        let bw = span / (n_bins as f64);
        for b in 0..n_bins {
            let lo = start + (b as f64) * bw;
            let hi = start + ((b + 1) as f64) * bw;
            let cnt = lengths
                .iter()
                .filter(|&&v| if b + 1 == n_bins { v >= lo && v <= hi } else { v >= lo && v < hi })
                .count();
            bins.push(HistBin {
                lo,
                hi,
                freq_pct: 100.0 * (cnt as f64) / (total_seqs as f64),
                count: cnt,
                label: format!("{lo:.0}-{hi:.0}"),
            });
        }
    } else if let (Some(c_lbl), Some(c_cnt), Some(c_pct)) = (
        find_col(&table.headers, "range_label"),
        find_col(&table.headers, "sequence_count"),
        find_col(&table.headers, "share_pct"),
    ) {
        let c_min = find_col(&table.headers, "min_len");
        let c_max = find_col(&table.headers, "max_len");
        for (idx, r) in table.rows.iter().enumerate() {
            let cnt = r.get(c_cnt).and_then(|s| s.parse::<usize>().ok()).unwrap_or(0);
            let pct = r.get(c_pct).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.0);
            let lo_opt = c_min.and_then(|c| r.get(c)).and_then(|s| s.parse::<f64>().ok());
            let hi_opt = c_max.and_then(|c| r.get(c)).and_then(|s| s.parse::<f64>().ok());
            let (lo, hi) = match (lo_opt, hi_opt) {
                (Some(a), Some(b)) => (a, b.max(a + 1.0)),
                (Some(a), None) => (a, a + 40.0),
                (None, Some(b)) => ((b - 40.0).max(0.0), b),
                (None, None) => ((idx as f64) * 40.0, ((idx + 1) as f64) * 40.0),
            };
            total_seqs += cnt;
            weighted_sum += 0.5 * (lo + hi) * (cnt as f64);
            bins.push(HistBin {
                lo,
                hi,
                freq_pct: pct,
                count: cnt,
                label: r.get(c_lbl).cloned().unwrap_or_default(),
            });
        }
    } else {
        return draw_table_viewer(ui, pal, filename, content, state);
    }

    if bins.is_empty() {
        return draw_table_viewer(ui, pal, filename, content, state);
    }

    let min_x = bins.iter().map(|b| b.lo).fold(f64::INFINITY, f64::min).max(0.0);
    let max_x = bins.iter().map(|b| b.hi).fold(f64::NEG_INFINITY, f64::max).max(min_x + 1.0);
    let mean_x = if total_seqs > 0 { weighted_sum / (total_seqs as f64) } else { 0.5 * (min_x + max_x) };

    if state.hist_lower_bound <= 0.0 {
        state.hist_lower_bound = (min_x + 0.12 * (max_x - min_x)) as f32;
    }
    if state.hist_upper_bound <= 0.0 {
        state.hist_upper_bound = (max_x - 0.12 * (max_x - min_x)) as f32;
    }

    let mut export_req: Option<(String, String)> = None;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
        toolbar_group(ui, pal, "hist_bounds", |ui| {
            ui.label(RichText::new("Lower:").size(11.5).color(pal.ink_secondary));
            ui.add_sized(
                [75.0, 18.0],
                egui::Slider::new(&mut state.hist_lower_bound, (min_x as f32)..=(max_x as f32)).show_value(false),
            );
            ui.label(RichText::new(format!("{:.0}", state.hist_lower_bound)).monospace().size(11.0));
            ui.separator();
            ui.label(RichText::new("Upper:").size(11.5).color(pal.ink_secondary));
            ui.add_sized(
                [75.0, 18.0],
                egui::Slider::new(&mut state.hist_upper_bound, (min_x as f32)..=(max_x as f32)).show_value(false),
            );
            ui.label(RichText::new(format!("{:.0}", state.hist_upper_bound)).monospace().size(11.0));
        });

        toolbar_group(ui, pal, "hist_theme", |ui| {
            ui.selectable_value(&mut state.paper_theme, true, "Paper");
            ui.selectable_value(&mut state.paper_theme, false, "Dark");
        });

        toolbar_group(ui, pal, "hist_export", |ui| {
            if ui
                .small_button("Plot Script (.py)...")
                .on_hover_text("Save a standalone Python script to reproduce this 300-DPI histogram")
                .clicked()
            {
                let script = format!(
                    "#!/usr/bin/env python3\n\
\"\"\"Standalone reproduction script for the Histogram of Sequence Lengths (% Frequency).\n\n\
Generated by LocalBiolab. Requires: pip install matplotlib numpy\n\
Place next to sequence_lengths.tsv (or length_bins.tsv) and run: python reproduce_seq_stats_distribution.py\n\
\"\"\"\n\n\
from pathlib import Path\n\
import matplotlib.pyplot as plt\n\
import numpy as np\n\n\
HERE = Path(__file__).resolve().parent\n\
len_tsv = HERE / \"sequence_lengths.tsv\"\n\
arr = np.loadtxt(len_tsv, delimiter=\"\\t\", skiprows=1, usecols=1)\n\
weights = np.full(len(arr), 100.0 / max(1, len(arr)))\n\
mean_val = float(np.mean(arr))\n\
lower_bound = {lo:.0}\n\
upper_bound = {hi:.0}\n\n\
plt.rcParams.update({{\"figure.dpi\": 300, \"savefig.dpi\": 300, \"font.family\": \"sans-serif\", \"svg.fonttype\": \"none\"}})\n\
fig, ax = plt.subplots(figsize=(10.2, 5.6), dpi=300, facecolor=\"#FFFFFF\")\n\
ax.set_axisbelow(True)\n\
ax.grid(axis=\"both\", color=\"#B0B0B0\", lw=0.7, alpha=0.75, zorder=0)\n\
ax.hist(arr, bins=24, weights=weights, color=\"#82CBEB\", edgecolor=\"#000000\", lw=0.95, zorder=3)\n\
ax.axvline(mean_val, color=\"#EE0000\", ls=\"--\", lw=2.0, label=f\"Average: {{mean_val:.2f}}\", zorder=4)\n\
ax.axvline(lower_bound, color=\"#800080\", ls=\":\", lw=1.9, label=f\"Lower Bound: {{lower_bound}}\", zorder=4)\n\
ax.axvline(upper_bound, color=\"#800080\", ls=\":\", lw=1.9, label=f\"Upper Bound: {{upper_bound}}\", zorder=4)\n\
ax.set_xlabel(\"Sequence Length\", fontsize=11.0)\n\
ax.set_ylabel(\"% Frequency\", fontsize=11.0)\n\
ax.set_title(\"Histogram of Sequence Lengths\", fontsize=12.5, fontweight=\"bold\")\n\
ax.legend(loc=\"upper right\", frameon=True, facecolor=\"#FFFFFF\", edgecolor=\"#CCCCCC\", fontsize=9.2)\n\
fig.savefig(HERE / \"seq_stats_distribution.png\", dpi=300, facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n\
fig.savefig(HERE / \"seq_stats_distribution.svg\", facecolor=\"#FFFFFF\", bbox_inches=\"tight\")\n",
                    lo = state.hist_lower_bound,
                    hi = state.hist_upper_bound,
                );
                export_req = Some(("reproduce_seq_stats_distribution.py".to_string(), script));
            }
        });
    });

    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(6.0, 4.0);
        draw_kpi_pill(ui, pal, "Sequences", &format!("{total_seqs}"), false);
        draw_kpi_pill(ui, pal, "Average", &format!("{mean_x:.2}"), true);
        draw_kpi_pill(
            ui,
            pal,
            "Bounds",
            &format!("{:.0} – {:.0}", state.hist_lower_bound, state.hist_upper_bound),
            false,
        );
    });
    ui.add_space(6.0);

    let max_freq = bins.iter().map(|b| b.freq_pct).fold(5.0_f64, f64::max) * 1.15;
    let (frame_bg, plot_bg, axis_ink, muted_ink, grid_col) =
        plot_canvas_colors(pal, state.paper_theme);
    let spine_col = if state.paper_theme {
        Color32::from_rgb(0x11, 0x18, 0x27)
    } else {
        pal.border_strong
    };
    let mut hovered_bin: Option<&HistBin> = None;

    egui::Frame::new()
        .fill(frame_bg)
        .stroke(Stroke::new(1.0_f32, pal.border))
        .corner_radius(6)
        .inner_margin(Margin::same(10))
        .show(ui, |ui| {
            let avail = ui.available_size();
            let total_w = if avail.x.is_finite() { avail.x.clamp(280.0, 960.0) } else { 580.0 };
            let total_h = if avail.y.is_finite() {
                (avail.y - 36.0).clamp(240.0, 440.0)
            } else {
                330.0
            };
            let (rect, resp) = ui.allocate_exact_size(vec2(total_w, total_h), Sense::hover());
            let painter = ui.painter_at(rect);

            let pad_l = 52.0;
            let pad_r = 22.0;
            let pad_t = 28.0;
            let pad_b = 38.0;
            let plot = Rect::from_min_max(
                pos2(rect.left() + pad_l, rect.top() + pad_t),
                pos2(
                    (rect.right() - pad_r).max(rect.left() + pad_l + 60.0),
                    (rect.bottom() - pad_b).max(rect.top() + pad_t + 60.0),
                ),
            );
            painter.rect(
                plot,
                CornerRadius::ZERO,
                plot_bg,
                Stroke::new(1.0_f32, spine_col),
                egui::StrokeKind::Inside,
            );

            let to_px = |x: f64| -> f32 {
                let frac = ((x - min_x) / (max_x - min_x).max(1.0)).clamp(0.0, 1.0) as f32;
                plot.left() + frac * plot.width()
            };
            let to_py = |y: f64| -> f32 {
                let frac = (y / max_freq).clamp(0.0, 1.0) as f32;
                plot.bottom() - frac * plot.height()
            };

            for step in 0..=5 {
                let frac = step as f64 / 5.0;
                let xv = min_x + frac * (max_x - min_x);
                let gx = to_px(xv);
                painter.line_segment([pos2(gx, plot.top()), pos2(gx, plot.bottom())], Stroke::new(0.7_f32, grid_col));
                painter.text(pos2(gx, plot.bottom() + 6.0), Align2::CENTER_TOP, format!("{xv:.0}"), FontId::monospace(9.5), muted_ink);

                let yv = frac * max_freq;
                let gy = to_py(yv);
                painter.line_segment([pos2(plot.left(), gy), pos2(plot.right(), gy)], Stroke::new(0.7_f32, grid_col));
                painter.text(pos2(plot.left() - 6.0, gy), Align2::RIGHT_CENTER, format!("{yv:.0}"), FontId::monospace(9.5), muted_ink);
            }

            let ptr = resp.hover_pos();
            let sky_fill = Color32::from_rgb(0x82, 0xCB, 0xEB);
            for b in &bins {
                let x0 = to_px(b.lo);
                let x1 = to_px(b.hi).max(x0 + 2.0);
                let y0 = to_py(b.freq_pct);
                let bar_rect = Rect::from_min_max(pos2(x0, y0), pos2(x1, plot.bottom()));
                if ptr.map(|p| bar_rect.contains(p)).unwrap_or(false) {
                    hovered_bin = Some(b);
                }
                painter.rect(
                    bar_rect,
                    CornerRadius::ZERO,
                    sky_fill,
                    Stroke::new(1.0_f32, Color32::from_rgb(0x00, 0x00, 0x00)),
                    egui::StrokeKind::Inside,
                );
            }

            // Red dashed Average line + Purple dotted Lower/Upper bounds
            let x_avg = to_px(mean_x);
            draw_dashed_segment(&painter, pos2(x_avg, plot.top()), pos2(x_avg, plot.bottom()), Stroke::new(2.0_f32, Color32::from_rgb(0xEE, 0x00, 0x00)));
            let x_lo = to_px(state.hist_lower_bound as f64);
            let x_hi = to_px(state.hist_upper_bound as f64);
            let bound_stroke = Stroke::new(1.8_f32, Color32::from_rgb(0x80, 0x00, 0x80));
            draw_dashed_segment(&painter, pos2(x_lo, plot.top()), pos2(x_lo, plot.bottom()), bound_stroke);
            draw_dashed_segment(&painter, pos2(x_hi, plot.top()), pos2(x_hi, plot.bottom()), bound_stroke);

            // Title & Legend
            painter.text(
                pos2(plot.center().x, rect.top() + 4.0),
                Align2::CENTER_TOP,
                "Histogram of Sequence Lengths",
                FontId::proportional(12.0),
                axis_ink,
            );
            let leg_rect = Rect::from_min_size(pos2(plot.right() - 166.0, plot.top() + 8.0), vec2(158.0, 56.0));
            painter.rect(
                leg_rect,
                CornerRadius::same(4),
                plot_bg.gamma_multiply(0.94),
                Stroke::new(0.9_f32, pal.border),
                egui::StrokeKind::Inside,
            );
            let entries = [
                (Color32::from_rgb(0xEE, 0x00, 0x00), format!("Average: {mean_x:.2}")),
                (Color32::from_rgb(0x80, 0x00, 0x80), format!("Lower Bound: {:.0}", state.hist_lower_bound)),
                (Color32::from_rgb(0x80, 0x00, 0x80), format!("Upper Bound: {:.0}", state.hist_upper_bound)),
            ];
            for (li, (col, txt)) in entries.iter().enumerate() {
                let cy = leg_rect.top() + 12.0 + (li as f32) * 16.0;
                painter.line_segment([pos2(leg_rect.left() + 8.0, cy), pos2(leg_rect.left() + 24.0, cy)], Stroke::new(2.0_f32, *col));
                painter.text(pos2(leg_rect.left() + 30.0, cy), Align2::LEFT_CENTER, txt, FontId::proportional(9.8), axis_ink);
            }

            painter.text(pos2(plot.center().x, plot.bottom() + 22.0), Align2::CENTER_TOP, "Sequence Length", FontId::proportional(11.0), axis_ink);
            painter.text(pos2(plot.left() + 8.0, plot.top() + 6.0), Align2::LEFT_TOP, "% Frequency", FontId::proportional(10.0), muted_ink);
        });

    ui.add_space(4.0);
    let hover_txt = if let Some(hb) = hovered_bin {
        format!("Bin {} · {} sequence(s) · {:.2}% frequency", hb.label, hb.count, hb.freq_pct)
    } else {
        "Hover any histogram bar to inspect bin sequence count and % frequency.".to_string()
    };
    ui.label(RichText::new(hover_txt).size(11.5).color(pal.ink_secondary));
    export_req
}

fn format_json_scalar(val: &serde_json::Value) -> String {
    match val {
        serde_json::Value::Null => "null".to_string(),
        serde_json::Value::Bool(b) => b.to_string(),
        serde_json::Value::Number(n) => {
            if let Some(f) = n.as_f64() {
                if f.fract().abs() < 1e-9 && f.abs() < 1e12 {
                    format!("{}", f as i64)
                } else {
                    format!("{f:.4}").trim_end_matches('0').trim_end_matches('.').to_string()
                }
            } else {
                n.to_string()
            }
        }
        serde_json::Value::String(s) => s.clone(),
        _ => String::new(),
    }
}

fn json_highlight_metric(key: &str) -> bool {
    let k = key.to_ascii_lowercase();
    k.contains("verdict")
        || k.contains("status")
        || k.contains("pass")
        || k.contains("identity")
        || k.contains("rmsd")
        || k.contains("mfe")
        || k.contains("qed")
        || k.contains("affinity")
        || k.contains("score")
}

fn render_json_object_table(
    ui: &mut egui::Ui,
    pal: Palette,
    id_salt: (&str, &str),
    obj: &serde_json::Map<String, serde_json::Value>,
    query: &str,
) {
    egui::Grid::new(id_salt)
        .striped(true)
        .spacing(vec2(14.0, 5.0))
        .show(ui, |ui| {
            for (sk, sv) in obj {
                let key_lbl = pretty_header_name(sk);
                let val_str = if sv.is_object() || sv.is_array() {
                    serde_json::to_string(sv).unwrap_or_default()
                } else {
                    format_json_scalar(sv)
                };
                if !query.is_empty()
                    && !sk.to_ascii_lowercase().contains(query)
                    && !key_lbl.to_ascii_lowercase().contains(query)
                    && !val_str.to_ascii_lowercase().contains(query)
                {
                    continue;
                }
                ui.label(
                    RichText::new(key_lbl)
                        .font(semibold_font(ui.ctx(), 11.5))
                        .color(pal.ink_secondary),
                );
                let col = if val_str.eq_ignore_ascii_case("true") || val_str.eq_ignore_ascii_case("pass") {
                    pal.accent_ink
                } else if val_str.eq_ignore_ascii_case("false") || val_str.eq_ignore_ascii_case("fail") {
                    pal.error
                } else {
                    pal.ink
                };
                ui.add(
                    egui::Label::new(RichText::new(val_str).size(11.5).color(col)).wrap(),
                );
                ui.end_row();
            }
        });
}

fn render_json_array_section(
    ui: &mut egui::Ui,
    pal: Palette,
    sec_key: &str,
    arr: &[serde_json::Value],
    query: &str,
) {
    if arr.is_empty() {
        ui.label(RichText::new("(empty list)").size(11.5).color(pal.ink_secondary));
        return;
    }
    let all_objs = arr.iter().all(|v| v.is_object());
    if all_objs {
        let mut cols: Vec<String> = Vec::new();
        for item in arr.iter().take(40) {
            if let Some(m) = item.as_object() {
                for k in m.keys() {
                    if !cols.contains(k) && cols.len() < 10 {
                        cols.push(k.clone());
                    }
                }
            }
        }
        egui::ScrollArea::horizontal()
            .id_salt(("json_arr_h", sec_key))
            .show(ui, |ui| {
                egui::Grid::new(("json_arr_grid", sec_key))
                    .striped(true)
                    .spacing(vec2(14.0, 5.0))
                    .show(ui, |ui| {
                        for c in &cols {
                            ui.label(
                                RichText::new(pretty_header_name(c))
                                    .font(semibold_font(ui.ctx(), 11.5))
                                    .color(pal.ink),
                            );
                        }
                        ui.end_row();
                        for item in arr.iter().take(200) {
                            let Some(m) = item.as_object() else { continue };
                            if !query.is_empty() {
                                let hit = cols.iter().any(|c| {
                                    m.get(c)
                                        .map(|v| {
                                            if v.is_object() || v.is_array() {
                                                serde_json::to_string(v).unwrap_or_default()
                                            } else {
                                                format_json_scalar(v)
                                            }
                                            .to_ascii_lowercase()
                                            .contains(query)
                                        })
                                        .unwrap_or(false)
                                });
                                if !hit {
                                    continue;
                                }
                            }
                            for c in &cols {
                                let txt = match m.get(c) {
                                    Some(v) if v.is_object() || v.is_array() => {
                                        serde_json::to_string(v).unwrap_or_default()
                                    }
                                    Some(v) => format_json_scalar(v),
                                    None => "—".to_string(),
                                };
                                let clipped = if txt.chars().count() > 48 {
                                    format!("{}…", txt.chars().take(47).collect::<String>())
                                } else {
                                    txt
                                };
                                ui.label(RichText::new(clipped).size(11.5).color(pal.ink_secondary));
                            }
                            ui.end_row();
                        }
                    });
            });
        if arr.len() > 200 {
            ui.label(
                RichText::new(format!("Showing first 200 of {} rows — switch to 'Raw text' for complete JSON.", arr.len()))
                    .size(11.0)
                    .color(pal.ink_secondary),
            );
        }
    } else {
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
            for (idx, item) in arr.iter().take(120).enumerate() {
                let s = if item.is_object() || item.is_array() {
                    serde_json::to_string(item).unwrap_or_default()
                } else {
                    format_json_scalar(item)
                };
                if !query.is_empty() && !s.to_ascii_lowercase().contains(query) {
                    continue;
                }
                draw_kpi_pill(ui, pal, &format!("#{}", idx + 1), &s, false);
            }
        });
    }
}

pub fn draw_json_summary_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) {
    state.reset_for_file(filename);
    let parsed: Result<serde_json::Value, _> = serde_json::from_str(content);
    let Ok(root) = parsed else {
        ui.label(
            RichText::new("Unable to parse JSON summary — switch to 'Raw text' to inspect.")
                .size(12.5)
                .color(pal.ink_secondary),
        );
        return;
    };

    ui.horizontal(|ui| {
        ui.label(RichText::new("Filter JSON:").size(11.5).color(pal.ink_secondary));
        ui.add(
            egui::TextEdit::singleline(&mut state.search_query)
                .desired_width(240.0)
                .hint_text("Search key or value..."),
        );
        if !state.search_query.is_empty() && ui.small_button("×").clicked() {
            state.search_query.clear();
        }
    });
    ui.add_space(8.0);
    let q = state.search_query.trim().to_ascii_lowercase();

    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            if let Some(obj) = root.as_object() {
                let mut scalars: Vec<(&String, String)> = Vec::new();
                let mut nested: Vec<(&String, &serde_json::Value)> = Vec::new();
                for (k, v) in obj {
                    if v.is_object() || v.is_array() {
                        nested.push((k, v));
                    } else {
                        let s = format_json_scalar(v);
                        if q.is_empty()
                            || k.to_ascii_lowercase().contains(&q)
                            || pretty_header_name(k).to_ascii_lowercase().contains(&q)
                            || s.to_ascii_lowercase().contains(&q)
                        {
                            scalars.push((k, s));
                        }
                    }
                }

                if !scalars.is_empty() {
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = vec2(8.0, 8.0);
                        for (k, v) in &scalars {
                            let label = pretty_header_name(k);
                            let disp_v = if v.chars().count() > 48 {
                                format!("{}…", v.chars().take(47).collect::<String>())
                            } else {
                                v.clone()
                            };
                            draw_kpi_pill(ui, pal, &label, &disp_v, json_highlight_metric(k));
                        }
                    });
                    ui.add_space(10.0);
                }

                for (k, v) in nested {
                    let title = pretty_header_name(k);
                    let suffix = if let Some(arr) = v.as_array() {
                        format!(" ({} items)", arr.len())
                    } else if let Some(sub) = v.as_object() {
                        format!(" ({} fields)", sub.len())
                    } else {
                        String::new()
                    };
                    egui::CollapsingHeader::new(
                        RichText::new(format!("{title}{suffix}"))
                            .font(semibold_font(ui.ctx(), 12.5))
                            .color(pal.ink),
                    )
                    .id_salt(("json_sec", k))
                    .default_open(true)
                    .show(ui, |ui| {
                        egui::Frame::new()
                            .fill(pal.bg_input)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(6)
                            .inner_margin(Margin::same(10))
                            .show(ui, |ui| {
                                if let Some(sub) = v.as_object() {
                                    render_json_object_table(ui, pal, ("json_obj", k), sub, &q);
                                } else if let Some(arr) = v.as_array() {
                                    render_json_array_section(ui, pal, k, arr, &q);
                                }
                            });
                    });
                    ui.add_space(6.0);
                }
            } else if let Some(arr) = root.as_array() {
                egui::Frame::new()
                    .fill(pal.bg_input)
                    .stroke(Stroke::new(1.0_f32, pal.border))
                    .corner_radius(6)
                    .inner_margin(Margin::same(10))
                    .show(ui, |ui| render_json_array_section(ui, pal, "root", arr, &q));
            } else {
                let pretty = serde_json::to_string_pretty(&root).unwrap_or_else(|_| content.to_string());
                ui.add(
                    egui::Label::new(
                        RichText::new(pretty).monospace().size(12.0).color(pal.ink),
                    )
                    .selectable(true),
                );
            }
        });
}

#[derive(Clone)]
struct GbkFeature {
    kind: String,
    strand: &'static str,
    start: usize,
    end: usize,
    label: String,
    details: String,
}

#[derive(Default)]
struct GbkParsed {
    locus: String,
    length_bp: usize,
    topology: String,
    definition: String,
    accession: String,
    organism: String,
    seq_len: usize,
    gc_pct: Option<f32>,
    features: Vec<GbkFeature>,
}

fn parse_gbk_coords(raw: &str) -> (usize, usize, &'static str) {
    let strand = if raw.contains("complement(") { "-" } else { "+" };
    let mut nums: Vec<usize> = Vec::new();
    let mut cur = String::new();
    for ch in raw.chars() {
        if ch.is_ascii_digit() {
            cur.push(ch);
        } else if !cur.is_empty() {
            if let Ok(v) = cur.parse::<usize>() {
                nums.push(v);
            }
            cur.clear();
        }
    }
    if !cur.is_empty() {
        if let Ok(v) = cur.parse::<usize>() {
            nums.push(v);
        }
    }
    let start = nums.iter().copied().min().unwrap_or(1);
    let end = nums.iter().copied().max().unwrap_or(start);
    (start, end.max(start), strand)
}

fn gbk_feature_color(kind: &str) -> Color32 {
    match kind.to_ascii_lowercase().as_str() {
        "cds" | "gene" | "mat_peptide" => Color32::from_rgb(0x10, 0xB9, 0x81),
        "promoter" | "regulatory" | "tata_signal" => Color32::from_rgb(0xF5, 0x9E, 0x0B),
        "rbs" | "ribosome_binding_site" | "5'utr" => Color32::from_rgb(0x3B, 0x82, 0xF6),
        "terminator" | "3'utr" => Color32::from_rgb(0xEF, 0x44, 0x44),
        "rep_origin" | "ori" => Color32::from_rgb(0x8B, 0x5C, 0xF6),
        "primer_bind" | "misc_binding" => Color32::from_rgb(0x06, 0xB6, 0xD4),
        _ => Color32::from_rgb(0x64, 0x74, 0x8B),
    }
}

fn parse_genbank_text(content: &str) -> GbkParsed {
    let mut out = GbkParsed::default();
    let mut in_features = false;
    let mut in_origin = false;
    let mut active: Option<(String, String, Vec<(String, String)>)> = None;
    let mut last_qual_key: Option<String> = None;
    let mut atgc_total = 0usize;
    let mut gc_count = 0usize;

    let flush_feature = |act: &mut Option<(String, String, Vec<(String, String)>)>, dst: &mut Vec<GbkFeature>| {
        if let Some((kind, loc, quals)) = act.take() {
            let (start, end, strand) = parse_gbk_coords(&loc);
            let mut label = String::new();
            let mut details = Vec::new();
            for pref in ["label", "gene", "product", "note", "locus_tag"] {
                if let Some((_, val)) = quals.iter().find(|(k, _)| k == pref) {
                    if label.is_empty() {
                        label = val.clone();
                    } else {
                        details.push(format!("{pref}={val}"));
                    }
                }
            }
            for (k, v) in &quals {
                if !matches!(k.as_str(), "label" | "gene" | "product" | "note" | "locus_tag" | "translation") {
                    details.push(format!("{k}={v}"));
                }
            }
            if label.is_empty() {
                label = format!("{kind} ({start}..{end})");
            }
            dst.push(GbkFeature {
                kind,
                strand,
                start,
                end,
                label,
                details: details.join("; "),
            });
        }
    };

    for line in content.lines() {
        if line.starts_with("//") {
            flush_feature(&mut active, &mut out.features);
            in_features = false;
            in_origin = false;
            continue;
        }
        if in_origin {
            for ch in line.bytes() {
                match ch.to_ascii_lowercase() {
                    b'g' | b'c' => {
                        gc_count += 1;
                        atgc_total += 1;
                    }
                    b'a' | b't' | b'u' => {
                        atgc_total += 1;
                    }
                    _ => {}
                }
            }
            continue;
        }
        if line.starts_with("LOCUS") {
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() >= 2 {
                out.locus = toks[1].to_string();
            }
            for (i, w) in toks.iter().enumerate() {
                if *w == "bp" && i > 0 {
                    out.length_bp = toks[i - 1].parse().unwrap_or(0);
                }
                if matches!(*w, "circular" | "linear") {
                    out.topology = w.to_string();
                }
            }
        } else if line.starts_with("DEFINITION") {
            out.definition = line["DEFINITION".len()..].trim().to_string();
        } else if line.starts_with("ACCESSION") {
            out.accession = line["ACCESSION".len()..].trim().to_string();
        } else if line.trim_start().starts_with("ORGANISM") {
            out.organism = line.trim_start()["ORGANISM".len()..].trim().to_string();
        } else if line.starts_with("FEATURES") {
            in_features = true;
            in_origin = false;
        } else if line.starts_with("ORIGIN") {
            flush_feature(&mut active, &mut out.features);
            in_features = false;
            in_origin = true;
        } else if in_features {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            let leading_spaces = line.len() - line.trim_start().len();
            if leading_spaces <= 10 && !trimmed.starts_with('/') {
                flush_feature(&mut active, &mut out.features);
                last_qual_key = None;
                let mut parts = trimmed.split_whitespace();
                if let (Some(k), Some(loc)) = (parts.next(), parts.next()) {
                    active = Some((k.to_string(), loc.to_string(), Vec::new()));
                }
            } else if let Some((_, ref mut loc, ref mut quals)) = active {
                if trimmed.starts_with('/') {
                    let body = &trimmed[1..];
                    if let Some((qk, qv)) = body.split_once('=') {
                        let key = qk.trim().to_string();
                        let val = qv.trim().trim_matches('"').to_string();
                        last_qual_key = Some(key.clone());
                        quals.push((key, val));
                    } else {
                        let key = body.trim().to_string();
                        last_qual_key = Some(key.clone());
                        quals.push((key, "true".to_string()));
                    }
                } else if let Some(ref lk) = last_qual_key {
                    if let Some((_, prev_v)) = quals.iter_mut().rev().find(|(k, _)| k == lk) {
                        let frag = trimmed.trim_end_matches('"');
                        if !frag.is_empty() {
                            if !prev_v.is_empty() && lk != "translation" {
                                prev_v.push(' ');
                            }
                            prev_v.push_str(frag);
                        }
                    }
                } else {
                    loc.push_str(trimmed);
                }
            }
        }
    }
    flush_feature(&mut active, &mut out.features);
    out.seq_len = atgc_total;
    if out.length_bp == 0 {
        out.length_bp = out.seq_len;
    }
    if atgc_total > 0 {
        out.gc_pct = Some(100.0 * (gc_count as f32) / (atgc_total as f32));
    }
    out
}

pub fn draw_genbank_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) {
    let is_new_file = state.file_key != filename;
    state.reset_for_file(filename);
    let gbk = parse_genbank_text(content);
    if is_new_file {
        state.gbk_circular = gbk.topology.eq_ignore_ascii_case("circular");
    }

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(8.0, 4.0);
        let len_s = if gbk.length_bp > 0 {
            format!("{} bp", gbk.length_bp)
        } else {
            "—".to_string()
        };
        draw_kpi_pill(ui, pal, "Length:", &len_s, true);
        if let Some(gc) = gbk.gc_pct {
            draw_kpi_pill(ui, pal, "GC:", &format!("{gc:.1}%"), false);
        }
        draw_kpi_pill(ui, pal, "Features:", &gbk.features.len().to_string(), false);
        if !gbk.locus.is_empty() {
            draw_kpi_pill(ui, pal, "Locus:", &gbk.locus, false);
        }
        toolbar_group(ui, pal, "gbk_view_mode", |ui| {
            ui.label(RichText::new("View:").size(11.5).color(pal.ink_secondary));
            ui.selectable_value(&mut state.gbk_circular, true, "Circular");
            ui.selectable_value(&mut state.gbk_circular, false, "Linear");
        });
    });
    if !gbk.definition.is_empty() || !gbk.organism.is_empty() {
        ui.add_space(4.0);
        let meta = if !gbk.definition.is_empty() {
            gbk.definition.as_str()
        } else {
            gbk.organism.as_str()
        };
        ui.label(RichText::new(meta).size(11.5).color(pal.ink_secondary));
    }
    ui.add_space(8.0);

    let plot_w = ui.available_width().max(260.0);
    let total_len = gbk.length_bp.max(1) as f32;
    let mut hover_txt: Option<String> = None;

    if state.gbk_circular {
        let circ_h = 250.0_f32;
        let (rect, resp) = ui.allocate_exact_size(vec2(plot_w, circ_h), Sense::hover());
        let p = ui.painter_at(rect);
        p.rect(
            rect,
            CornerRadius::same(6),
            pal.bg_input,
            Stroke::new(1.0_f32, pal.border),
            egui::StrokeKind::Inside,
        );
        let center = pos2(rect.left() + (rect.width() * 0.40).min(rect.width() - 120.0), rect.center().y);
        let base_r = ((rect.height() * 0.36).min(rect.width() * 0.25)).max(48.0);
        p.circle_stroke(center, base_r, Stroke::new(2.0_f32, pal.border_strong));

        for t in 0..4 {
            let ang = -std::f32::consts::FRAC_PI_2 + (t as f32) * std::f32::consts::FRAC_PI_2;
            let (sin_a, cos_a) = ang.sin_cos();
            let p0 = center + vec2(cos_a * (base_r - 4.0), sin_a * (base_r - 4.0));
            let p1 = center + vec2(cos_a * (base_r + 4.0), sin_a * (base_r + 4.0));
            p.line_segment([p0, p1], Stroke::new(1.0_f32, pal.ink_secondary));
            let bp = (((t as f32) / 4.0) * total_len).round() as usize;
            let tp = center + vec2(cos_a * (base_r + 14.0), sin_a * (base_r + 14.0));
            p.text(tp, Align2::CENTER_CENTER, format!("{bp}"), FontId::monospace(9.0), pal.ink_secondary);
        }

        let title_c = if gbk.locus.is_empty() { filename } else { gbk.locus.as_str() };
        p.text(center + vec2(0.0, -7.0), Align2::CENTER_CENTER, title_c, semibold_font(ui.ctx(), 11.5), pal.ink);
        p.text(
            center + vec2(0.0, 9.0),
            Align2::CENTER_CENTER,
            format!("{} bp", gbk.length_bp),
            FontId::monospace(10.0),
            pal.ink_secondary,
        );

        let ptr = resp.hover_pos();
        let track_radii = [base_r + 16.0, base_r - 14.0, base_r + 28.0, base_r - 25.0];
        for (idx, f) in gbk
            .features
            .iter()
            .filter(|f| f.kind.to_ascii_lowercase() != "source")
            .enumerate()
        {
            let rad = track_radii[idx % track_radii.len()];
            let a0 = -std::f32::consts::FRAC_PI_2
                + ((f.start.saturating_sub(1) as f32) / total_len).clamp(0.0, 1.0) * std::f32::consts::TAU;
            let a1 = -std::f32::consts::FRAC_PI_2
                + ((f.end as f32) / total_len).clamp(0.0, 1.0) * std::f32::consts::TAU;
            let span = (a1 - a0).max(0.06);
            let steps = ((span * rad) / 4.0).round().clamp(6.0, 40.0) as usize;
            let mut pts = Vec::with_capacity(steps + 1);
            for s in 0..=steps {
                let ang = a0 + span * (s as f32 / steps as f32);
                pts.push(center + vec2(ang.cos() * rad, ang.sin() * rad));
            }
            let col = gbk_feature_color(&f.kind);
            p.add(egui::Shape::line(pts.clone(), Stroke::new(6.5_f32, col.gamma_multiply(0.9))));

            if let Some(pos) = ptr {
                if pts.iter().any(|pt| pt.distance(pos) <= 7.0) {
                    hover_txt = Some(format!(
                        "[{}] {} ({}) • {}..{} ({} bp)\n{}",
                        f.kind,
                        f.label,
                        f.strand,
                        f.start,
                        f.end,
                        f.end.saturating_sub(f.start) + 1,
                        f.details
                    ));
                }
            }
        }

        // Right-side feature legend
        let leg_x = (center.x + base_r + 54.0).min(rect.right() - 150.0);
        let legend_items = [
            ("CDS / Gene", "cds"),
            ("Promoter", "promoter"),
            ("RBS / 5'UTR", "rbs"),
            ("Terminator", "terminator"),
            ("Ori", "rep_origin"),
            ("Primer", "primer_bind"),
        ];
        for (li, (lbl, kind)) in legend_items.iter().enumerate() {
            let cy = rect.top() + 26.0 + (li as f32) * 20.0;
            if cy > rect.bottom() - 14.0 {
                break;
            }
            p.rect_filled(
                Rect::from_min_size(pos2(leg_x, cy - 4.0), vec2(12.0, 8.0)),
                CornerRadius::same(2),
                gbk_feature_color(kind),
            );
            p.text(pos2(leg_x + 18.0, cy), Align2::LEFT_CENTER, *lbl, FontId::proportional(10.5), pal.ink_secondary);
        }
        if let Some(tip) = hover_txt {
            resp.on_hover_text(tip);
        }
    } else {
        // Linear Feature Track Map
        let track_h = 152.0_f32;
        let (rect, resp) = ui.allocate_exact_size(vec2(plot_w, track_h), Sense::hover());
        let p = ui.painter_at(rect);
        p.rect(
            rect,
            CornerRadius::same(6),
            pal.bg_input,
            Stroke::new(1.0_f32, pal.border),
            egui::StrokeKind::Inside,
        );
        let inner = rect.shrink2(vec2(18.0, 14.0));
        let ruler_y = inner.bottom() - 18.0;
        p.line_segment(
            [pos2(inner.left(), ruler_y), pos2(inner.right(), ruler_y)],
            Stroke::new(2.0_f32, pal.border_strong),
        );
        for t in 0..=4 {
            let frac = (t as f32) / 4.0;
            let x = inner.left() + frac * inner.width();
            p.line_segment([pos2(x, ruler_y - 3.0), pos2(x, ruler_y + 4.0)], Stroke::new(1.0_f32, pal.ink_secondary));
            let bp = ((frac * total_len).round() as usize).max(if t == 0 { 1 } else { 0 });
            p.text(
                pos2(x, ruler_y + 7.0),
                if t == 0 { Align2::LEFT_TOP } else if t == 4 { Align2::RIGHT_TOP } else { Align2::CENTER_TOP },
                format!("{bp} bp"),
                FontId::monospace(9.5),
                pal.ink_secondary,
            );
        }

        let lanes = 4usize;
        let lane_h = ((ruler_y - inner.top() - 8.0) / (lanes as f32)).clamp(14.0, 24.0);
        let ptr = resp.hover_pos();
        for (idx, f) in gbk.features.iter().filter(|f| f.kind.to_ascii_lowercase() != "source").enumerate() {
            let lane = idx % lanes;
            let x0 = inner.left() + (((f.start.saturating_sub(1)) as f32) / total_len).clamp(0.0, 1.0) * inner.width();
            let x1 = inner.left() + ((f.end as f32) / total_len).clamp(0.0, 1.0) * inner.width();
            let x_hi = x1.max(x0 + 5.0).min(inner.right());
            let y0 = inner.top() + (lane as f32) * lane_h + 2.0;
            let r = Rect::from_min_max(pos2(x0, y0), pos2(x_hi, y0 + lane_h - 5.0));
            let col = gbk_feature_color(&f.kind);
            p.rect(
                r,
                CornerRadius::same(3),
                col.gamma_multiply(0.85),
                Stroke::new(1.0_f32, col),
                egui::StrokeKind::Inside,
            );
            if r.width() >= 42.0 {
                let dir_lbl = format!("{} {}", if f.strand == "-" { "◀" } else { "▶" }, f.label);
                p.text(
                    r.left_center() + vec2(4.0, 0.0),
                    Align2::LEFT_CENTER,
                    dir_lbl,
                    FontId::proportional(10.0),
                    Color32::WHITE,
                );
            }
            if let Some(pos) = ptr {
                if r.contains(pos) {
                    hover_txt = Some(format!(
                        "[{}] {} ({}) • {}..{} ({} bp)\n{}",
                        f.kind,
                        f.label,
                        f.strand,
                        f.start,
                        f.end,
                        f.end.saturating_sub(f.start) + 1,
                        f.details
                    ));
                }
            }
        }
        if let Some(tip) = hover_txt {
            resp.on_hover_text(tip);
        }
    }

    ui.add_space(8.0);
    ui.horizontal(|ui| {
        ui.label(RichText::new("Filter features:").size(11.5).color(pal.ink_secondary));
        ui.add(
            egui::TextEdit::singleline(&mut state.search_query)
                .desired_width(220.0)
                .hint_text("Type, label, or product..."),
        );
    });
    ui.add_space(6.0);

    let q = state.search_query.trim().to_ascii_lowercase();
    egui::ScrollArea::both().max_height(260.0).show(ui, |ui| {
        egui::Grid::new("gbk_features_grid")
            .striped(true)
            .spacing(vec2(12.0, 4.0))
            .show(ui, |ui| {
                for hdr in ["Type", "Label", "Strand", "Start", "End", "Len (bp)", "Details"] {
                    ui.label(RichText::new(hdr).font(semibold_font(ui.ctx(), 11.5)).color(pal.ink));
                }
                ui.end_row();
                for f in &gbk.features {
                    if !q.is_empty()
                        && !f.kind.to_ascii_lowercase().contains(&q)
                        && !f.label.to_ascii_lowercase().contains(&q)
                        && !f.details.to_ascii_lowercase().contains(&q)
                    {
                        continue;
                    }
                    ui.label(RichText::new(&f.kind).size(11.5).color(gbk_feature_color(&f.kind)));
                    ui.label(RichText::new(&f.label).size(11.5).color(pal.ink));
                    ui.label(RichText::new(f.strand).monospace().size(11.5).color(pal.ink_secondary));
                    ui.label(RichText::new(f.start.to_string()).monospace().size(11.5).color(pal.ink_secondary));
                    ui.label(RichText::new(f.end.to_string()).monospace().size(11.5).color(pal.ink_secondary));
                    ui.label(RichText::new((f.end.saturating_sub(f.start) + 1).to_string()).monospace().size(11.5).color(pal.ink_secondary));
                    ui.label(RichText::new(&f.details).size(11.0).color(pal.ink_secondary));
                    ui.end_row();
                }
            });
    });
}

struct SamRead {
    qname: String,
    flag: u32,
    rname: String,
    pos: usize,
    mapq: u8,
    cigar: String,
    seq_len: usize,
    mapped: bool,
    strand: &'static str,
}

fn parse_sam_text(content: &str) -> (Vec<(String, usize)>, Vec<SamRead>) {
    let mut contigs: Vec<(String, usize)> = Vec::new();
    let mut reads: Vec<SamRead> = Vec::new();
    for line in content.lines() {
        let s = line.trim_end();
        if s.is_empty() {
            continue;
        }
        if s.starts_with("@SQ") {
            let mut sn = String::new();
            let mut ln = 0usize;
            for tok in s.split('\t').skip(1) {
                if let Some(v) = tok.strip_prefix("SN:") {
                    sn = v.to_string();
                } else if let Some(v) = tok.strip_prefix("LN:") {
                    ln = v.parse().unwrap_or(0);
                }
            }
            if !sn.is_empty() {
                contigs.push((sn, ln));
            }
            continue;
        }
        if s.starts_with('@') {
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 10 {
            continue;
        }
        let flag = cols[1].parse::<u32>().unwrap_or(0);
        let rname = cols[2].to_string();
        let pos = cols[3].parse::<usize>().unwrap_or(0);
        let mapq = cols[4].parse::<u8>().unwrap_or(0);
        let cigar = cols[5].to_string();
        let seq_len = if cols[9] == "*" { 0 } else { cols[9].len() };
        let mapped = (flag & 0x4) == 0 && rname != "*" && pos > 0;
        let strand = if (flag & 0x10) != 0 { "-" } else { "+" };
        reads.push(SamRead {
            qname: cols[0].to_string(),
            flag,
            rname,
            pos,
            mapq,
            cigar,
            seq_len,
            mapped,
            strand,
        });
    }
    (contigs, reads)
}

pub fn draw_sam_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) {
    state.reset_for_file(filename);
    let (contigs, reads) = parse_sam_text(content);

    let total = reads.len();
    let mapped_cnt = reads.iter().filter(|r| r.mapped).count();
    let mapped_pct = if total > 0 { 100.0 * (mapped_cnt as f32) / (total as f32) } else { 0.0 };
    let mean_mapq = if mapped_cnt > 0 {
        reads.iter().filter(|r| r.mapped).map(|r| r.mapq as f32).sum::<f32>() / (mapped_cnt as f32)
    } else {
        0.0
    };
    let mean_len = if total > 0 {
        reads.iter().map(|r| r.seq_len as f32).sum::<f32>() / (total as f32)
    } else {
        0.0
    };

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(8.0, 4.0);
        draw_kpi_pill(ui, pal, "Reads:", &total.to_string(), true);
        draw_kpi_pill(ui, pal, "Mapped:", &format!("{mapped_cnt} ({mapped_pct:.1}%)"), false);
        draw_kpi_pill(ui, pal, "Mean MAPQ:", &format!("{mean_mapq:.1}"), false);
        draw_kpi_pill(ui, pal, "Mean Len:", &format!("{mean_len:.0} bp"), false);
        draw_kpi_pill(ui, pal, "Contigs:", &contigs.len().to_string(), false);
    });
    ui.add_space(8.0);

    // Determine primary reference contig for coverage histogram
    let (primary_ref, ref_len) = if let Some((sn, ln)) = contigs.first() {
        let inferred = reads
            .iter()
            .filter(|r| r.mapped && &r.rname == sn)
            .map(|r| r.pos + r.seq_len)
            .max()
            .unwrap_or(1);
        (sn.clone(), (*ln).max(inferred).max(1))
    } else if let Some(first_mapped) = reads.iter().find(|r| r.mapped) {
        let max_end = reads
            .iter()
            .filter(|r| r.mapped && r.rname == first_mapped.rname)
            .map(|r| r.pos + r.seq_len)
            .max()
            .unwrap_or(1);
        (first_mapped.rname.clone(), max_end.max(1))
    } else {
        ("unmapped".to_string(), 1)
    };

    // Binned coverage depth (32 bins) & MAPQ distribution (5 bins)
    let n_bins = 32usize;
    let mut cov_bins = vec![0usize; n_bins];
    for r in reads.iter().filter(|r| r.mapped && r.rname == primary_ref) {
        let b0 = (((r.pos.saturating_sub(1)) * n_bins) / ref_len).min(n_bins - 1);
        let b1 = ((((r.pos + r.seq_len.max(1)).saturating_sub(1)) * n_bins) / ref_len).min(n_bins - 1);
        for b in b0..=b1 {
            cov_bins[b] += 1;
        }
    }
    let mut mapq_bins = [0usize; 5];
    for r in reads.iter().filter(|r| r.mapped) {
        match r.mapq {
            0 => mapq_bins[0] += 1,
            1..=19 => mapq_bins[1] += 1,
            20..=39 => mapq_bins[2] += 1,
            40..=59 => mapq_bins[3] += 1,
            _ => mapq_bins[4] += 1,
        }
    }

    let avail_w = ui.available_width().max(320.0);
    let left_w = (avail_w * 0.62 - 6.0).max(180.0);
    let right_w = (avail_w - left_w - 8.0).max(120.0);
    ui.horizontal_top(|ui| {
        ui.spacing_mut().item_spacing.x = 8.0;
        let (cov_rect, _) = ui.allocate_exact_size(vec2(left_w, 136.0), Sense::hover());
        let pc = ui.painter_at(cov_rect);
        pc.rect(cov_rect, CornerRadius::same(6), pal.bg_input, Stroke::new(1.0_f32, pal.border), egui::StrokeKind::Inside);
        pc.text(cov_rect.left_top() + vec2(10.0, 6.0), Align2::LEFT_TOP, format!("Coverage Depth ({primary_ref}, {ref_len} bp)"), FontId::proportional(11.0), pal.ink);
        let inner_c = Rect::from_min_max(cov_rect.min + vec2(12.0, 26.0), cov_rect.max - vec2(12.0, 14.0));
        let max_cov = (*cov_bins.iter().max().unwrap_or(&1)).max(1) as f32;
        let bw = inner_c.width() / (n_bins as f32);
        for (i, &cnt) in cov_bins.iter().enumerate() {
            let bh = ((cnt as f32) / max_cov) * inner_c.height();
            let br = Rect::from_min_max(
                pos2(inner_c.left() + (i as f32) * bw + 0.5, inner_c.bottom() - bh),
                pos2(inner_c.left() + ((i + 1) as f32) * bw - 0.5, inner_c.bottom()),
            );
            pc.rect_filled(br, CornerRadius::same(1), Color32::from_rgb(0x0D, 0x94, 0x88));
        }

        let (mq_rect, _) = ui.allocate_exact_size(vec2(right_w, 136.0), Sense::hover());
        let pm = ui.painter_at(mq_rect);
        pm.rect(mq_rect, CornerRadius::same(6), pal.bg_input, Stroke::new(1.0_f32, pal.border), egui::StrokeKind::Inside);
        pm.text(mq_rect.left_top() + vec2(10.0, 6.0), Align2::LEFT_TOP, "MAPQ Distribution", FontId::proportional(11.0), pal.ink);
        let inner_m = Rect::from_min_max(mq_rect.min + vec2(10.0, 26.0), mq_rect.max - vec2(10.0, 22.0));
        let max_mq = (*mapq_bins.iter().max().unwrap_or(&1)).max(1) as f32;
        let mq_labels = ["0", "1-19", "20-39", "40-59", "60+"];
        let mbw = inner_m.width() / 5.0;
        for (i, (&cnt, lbl)) in mapq_bins.iter().zip(mq_labels).enumerate() {
            let bh = ((cnt as f32) / max_mq) * inner_m.height();
            let br = Rect::from_min_max(
                pos2(inner_m.left() + (i as f32) * mbw + 3.0, inner_m.bottom() - bh),
                pos2(inner_m.left() + ((i + 1) as f32) * mbw - 3.0, inner_m.bottom()),
            );
            let col = if i == 0 { pal.warn } else { Color32::from_rgb(0x3B, 0x82, 0xF6) };
            pm.rect_filled(br, CornerRadius::same(2), col);
            pm.text(pos2(br.center().x, inner_m.bottom() + 4.0), Align2::CENTER_TOP, lbl, FontId::monospace(9.0), pal.ink_secondary);
        }
    });

    ui.add_space(8.0);
    ui.horizontal(|ui| {
        ui.label(RichText::new("Filter reads:").size(11.5).color(pal.ink_secondary));
        ui.add(
            egui::TextEdit::singleline(&mut state.search_query)
                .desired_width(220.0)
                .hint_text("Read name, contig, or CIGAR..."),
        );
    });
    ui.add_space(6.0);

    let q = state.search_query.trim().to_ascii_lowercase();
    egui::ScrollArea::both().max_height(250.0).show(ui, |ui| {
        egui::Grid::new("sam_reads_grid")
            .striped(true)
            .spacing(vec2(12.0, 4.0))
            .show(ui, |ui| {
                for hdr in ["Read ID", "Ref", "Pos", "MAPQ", "Strand", "CIGAR", "Len", "Status"] {
                    ui.label(RichText::new(hdr).font(semibold_font(ui.ctx(), 11.5)).color(pal.ink));
                }
                ui.end_row();
                for r in reads.iter().take(400) {
                    if !q.is_empty()
                        && !r.qname.to_ascii_lowercase().contains(&q)
                        && !r.rname.to_ascii_lowercase().contains(&q)
                        && !r.cigar.to_ascii_lowercase().contains(&q)
                    {
                        continue;
                    }
                    let st_txt = if r.mapped { "Mapped" } else { "Unmapped" };
                    let st_col = if r.mapped { pal.accent_ink } else { pal.warn };
                    ui.label(RichText::new(&r.qname).monospace().size(11.0).color(pal.ink));
                    ui.label(RichText::new(&r.rname).size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(r.pos.to_string()).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(r.mapq.to_string()).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(r.strand).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(&r.cigar).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(r.seq_len.to_string()).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(format!("{st_txt} (0x{:x})", r.flag)).size(11.0).color(st_col));
                    ui.end_row();
                }
            });
    });
}

struct FastqRecord {
    id: String,
    seq: String,
    len: usize,
    mean_q: f32,
    gc_pct: f32,
}

fn parse_fastq_text(content: &str) -> (Vec<FastqRecord>, Vec<f32>, f32) {
    let lines: Vec<&str> = content.lines().collect();
    let mut recs: Vec<FastqRecord> = Vec::new();
    let mut pos_sum: Vec<f64> = Vec::new();
    let mut pos_cnt: Vec<usize> = Vec::new();
    let mut q30_bases = 0usize;
    let mut total_bases = 0usize;

    let mut i = 0usize;
    while i + 3 < lines.len() && recs.len() < 5000 {
        let h = lines[i].trim();
        let seq = lines[i + 1].trim();
        let plus = lines[i + 2].trim();
        let qual = lines[i + 3].trim();
        if !h.starts_with('@') || !plus.starts_with('+') {
            i += 1;
            continue;
        }
        let n = seq.len().min(qual.len());
        if n > 0 {
            if pos_sum.len() < n {
                pos_sum.resize(n, 0.0);
                pos_cnt.resize(n, 0);
            }
            let mut q_sum = 0.0_f64;
            let mut gc = 0usize;
            for (b_idx, (&sb, &qb)) in seq.as_bytes()[..n].iter().zip(&qual.as_bytes()[..n]).enumerate() {
                let qv = qb.saturating_sub(33) as f64;
                q_sum += qv;
                pos_sum[b_idx] += qv;
                pos_cnt[b_idx] += 1;
                total_bases += 1;
                if qv >= 30.0 {
                    q30_bases += 1;
                }
                if matches!(sb.to_ascii_uppercase(), b'G' | b'C') {
                    gc += 1;
                }
            }
            recs.push(FastqRecord {
                id: h[1..].split_whitespace().next().unwrap_or("read").to_string(),
                seq: seq.to_string(),
                len: n,
                mean_q: (q_sum / n as f64) as f32,
                gc_pct: 100.0 * (gc as f32) / (n as f32),
            });
        }
        i += 4;
    }

    let per_base: Vec<f32> = pos_sum
        .iter()
        .zip(&pos_cnt)
        .map(|(&s, &c)| if c > 0 { (s / c as f64) as f32 } else { 0.0 })
        .collect();
    let q30_pct = if total_bases > 0 {
        100.0 * (q30_bases as f32) / (total_bases as f32)
    } else {
        0.0
    };
    (recs, per_base, q30_pct)
}

pub fn draw_fastq_viewer(
    ui: &mut egui::Ui,
    pal: Palette,
    filename: &str,
    content: &str,
    state: &mut TableViewState,
) {
    state.reset_for_file(filename);
    let (recs, per_base_q, q30_pct) = parse_fastq_text(content);
    let total_reads = recs.len();
    let total_bases: usize = recs.iter().map(|r| r.len).sum();
    let mean_len = if total_reads > 0 { total_bases as f32 / total_reads as f32 } else { 0.0 };
    let mean_q = if total_reads > 0 {
        recs.iter().map(|r| r.mean_q).sum::<f32>() / total_reads as f32
    } else {
        0.0
    };
    let mean_gc = if total_reads > 0 {
        recs.iter().map(|r| r.gc_pct).sum::<f32>() / total_reads as f32
    } else {
        0.0
    };

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = vec2(8.0, 4.0);
        draw_kpi_pill(ui, pal, "Reads:", &total_reads.to_string(), true);
        draw_kpi_pill(ui, pal, "Bases:", &total_bases.to_string(), false);
        draw_kpi_pill(ui, pal, "Mean Len:", &format!("{mean_len:.1} bp"), false);
        draw_kpi_pill(ui, pal, "Mean Q:", &format!("{mean_q:.1}"), mean_q >= 28.0);
        draw_kpi_pill(ui, pal, "Q30:", &format!("{q30_pct:.1}%"), false);
        draw_kpi_pill(ui, pal, "GC:", &format!("{mean_gc:.1}%"), false);
    });
    ui.add_space(8.0);

    let avail_w = ui.available_width().max(320.0);
    let left_w = (avail_w * 0.62 - 6.0).max(180.0);
    let right_w = (avail_w - left_w - 8.0).max(120.0);
    ui.horizontal_top(|ui| {
        ui.spacing_mut().item_spacing.x = 8.0;
        let (q_rect, _) = ui.allocate_exact_size(vec2(left_w, 152.0), Sense::hover());
        let pq = ui.painter_at(q_rect);
        pq.rect(q_rect, CornerRadius::same(6), pal.bg_input, Stroke::new(1.0_f32, pal.border), egui::StrokeKind::Inside);
        pq.text(q_rect.left_top() + vec2(10.0, 6.0), Align2::LEFT_TOP, "Per-Base Mean Phred Quality", FontId::proportional(11.0), pal.ink);

        let inner_q = Rect::from_min_max(q_rect.min + vec2(32.0, 26.0), q_rect.max - vec2(12.0, 20.0));
        let max_q = 42.0_f32;
        let q_to_y = |qv: f32| inner_q.bottom() - (qv / max_q).clamp(0.0, 1.0) * inner_q.height();
        let band_g = Rect::from_min_max(pos2(inner_q.left(), q_to_y(42.0)), pos2(inner_q.right(), q_to_y(28.0)));
        let band_a = Rect::from_min_max(pos2(inner_q.left(), q_to_y(28.0)), pos2(inner_q.right(), q_to_y(20.0)));
        let band_r = Rect::from_min_max(pos2(inner_q.left(), q_to_y(20.0)), pos2(inner_q.right(), q_to_y(0.0)));
        pq.rect_filled(band_g, CornerRadius::ZERO, Color32::from_rgba_unmultiplied(0x10, 0xB9, 0x81, 22));
        pq.rect_filled(band_a, CornerRadius::ZERO, Color32::from_rgba_unmultiplied(0xF5, 0x9E, 0x0B, 22));
        pq.rect_filled(band_r, CornerRadius::ZERO, Color32::from_rgba_unmultiplied(0xEF, 0x44, 0x44, 22));

        for qtick in [10.0_f32, 20.0, 30.0, 40.0] {
            let y = q_to_y(qtick);
            pq.text(pos2(inner_q.left() - 4.0, y), Align2::RIGHT_CENTER, format!("{qtick:.0}"), FontId::monospace(9.0), pal.ink_secondary);
        }
        if per_base_q.len() >= 2 {
            let n = per_base_q.len() as f32;
            let pts: Vec<Pos2> = per_base_q
                .iter()
                .enumerate()
                .map(|(i, &qv)| pos2(inner_q.left() + ((i as f32) / (n - 1.0)) * inner_q.width(), q_to_y(qv)))
                .collect();
            pq.add(egui::Shape::line(pts, Stroke::new(1.8_f32, Color32::from_rgb(0x25, 0x63, 0xEB))));
        }

        let (l_rect, _) = ui.allocate_exact_size(vec2(right_w, 152.0), Sense::hover());
        let pl = ui.painter_at(l_rect);
        pl.rect(l_rect, CornerRadius::same(6), pal.bg_input, Stroke::new(1.0_f32, pal.border), egui::StrokeKind::Inside);
        pl.text(l_rect.left_top() + vec2(10.0, 6.0), Align2::LEFT_TOP, "Read Length Distribution", FontId::proportional(11.0), pal.ink);
        let inner_l = Rect::from_min_max(l_rect.min + vec2(12.0, 26.0), l_rect.max - vec2(12.0, 22.0));
        let min_l = recs.iter().map(|r| r.len).min().unwrap_or(0);
        let max_l = recs.iter().map(|r| r.len).max().unwrap_or(min_l + 1).max(min_l + 1);
        let nbins = 12usize;
        let mut bins = vec![0usize; nbins];
        for r in &recs {
            let frac = (r.len - min_l) as f32 / (max_l - min_l).max(1) as f32;
            let b = ((frac * (nbins as f32 - 1.0)).round() as usize).min(nbins - 1);
            bins[b] += 1;
        }
        let max_b = (*bins.iter().max().unwrap_or(&1)).max(1) as f32;
        let bw = inner_l.width() / nbins as f32;
        for (bi, &cnt) in bins.iter().enumerate() {
            let bh = (cnt as f32 / max_b) * inner_l.height();
            let br = Rect::from_min_max(
                pos2(inner_l.left() + bi as f32 * bw + 1.0, inner_l.bottom() - bh),
                pos2(inner_l.left() + (bi + 1) as f32 * bw - 1.0, inner_l.bottom()),
            );
            pl.rect_filled(br, CornerRadius::same(2), Color32::from_rgb(0x0D, 0x94, 0x88));
        }
        pl.text(pos2(inner_l.left(), inner_l.bottom() + 4.0), Align2::LEFT_TOP, format!("{min_l} bp"), FontId::monospace(9.0), pal.ink_secondary);
        pl.text(pos2(inner_l.right(), inner_l.bottom() + 4.0), Align2::RIGHT_TOP, format!("{max_l} bp"), FontId::monospace(9.0), pal.ink_secondary);
    });

    ui.add_space(8.0);
    ui.horizontal(|ui| {
        ui.label(RichText::new("Filter reads:").size(11.5).color(pal.ink_secondary));
        ui.add(
            egui::TextEdit::singleline(&mut state.search_query)
                .desired_width(220.0)
                .hint_text("Read ID or motif..."),
        );
    });
    ui.add_space(6.0);

    let q = state.search_query.trim().to_ascii_lowercase();
    egui::ScrollArea::both().max_height(240.0).show(ui, |ui| {
        egui::Grid::new("fastq_reads_grid")
            .striped(true)
            .spacing(vec2(14.0, 4.0))
            .show(ui, |ui| {
                for hdr in ["Read ID", "Len (bp)", "Mean Q", "GC %", "Sequence"] {
                    ui.label(RichText::new(hdr).font(semibold_font(ui.ctx(), 11.5)).color(pal.ink));
                }
                ui.end_row();
                for r in recs.iter().take(300) {
                    if !q.is_empty()
                        && !r.id.to_ascii_lowercase().contains(&q)
                        && !r.seq.to_ascii_lowercase().contains(&q)
                    {
                        continue;
                    }
                    let seq_preview = truncate_preview_chars(&r.seq, 64);
                    let q_col = if r.mean_q >= 28.0 { pal.accent_ink } else if r.mean_q >= 20.0 { pal.warn } else { pal.error };
                    ui.label(RichText::new(&r.id).monospace().size(11.0).color(pal.ink));
                    ui.label(RichText::new(r.len.to_string()).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(format!("{:.1}", r.mean_q)).monospace().size(11.0).color(q_col));
                    ui.label(RichText::new(format!("{:.1}%", r.gc_pct)).monospace().size(11.0).color(pal.ink_secondary));
                    ui.label(RichText::new(seq_preview).monospace().size(11.0).color(pal.ink_secondary));
                    ui.end_row();
                }
            });
    });
}

fn truncate_preview_chars(s: &str, max_chars: usize) -> String {
    let mut chars = s.chars();
    let prefix: String = chars.by_ref().take(max_chars).collect();
    if chars.next().is_some() {
        format!("{prefix}…")
    } else {
        prefix
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::StructureLigand;

    #[test]
    fn rotate_3d_preserves_vector_length() {
        let (rx, ry, rz) = rotate_3d(3.0, -4.0, 12.0, 0.75, -0.4);
        let orig = 3.0_f32 * 3.0 + 16.0 + 144.0;
        let rot = rx * rx + ry * ry + rz * rz;
        assert!((orig - rot).abs() < 1e-3);
    }

    #[test]
    fn clustal_and_contrast_colors_are_distinct() {
        assert_ne!(clustal_color('K'), clustal_color('E'));
        assert_ne!(clustal_color('L'), clustal_color('-'));
        assert_eq!(
            contrast_ink(Color32::from_rgb(245, 245, 245)),
            Color32::from_rgb(0x0F, 0x17, 0x2A)
        );
        assert_eq!(
            contrast_ink(Color32::from_rgb(20, 20, 30)),
            Color32::from_rgb(0xF8, 0xFA, 0xFC)
        );
    }

    #[test]
    fn structure_viewer_small_molecule_tessellates_finitely() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let ligands: Vec<StructureLigand> = (0..17)
            .map(|i| StructureLigand {
                chain: "L".to_string(),
                res_name: "LIG".to_string(),
                atom: format!("C{}", i + 1),
                element: if i % 5 == 0 { "O" } else { "C" }.to_string(),
                x: (i as f32) * 1.2,
                y: ((i % 4) as f32) * 0.8,
                z: ((i % 3) as f32) * 0.6,
            })
            .collect();
        let bonds: Vec<[usize; 2]> = (0..18).map(|i| [i % 16, (i + 1) % 17]).collect();
        let data = StructureData {
            title: "Small Molecule".to_string(),
            atom_count: 17,
            residue_count: 0,
            radius: 7.5,
            centroid: [0.0; 3],
            protein_bounds_min: [-4.0; 3],
            protein_bounds_max: [4.0; 3],
            ligand_centroid: Some([0.0; 3]),
            min_b: 0.0,
            max_b: 0.0,
            ligand_names: vec!["LIG".to_string()],
            chains: Vec::new(),
            ligands,
            bonds,
            surface_atoms: Vec::new(),
            surface_area_a2: 0.0,
            surface_mesh: None,
        };
        let mut state = StructureViewState::default();

        let mut last_clipped = Vec::new();
        for _ in 0..2 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1024.0, 768.0),
                )),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    draw_structure_viewer(ui, pal, &data, &mut state);
                });
            });
            last_clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        }

        assert!(!last_clipped.is_empty());
        for clipped in &last_clipped {
            assert!(clipped.clip_rect.max.x.is_finite() && clipped.clip_rect.max.x < 5000.0);
            assert!(clipped.clip_rect.max.y.is_finite() && clipped.clip_rect.max.y < 5000.0);
            if let egui::epaint::Primitive::Mesh(mesh) = &clipped.primitive {
                for v in &mesh.vertices {
                    assert!(
                        v.pos.x.is_finite()
                            && v.pos.y.is_finite()
                            && v.pos.x < 5000.0
                            && v.pos.y < 5000.0
                    );
                }
            }
        }
    }

    #[test]
    fn structure_viewer_protein_surface_tessellates_finitely() {
        use crate::models::{StructureChain, StructureResidue, SurfaceAtom, SurfaceMesh, SurfaceVertex};
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let chains = vec![StructureChain {
            id: "A".to_string(),
            residues: vec![
                StructureResidue {
                    seq_id: "1".to_string(),
                    name: "ALA".to_string(),
                    x: -2.0,
                    y: 0.0,
                    z: 0.0,
                    b_factor: 12.0,
                    hydro: 0.7,
                },
                StructureResidue {
                    seq_id: "2".to_string(),
                    name: "ARG".to_string(),
                    x: 1.8,
                    y: 0.5,
                    z: 0.2,
                    b_factor: 28.0,
                    hydro: 0.0,
                },
            ],
        }];
        let surface_atoms = vec![
            SurfaceAtom {
                x: -2.0,
                y: 0.0,
                z: 0.0,
                r: 1.7,
                chain_idx: 0,
                b_factor: 12.0,
                hydro: 0.7,
            },
            SurfaceAtom {
                x: 1.8,
                y: 0.5,
                z: 0.2,
                r: 1.55,
                chain_idx: 0,
                b_factor: 28.0,
                hydro: 0.0,
            },
        ];
        // Simple closed octahedron volumetric mesh
        let surface_mesh = SurfaceMesh {
            vertices: vec![
                SurfaceVertex { x: 4.0, y: 0.0, z: 0.0, nx: 1.0, ny: 0.0, nz: 0.0, chain_idx: 0, b_factor: 12.0, hydro: 0.7, ao: 1.0 },
                SurfaceVertex { x: -4.0, y: 0.0, z: 0.0, nx: -1.0, ny: 0.0, nz: 0.0, chain_idx: 0, b_factor: 15.0, hydro: 0.5, ao: 0.9 },
                SurfaceVertex { x: 0.0, y: 4.0, z: 0.0, nx: 0.0, ny: 1.0, nz: 0.0, chain_idx: 0, b_factor: 18.0, hydro: 0.2, ao: 0.8 },
                SurfaceVertex { x: 0.0, y: -4.0, z: 0.0, nx: 0.0, ny: -1.0, nz: 0.0, chain_idx: 0, b_factor: 20.0, hydro: 0.8, ao: 0.7 },
                SurfaceVertex { x: 0.0, y: 0.0, z: 4.0, nx: 0.0, ny: 0.0, nz: 1.0, chain_idx: 0, b_factor: 22.0, hydro: 0.1, ao: 1.0 },
                SurfaceVertex { x: 0.0, y: 0.0, z: -4.0, nx: 0.0, ny: 0.0, nz: -1.0, chain_idx: 0, b_factor: 28.0, hydro: 0.9, ao: 0.6 },
            ],
            triangles: vec![
                [0, 2, 4], [2, 1, 4], [1, 3, 4], [3, 0, 4],
                [2, 0, 5], [1, 2, 5], [3, 1, 5], [0, 3, 5],
            ],
            volume_a3: 85.3,
        };
        let data = StructureData {
            title: "Surface Protein".to_string(),
            atom_count: 18,
            residue_count: 2,
            radius: 6.0,
            centroid: [0.0; 3],
            protein_bounds_min: [-3.0; 3],
            protein_bounds_max: [3.0; 3],
            ligand_centroid: None,
            min_b: 12.0,
            max_b: 28.0,
            ligand_names: Vec::new(),
            chains,
            ligands: Vec::new(),
            bonds: Vec::new(),
            surface_atoms: surface_atoms.clone(),
            surface_area_a2: 412.5,
            surface_mesh: Some(surface_mesh),
        };
        let native_mesh = build_highres_surface_mesh(&data).expect("highres mesh builds");
        assert!(!native_mesh.vertices.is_empty());
        assert!(!native_mesh.triangles.is_empty());
        assert!(native_mesh.volume_a3 > 0.0);
        assert!(native_mesh.vertices.iter().all(|v| (0.0..=1.0).contains(&v.ao)));

        let mut native_data = data.clone();
        native_data.surface_mesh = None;
        for translucent in [true, false] {
            let mut state = StructureViewState {
                style: StructureStyle::Surface,
                color_mode: StructureColorMode::Hydrophobicity,
                surface_translucent: translucent,
                ..StructureViewState::default()
            };

            let mut last_clipped = Vec::new();
            for _ in 0..2 {
                let input = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        vec2(1024.0, 768.0),
                    )),
                    ..Default::default()
                };
                let output = ctx.run(input, |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        draw_structure_viewer(ui, pal, &native_data, &mut state);
                    });
                });
                last_clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
            }

            assert!(!last_clipped.is_empty());
            for clipped in &last_clipped {
                assert!(clipped.clip_rect.max.x.is_finite() && clipped.clip_rect.max.x < 5000.0);
                assert!(clipped.clip_rect.max.y.is_finite() && clipped.clip_rect.max.y < 5000.0);
                if let egui::epaint::Primitive::Mesh(mesh) = &clipped.primitive {
                    for v in &mesh.vertices {
                        assert!(
                            v.pos.x.is_finite()
                                && v.pos.y.is_finite()
                                && v.pos.x < 5000.0
                                && v.pos.y < 5000.0
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn conservation_viewer_tessellates_finitely() {
        let tsv = "pos\tref_aa\tconsensus_aa\tgap_fraction\tshannon_entropy_bits\tconservation_score\tclassification\n\
                   1\tH\tH\t0.0000\t0.0000\t1.0000\tHighly Conserved\n\
                   2\tD\tD\t0.0500\t1.1000\t0.7080\tModerately Conserved\n\
                   3\tA\tG\t0.1500\t2.8500\t0.2900\tVariable\n";
        let rows = parse_conservation_tsv(tsv).expect("parses conservation tsv");
        assert_eq!(rows.len(), 3);
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let mut state = ConservationPlotState::default();

        let mut last_clipped = Vec::new();
        for _ in 0..2 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(900.0, 500.0),
                )),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    draw_conservation_viewer(ui, pal, &rows, &mut state);
                });
            });
            last_clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        }

        assert!(!last_clipped.is_empty());
        for clipped in &last_clipped {
            assert!(clipped.clip_rect.max.x.is_finite() && clipped.clip_rect.max.x < 5000.0);
            assert!(clipped.clip_rect.max.y.is_finite() && clipped.clip_rect.max.y < 5000.0);
            if let egui::epaint::Primitive::Mesh(mesh) = &clipped.primitive {
                for v in &mesh.vertices {
                    assert!(v.pos.x.is_finite() && v.pos.y.is_finite());
                }
            }
        }
    }

    #[test]
    fn alignment_all_layout_modes_and_zoom_tessellate_finitely() {
        use crate::models::{AlignmentData, AlignmentSeq};
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let data = AlignmentData {
            format: "fasta".to_string(),
            total_sequences: 3,
            total_columns: 12,
            is_aligned: true,
            truncated_seqs: false,
            truncated_cols: false,
            consensus: "VLSPADKTNVKA".to_string(),
            conservation: vec![1.0, 1.0, 0.67, 1.0, 1.0, 0.33, 1.0, 1.0, 0.67, 1.0, 1.0, 1.0],
            sequences: vec![
                AlignmentSeq {
                    id: "4HHB_A".to_string(),
                    description: "Hemoglobin subunit alpha Homo sapiens".to_string(),
                    seq: "VLSPADKTNVKA".to_string(),
                },
                AlignmentSeq {
                    id: "sp|P01923|HBA_MOUSE".to_string(),
                    description: "Mus musculus alpha globin".to_string(),
                    seq: "VLSGEDKSNIKG".to_string(),
                },
                AlignmentSeq {
                    id: "sp|P01942|HBA_BOVIN".to_string(),
                    description: "Bos taurus alpha globin".to_string(),
                    seq: "VLSAADKGNVKA".to_string(),
                },
            ],
        };

        for mode in [
            SequenceLayoutMode::Matrix,
            SequenceLayoutMode::WrappedBlocks,
            SequenceLayoutMode::FastaCards,
        ] {
            let mut state = AlignmentViewState {
                color_scheme: AlignmentColorScheme::IdentityToRef,
                layout_mode: mode,
                cell_w: 14.0,
                search_query: "DKT".to_string(),
            };
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(960.0, 620.0),
                )),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    draw_alignment_viewer(ui, pal, &data, &mut state);
                });
            });
            let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
            assert!(!clipped.is_empty());
            for c in &clipped {
                assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
            }
        }
    }

    #[test]
    fn table_viewer_conservation_and_dca_tessellate_finitely() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let cases = [
            (
                "shannon_conservation.tsv",
                "pos\tref_aa\tconsensus_aa\tgap_fraction\tshannon_entropy_bits\tconservation_score\tclassification\n\
                 1\tH\tH\t0.0000\t0.0000\t1.0000\tHighly Conserved\n\
                 42\tS\tS\t0.0500\t1.2000\t0.6850\tModerately Conserved\n",
            ),
            (
                "dca_top_couplings.tsv",
                "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\n\
                 1\t42\tH\t102\tD\t60\t0.418200\t0.8120\n\
                 2\t42\tH\t49\tS\t7\t0.215100\t0.5400\n",
            ),
            (
                "dca_residue_hubs.tsv",
                "pos\tref_aa\tgap_fraction\tdca_hub_score\tnormalized_hub_score\ttop_partner_pos\ttop_partner_score\n\
                 42\tH\t0.0200\t3.8410\t1.0000\t102\t0.418200\n",
            ),
            (
                "hits.tsv",
                "# target name  accession  query name  accession  E-value  score  bias  e  s  b  exp reg clu ov env dom rep inc desc\n\
                 sp|P69905|HBA_HUMAN - 4HHB_1 - 1.2e-95 312.4 0.1 1.3e-95 312.1 0.1 1.0 1 0 0 1 1 1 1 Hemoglobin subunit alpha\n",
            ),
        ];

        for (fname, content) in cases {
            let mut state = TableViewState::default();
            state.reset_for_file(fname);
            state.sort_col = Some(0);
            state.sort_asc = true;
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1024.0, 640.0),
                )),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    draw_table_viewer(ui, pal, fname, content, &mut state);
                });
            });
            let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
            assert!(!clipped.is_empty(), "empty tessellation for {fname}");
            for c in &clipped {
                assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
            }
        }
    }

    #[test]
    fn docking_box_preview_tessellates_with_box_overlay() {
        use crate::models::{StructureChain, StructureLigand, StructureResidue};
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let data = StructureData {
            title: "Demo Box".to_string(),
            atom_count: 3,
            residue_count: 2,
            radius: 12.0,
            centroid: [10.0, 20.0, 30.0],
            protein_bounds_min: [5.0, 15.0, 25.0],
            protein_bounds_max: [15.0, 25.0, 35.0],
            ligand_centroid: Some([11.0, 21.0, 31.0]),
            min_b: 10.0,
            max_b: 25.0,
            ligand_names: vec!["LIG".to_string()],
            chains: vec![StructureChain {
                id: "A".to_string(),
                residues: vec![
                    StructureResidue {
                        seq_id: "1".to_string(),
                        name: "ALA".to_string(),
                        x: -2.0,
                        y: 0.0,
                        z: 0.0,
                        b_factor: 12.0,
                        hydro: 0.7,
                    },
                    StructureResidue {
                        seq_id: "2".to_string(),
                        name: "GLY".to_string(),
                        x: 2.0,
                        y: 1.0,
                        z: -1.0,
                        b_factor: 18.0,
                        hydro: 0.4,
                    },
                ],
            }],
            ligands: vec![StructureLigand {
                chain: "A".to_string(),
                res_name: "LIG".to_string(),
                atom: "C1".to_string(),
                element: "C".to_string(),
                x: 1.0,
                y: 1.0,
                z: 1.0,
            }],
            bonds: Vec::new(),
            surface_atoms: Vec::new(),
            surface_area_a2: 0.0,
            surface_mesh: None,
        };
        let mut state = StructureViewState::default();
        let box_spec = DockingBoxSpec {
            center: [11.0, 21.0, 31.0],
            size: [20.0, 20.0, 20.0],
        };
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(640.0, 480.0))),
            ..Default::default()
        };
        let output = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let _ = draw_docking_box_preview(ui, pal, &data, &mut state, &box_spec);
            });
        });
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in &clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn dca_contact_map_tessellates_finitely() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let content = "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\n\
                       1\t12\tH\t84\tD\t72\t0.512000\t0.9100\n\
                       2\t20\tS\t45\tG\t25\t0.328000\t0.6400\n\
                       3\t30\tA\t38\tV\t8\t0.184000\t0.4100\n";
        assert!(is_dca_couplings_tsv("dca_top_couplings.tsv", content));
        let mut state = TableViewState::default();
        state.reset_for_file("dca_top_couplings.tsv");
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(960.0, 640.0))),
            ..Default::default()
        };
        let output = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                draw_dca_contact_map(ui, pal, "dca_top_couplings.tsv", content, &mut state);
            });
        });
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in &clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn cutoff_exports_filter_shannon_conservation_and_dca_directions() {
        let rows = vec![
            ConservationRow {
                pos: 1,
                ref_aa: "H".to_string(),
                consensus_aa: "H".to_string(),
                gap_fraction: 0.0,
                entropy_bits: 0.15,
                conservation: 0.96,
                classification: "Highly Conserved".to_string(),
            },
            ConservationRow {
                pos: 2,
                ref_aa: "L".to_string(),
                consensus_aa: "I".to_string(),
                gap_fraction: 0.1,
                entropy_bits: 2.8,
                conservation: 0.35,
                classification: "Variable".to_string(),
            },
        ];
        // Shannon entropy: below entropy cutoff (1.0 bits) -> exports pos 1 (0.15 <= 1.0)
        let (n_ent, tsv_ent) =
            export_conservation_filtered(&rows, ConservationMetric::EntropyBits, 1.0);
        assert_eq!(n_ent, 1);
        assert!(tsv_ent.contains("1\tH\tH"));
        assert!(!tsv_ent.contains("2\tL\tI"));

        // Conservation score: above conservation cutoff (0.77) -> also exports pos 1 (0.96 >= 0.77)
        let (n_cons, tsv_cons) =
            export_conservation_filtered(&rows, ConservationMetric::ConservationScore, 0.77);
        assert_eq!(n_cons, 1);
        assert!(tsv_cons.contains("1\tH\tH"));
        assert!(!tsv_cons.contains("2\tL\tI"));

        // DCA couplings: above cutoff (0.50) -> exports rank 1 (0.512 >= 0.50), independent of view threshold
        let dca_tsv = "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\n\
                       1\t12\tH\t84\tD\t72\t0.512000\t0.9100\n\
                       2\t20\tS\t45\tG\t25\t0.184000\t0.4100\n";
        let (n_dca, exported_dca) =
            export_table_above_cutoff("dca_top_couplings.tsv", dca_tsv, 0.50).expect("dca export");
        assert_eq!(n_dca, 1);
        assert!(exported_dca.contains("12\tH\t84\tD"));
        assert!(!exported_dca.contains("20\tS\t45\tG"));
    }

    #[test]
    fn toolbar_groups_wrap_without_splitting_controls() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let mut zoom_val: f32 = 1.0;
        let mut cut_buf = String::from("1.00");
        let mut zoom_lbl_y = 0.0_f32;
        let mut zoom_pct_y = 0.0_f32;
        let mut zoom_group_bottom = 0.0_f32;
        let mut cut_group_top = 0.0_f32;
        let mut cut_group_right = 0.0_f32;

        // Narrow 260px viewport: 2 frames let toolbar_group cache measured widths and pre-wrap cleanly.
        for _frame in 0..2 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(260.0, 240.0),
                )),
                ..Default::default()
            };
            let _ = ctx.run(input, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = vec2(6.0, 6.0);
                        let zr = toolbar_group(ui, pal, "test_zoom_grp", |ui| {
                            zoom_lbl_y = ui.label("Zoom:").rect.center().y;
                            ui.add_sized(
                                [92.0, 18.0],
                                egui::Slider::new(&mut zoom_val, 0.5..=2.0).show_value(false),
                            );
                            zoom_pct_y = ui.label("100%").rect.center().y;
                            ui.min_rect()
                        });
                        zoom_group_bottom = zr.max.y;

                        let cr = toolbar_group(ui, pal, "test_cut_grp", |ui| {
                            ui.label("Cutoff:");
                            ui.add(
                                egui::TextEdit::singleline(&mut cut_buf)
                                    .desired_width(48.0),
                            );
                            ui.label("bits");
                            ui.min_rect()
                        });
                        cut_group_top = cr.min.y;
                        cut_group_right = cr.max.x;
                    });
                });
            });
        }
        assert!(
            (zoom_lbl_y - zoom_pct_y).abs() < 1.5,
            "Zoom label and percentage readout split across lines: {zoom_lbl_y} vs {zoom_pct_y}"
        );
        assert!(
            cut_group_top >= zoom_group_bottom,
            "Second toolbar group failed to wrap to next row: cut_top={cut_group_top}, zoom_bottom={zoom_group_bottom}"
        );
        assert!(
            cut_group_right <= 260.0,
            "Wrapped toolbar group overflowed viewport: right={cut_group_right}"
        );

        // Render every Results viewer toolbar across narrow resize widths (460px, 620px) for 2 frames.
        let aln_data = crate::models::AlignmentData {
            format: "fasta".to_string(),
            total_sequences: 2,
            total_columns: 8,
            is_aligned: true,
            truncated_seqs: false,
            truncated_cols: false,
            consensus: "ACDEFGHK".to_string(),
            conservation: vec![1.0; 8],
            sequences: vec![
                crate::models::AlignmentSeq {
                    id: "seq1".to_string(),
                    description: "ref".to_string(),
                    seq: "ACDEFGHK".to_string(),
                },
                crate::models::AlignmentSeq {
                    id: "seq2".to_string(),
                    description: "hit".to_string(),
                    seq: "ACDEYGHK".to_string(),
                },
            ],
        };
        let cons_rows = vec![ConservationRow {
            pos: 1,
            ref_aa: "A".to_string(),
            consensus_aa: "A".to_string(),
            gap_fraction: 0.0,
            entropy_bits: 0.25,
            conservation: 0.94,
            classification: "Highly Conserved".to_string(),
        }];
        let dca_tsv = "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\n\
                       1\t12\tH\t84\tD\t72\t0.512000\t0.9100\n\
                       2\t20\tS\t45\tG\t25\t0.328000\t0.6400\n";

        let mut aln_state = AlignmentViewState::default();
        let mut cons_state = ConservationPlotState::default();
        let mut tbl_state = TableViewState::default();
        tbl_state.reset_for_file("dca_top_couplings.tsv");
        let mut map_state = TableViewState::default();
        map_state.reset_for_file("dca_top_couplings.tsv");

        for width in [460.0_f32, 620.0_f32] {
            for _frame in 0..2 {
                let input = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        vec2(width, 720.0),
                    )),
                    ..Default::default()
                };
                let output = ctx.run(input, |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        let _ = draw_alignment_viewer(ui, pal, &aln_data, &mut aln_state);
                        ui.separator();
                        let _ = draw_conservation_viewer(ui, pal, &cons_rows, &mut cons_state);
                        ui.separator();
                        let _ = draw_table_viewer(
                            ui,
                            pal,
                            "dca_top_couplings.tsv",
                            dca_tsv,
                            &mut tbl_state,
                        );
                        ui.separator();
                        let _ = draw_dca_contact_map(
                            ui,
                            pal,
                            "dca_top_couplings.tsv",
                            dca_tsv,
                            &mut map_state,
                        );
                    });
                });
                let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
                assert!(!clipped.is_empty());
                for c in &clipped {
                    assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
                }
            }
        }
    }

    #[test]
    fn analytical_domains_volcano_and_json_viewer_tessellate_finitely() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);

        let de_tsv = "gene\tbaseMean\tlog2FoldChange\tpvalue\tpadj\tstatus\n\
                      CAT\t556.4\t2.31\t1.6e-5\t2.4e-4\tUp\n\
                      E2F1\t412.1\t-2.05\t3.2e-5\t4.1e-4\tDown\n\
                      GAPDH\t900.0\t0.12\t0.65\t0.81\tNS\n";
        assert!(is_differential_expression_tsv("de_results.tsv", de_tsv));

        let domain_cases = [
            ("de_results.tsv", de_tsv),
            (
                "enriched_pathways.tsv",
                "Gene_set\tTerm\tOverlap\tP-value\tAdjusted P-value\tCombined Score\n\
                 GO_BP\tOxidative Stress Response\t5/120\t1.2e-6\t2.4e-5\t184.5\n",
            ),
            (
                "group_stats_pairwise.tsv",
                "group_1\tgroup_2\tmean_1\tmean_2\tmean_diff\tfold_change_2_over_1\ttest\tstatistic\tpvalue\tpadj_bh\tsignificance\n\
                 Control\tInduced\t1.00\t16.38\t15.38\t16.36\twelch_ttest\t-39.9\t5.4e-4\t5.4e-4\t***\n",
            ),
            (
                "kinetics_fit_params.tsv",
                "series\tmodel\tr_squared\tVmax\tKm\nwt\tmichaelis_menten\t0.9999\t49.9\t0.99\n",
            ),
            (
                "protein_topology.tsv",
                "sequence_id\tlength\tpredicted_localization\tsignal_peptide\tsp_cleavage_pos\tsp_score\ttm_helix_count\ttm_helices\n\
                 alb\t242\tSecreted (Signal Peptide)\tyes\t16\t3.438\t0\tnone\n",
            ),
            (
                "salmon_quant.tsv",
                "transcript\tlength\teffective_length\ttpm\tnum_reads\ntx1\t600\t350.0\t1000000.0\t60.0\n",
            ),
            (
                "antibody_cdrs.tsv",
                "sequence_id\tchain_type\tspecies\tfr1\tcdr1\tfr2\tcdr2\tfr3\tcdr3\tfr4\tv_gene\tj_gene\n\
                 ab1\tH\talpaca\tQVQL\tGDTF\tWAWL\tIGGG\tYYAD\tAAGGDYDY\tWGQG\tIGHV3\tIGHJ4\n",
            ),
        ];

        let json_sample = r#"{"tool":"volcano-plot","total_features":30,"up_regulated":10,"top_hits":["CAT","HSPA1A"],"nested":{"fdr":0.05},"rows":[{"gene":"CAT","log2fc":2.3}]}"#;

        let mut vol_state = TableViewState::default();
        vol_state.reset_for_file("de_results.tsv");
        let mut json_state = TableViewState::default();

        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(840.0, 760.0))),
            ..Default::default()
        };
        let output = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    let _ = draw_volcano_viewer(ui, pal, "de_results.tsv", de_tsv, &mut vol_state);
                    for (fname, content) in domain_cases {
                        let mut st = TableViewState::default();
                        st.reset_for_file(fname);
                        let _ = draw_table_viewer(ui, pal, fname, content, &mut st);
                    }
                    draw_json_summary_viewer(ui, pal, "summary.json", json_sample, &mut json_state);
                });
            });
        });
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in &clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn publication_plots_and_length_histogram_tessellate_finitely() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);

        let dca_pdb_tsv = "rank\tpos_i\tref_aa_i\tpos_j\tref_aa_j\tseq_separation\tdca_apc_score\tmi_bits\tpdb_distance_a\tcontact_status\n\
                           1\t12\tH\t84\tD\t72\t0.512\t0.91\t5.8\tTP\n\
                           2\t20\tS\t45\tG\t25\t0.328\t0.64\t19.4\tFP\n\
                           3\t15\tL\t60\tV\t45\t0.080\t0.12\t7.2\tNative Only\n";
        let seq_lens_tsv = "sequence_id\tlength\tgc_pct\n\
                            seq1\t420\t52.1\n\
                            seq2\t580\t49.0\n\
                            seq3\t615\t51.2\n\
                            seq4\t710\t48.4\n\
                            seq5\t950\t55.0\n";
        let len_bins_tsv = "bin_start\tbin_end\tcount\tpercent_frequency\n\
                            300\t400\t12\t15.0\n\
                            400\t500\t48\t60.0\n\
                            500\t600\t20\t25.0\n";
        assert!(is_length_distribution_tsv("sequence_lengths.tsv", seq_lens_tsv));
        assert!(is_length_distribution_tsv("length_bins.tsv", len_bins_tsv));
        assert!(!is_length_distribution_tsv("de_results.tsv", "gene\tlog2FoldChange\tpadj\nA\t1\t0.1\n"));

        let cons_rows: Vec<ConservationRow> = (1..=25)
            .map(|p| ConservationRow {
                pos: p,
                ref_aa: "A".to_string(),
                consensus_aa: "A".to_string(),
                gap_fraction: 0.0,
                entropy_bits: (p as f32) * 0.08,
                conservation: 1.0 - (p as f32) * 0.02,
                classification: "Moderate".to_string(),
            })
            .collect();

        let vol_4cat = "gene\tbaseMean\tlog2FoldChange\tpvalue\tpadj\tstatus\n\
                        CAT\t556.4\t2.31\t1.6e-5\t2.4e-4\tUp\n\
                        E2F1\t412.1\t-2.05\t3.2e-5\t4.1e-4\tDown\n\
                        HMOX1\t300.0\t1.80\t0.40\t0.55\tNS\n\
                        SOD2\t280.0\t0.25\t1.0e-4\t5.0e-3\tNS\n\
                        GAPDH\t900.0\t0.12\t0.65\t0.81\tNS\n";

        let mut dca_st = TableViewState::default();
        dca_st.reset_for_file("dca_top_couplings.tsv");
        let mut hist_st1 = TableViewState::default();
        hist_st1.reset_for_file("sequence_lengths.tsv");
        let mut hist_st2 = TableViewState::default();
        hist_st2.reset_for_file("length_bins.tsv");
        let mut vol_st = TableViewState::default();
        vol_st.reset_for_file("de_results.tsv");
        let mut cons_st = ConservationPlotState::default();

        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(780.0, 900.0))),
            ..Default::default()
        };
        let output = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    let _ = draw_conservation_viewer(ui, pal, &cons_rows, &mut cons_st);
                    let _ = draw_dca_contact_map(ui, pal, "dca_top_couplings.tsv", dca_pdb_tsv, &mut dca_st);
                    let _ = draw_volcano_viewer(ui, pal, "de_results.tsv", vol_4cat, &mut vol_st);
                    let _ = draw_length_histogram_viewer(ui, pal, "sequence_lengths.tsv", seq_lens_tsv, &mut hist_st1);
                    let _ = draw_length_histogram_viewer(ui, pal, "length_bins.tsv", len_bins_tsv, &mut hist_st2);
                });
            });
        });
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in &clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn genbank_and_sam_viewers_parse_and_tessellate_finitely() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let gbk = "\
LOCUS       pTest01                  120 bp    DNA     circular SYN 14-DEC-2026\n\
DEFINITION  Synthetic test construct.\n\
FEATURES             Location/Qualifiers\n\
     promoter        5..35\n\
                     /label=\"J23100\"\n\
     CDS             40..110\n\
                     /gene=\"gfp\"\n\
ORIGIN\n\
        1 atgcgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac\n\
       61 gcgcgcgcgc gcatatatat atgcgcgcgc atgcgtacgt acgtacgtac gtacgtacgt\n\
//\n";
        let sam = "\
@HD\tVN:1.6\tSO:coordinate\n\
@SQ\tSN:ctg1\tLN:500\n\
read1\t0\tctg1\t10\t60\t50M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\t*\n\
read2\t16\tctg1\t120\t42\t50M\t*\t0\t0\tCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC\t*\n\
read3\t4\t*\t0\t0\t*\t*\t0\t0\tGGGGGGGGGG\t*\n";
        let fastq = "\
@read_a\nATGCGATAGCATGC\n+\nIIIIIIIIIIIIII\n\
@read_b\nGCATGCTAGCTAGC\n+\nHHHFFFEEEDDCCC\n";

        let mut gbk_st = TableViewState::default();
        let mut sam_st = TableViewState::default();
        let mut fq_st = TableViewState::default();
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(780.0, 900.0))),
            ..Default::default()
        };
        let output = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    draw_genbank_viewer(ui, pal, "construct.gbk", gbk, &mut gbk_st);
                    gbk_st.gbk_circular = false;
                    draw_genbank_viewer(ui, pal, "construct.gbk", gbk, &mut gbk_st);
                    draw_sam_viewer(ui, pal, "aligned.sam", sam, &mut sam_st);
                    draw_fastq_viewer(ui, pal, "reads.fastq", fastq, &mut fq_st);
                });
            });
        });
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in &clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn fastq_preview_truncation_handles_multibyte_utf8() {
        let s = format!("{}éBC", "A".repeat(63));
        assert!(s.len() > 64);
        assert!(!s.is_char_boundary(64));
        let truncated = truncate_preview_chars(&s, 64);
        assert_eq!(truncated, format!("{}é…", "A".repeat(63)));

        let repl = format!("{}\u{FFFD}Z", "C".repeat(63));
        assert!(!repl.is_char_boundary(64));
        assert_eq!(truncate_preview_chars(&repl, 64), format!("{}\u{FFFD}…", "C".repeat(63)));

        assert_eq!(truncate_preview_chars("ACGT", 64), "ACGT");
    }
}
