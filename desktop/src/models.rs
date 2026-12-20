use std::collections::BTreeMap;
use std::path::Path;

use eframe::egui;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct HostHardware {
    pub os_name: String,
    pub is_wsl2: bool,
    pub cpu_cores: u32,
    pub ram_gb: f64,
    pub free_disk_gb: f64,
    pub gpu_name: Option<String>,
    pub gpu_vram_gb: f64,
    pub env_backend: Option<String>,
    pub env_binary: Option<String>,
    pub ram_note: Option<String>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct TypeFromParam {
    pub param: String,
    pub map: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct PortSpec {
    pub name: String,
    pub label: String,
    #[serde(rename = "type")]
    pub port_type: String,
    pub cardinality: String,
    pub required: bool,
    pub filename: Option<String>,
    pub type_from_param: Option<TypeFromParam>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ParameterSpec {
    pub name: String,
    pub label: String,
    #[serde(rename = "type")]
    pub param_type: String,
    pub default: Value,
    pub help: String,
    pub required: Option<bool>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub options: Option<Vec<String>>,
    pub pattern: Option<String>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct CpuCoresReq {
    pub min: u32,
    pub recommended: u32,
    pub supports_multithreading: bool,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct RamReq {
    pub min: f64,
    pub recommended: f64,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct GpuReq {
    pub mode: String,
    pub vram_gb: f64,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct BackendRequirements {
    pub cpu_cores: CpuCoresReq,
    pub ram_gb: RamReq,
    pub gpu: GpuReq,
    pub env_size_mb: f64,
    pub db_size_gb: f64,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct LocalBackend {
    pub requirements: BackendRequirements,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct OnlineBackend {
    pub provider: String,
    pub adapter: String,
    pub network_required: bool,
    pub limits: String,
    pub privacy_note: String,
    pub requirements: BackendRequirements,
}

#[derive(Debug, Clone, Deserialize, Serialize, Default)]
pub struct Backends {
    pub local: Option<LocalBackend>,
    pub online: Option<OnlineBackend>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ToolDescription {
    pub summary: String,
    pub when_to_use: String,
    pub citation: String,
    pub docs_url: String,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ToolPorts {
    pub inputs: Vec<PortSpec>,
    pub outputs: Vec<PortSpec>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ToolManifest {
    pub schema_version: String,
    pub id: String,
    pub name: String,
    pub version: String,
    pub category: String,
    pub description: ToolDescription,
    pub ports: ToolPorts,
    pub parameters: Vec<ParameterSpec>,
    pub backends: Backends,
    pub license: String,
    pub upstream_constraints: Option<String>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ToolSummary {
    pub manifest: ToolManifest,
    pub installed: bool,
    pub active_mode: String,
    pub warnings: BTreeMap<String, Vec<String>>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct NodePos {
    pub x: f32,
    pub y: f32,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct PresetMetadata {
    pub name: String,
    pub description: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub author: Option<String>,
}

fn is_false(v: &bool) -> bool {
    !*v
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct PresetNode {
    pub id: String,
    pub tool_id: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tool_version: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mode: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cpu_cores: Option<u32>,
    #[serde(default, skip_serializing_if = "is_false")]
    pub pause_after: bool,
    #[serde(default)]
    pub parameters: Map<String, Value>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub extra_args: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub inputs: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct PresetEdge {
    pub from_node: String,
    pub from_port: String,
    pub to_node: String,
    pub to_port: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub waypoints: Vec<NodePos>,
}

#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
pub struct PresetGroup {
    pub id: String,
    pub title: String,
    #[serde(default)]
    pub color: String,
    pub x: f32,
    pub y: f32,
    pub width: f32,
    pub height: f32,
}

pub fn group_accent_color(name: &str) -> egui::Color32 {
    match name.trim().to_ascii_lowercase().as_str() {
        "blue" => egui::Color32::from_rgb(0x3B, 0x82, 0xF6),
        "amber" => egui::Color32::from_rgb(0xF5, 0x9E, 0x0B),
        "purple" => egui::Color32::from_rgb(0xA8, 0x55, 0xF7),
        "teal" => egui::Color32::from_rgb(0x14, 0xB8, 0xA6),
        "rose" => egui::Color32::from_rgb(0xF4, 0x3F, 0x5E),
        _ => egui::Color32::from_rgb(0x10, 0xB9, 0x81), // emerald
    }
}

pub const GROUP_COLOR_NAMES: [&str; 6] = ["emerald", "blue", "amber", "purple", "teal", "rose"];

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Preset {
    pub schema_version: String,
    pub metadata: PresetMetadata,
    pub nodes: Vec<PresetNode>,
    pub edges: Vec<PresetEdge>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layout: Option<BTreeMap<String, NodePos>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub groups: Vec<PresetGroup>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct PresetEntry {
    pub filename: String,
    pub preset: Preset,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ValidateResponse {
    #[allow(dead_code)]
    pub valid: bool,
    pub execution_order: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CompileResponse {
    pub script: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct UpdateCheckResponse {
    pub current_version: String,
    pub latest_version: String,
    pub update_available: bool,
    pub download_url: String,
    pub release_url: String,
    #[allow(dead_code)]
    pub asset_name: String,
    #[allow(dead_code)]
    pub checked: bool,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ParsePresetResponse {
    pub preset: Preset,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SerializePresetResponse {
    pub yaml: String,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct RunManifest {
    pub pipeline: String,
    pub dry_run: bool,
    pub execution_order: Vec<String>,
    pub warnings: BTreeMap<String, Vec<String>>,
    pub nodes: BTreeMap<String, Value>,
    pub outputs: BTreeMap<String, BTreeMap<String, String>>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct RunJobStatus {
    pub job_id: String,
    #[serde(default)]
    pub run_id: Option<String>,
    pub state: String,
    #[serde(default)]
    pub pause_requested: bool,
    pub dry_run: bool,
    #[allow(dead_code)]
    pub execution_order: Vec<String>,
    pub total_steps: usize,
    pub completed_steps: usize,
    #[allow(dead_code)]
    pub current_step: usize,
    #[allow(dead_code)]
    pub current_node: Option<String>,
    #[allow(dead_code)]
    pub current_tool: Option<String>,
    pub message: String,
    pub detail: String,
    pub elapsed_s: f64,
    pub node_states: BTreeMap<String, String>,
    pub result: Option<RunManifest>,
    pub error: Option<String>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct AppSettings {
    pub runs_dir: String,
    pub default_runs_dir: String,
    #[serde(default)]
    pub default_cpu_cores: Option<u32>,
    #[serde(default)]
    pub default_ram_gb: Option<f32>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct BootstrapResponse {
    pub hardware: HostHardware,
    pub tools: Vec<ToolSummary>,
    pub presets: Vec<PresetEntry>,
    pub settings: AppSettings,
}

#[derive(Debug, Clone, Deserialize)]
pub struct RunOutputFile {
    pub node_id: String,
    pub port: String,
    pub filename: String,
    pub rel_path: String,
    pub size_bytes: u64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct RunHistoryEntry {
    pub run_id: String,
    pub pipeline: String,
    pub dry_run: bool,
    pub run_dir: String,
    pub files: Vec<RunOutputFile>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct RunFilePreview {
    #[allow(dead_code)]
    pub run_id: String,
    #[allow(dead_code)]
    pub rel_path: String,
    pub filename: String,
    pub size_bytes: u64,
    pub truncated: bool,
    pub content: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct StructureResidue {
    pub seq_id: String,
    pub name: String,
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub b_factor: f32,
    #[serde(default)]
    pub hydro: f32,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SurfaceAtom {
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub r: f32,
    pub chain_idx: usize,
    pub b_factor: f32,
    #[serde(default)]
    pub hydro: f32,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SurfaceVertex {
    pub x: f32,
    pub y: f32,
    pub z: f32,
    pub nx: f32,
    pub ny: f32,
    pub nz: f32,
    #[serde(default)]
    pub chain_idx: usize,
    #[serde(default)]
    pub b_factor: f32,
    #[serde(default)]
    pub hydro: f32,
    #[serde(default = "default_ao")]
    pub ao: f32,
}

fn default_ao() -> f32 {
    1.0
}

#[derive(Debug, Clone, Deserialize)]
pub struct SurfaceMesh {
    pub vertices: Vec<SurfaceVertex>,
    pub triangles: Vec<[u32; 3]>,
    #[serde(default)]
    pub volume_a3: f32,
}

#[derive(Debug, Clone, Deserialize)]
pub struct StructureChain {
    pub id: String,
    pub residues: Vec<StructureResidue>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct StructureLigand {
    pub chain: String,
    pub res_name: String,
    pub atom: String,
    pub element: String,
    pub x: f32,
    pub y: f32,
    pub z: f32,
}

#[derive(Debug, Clone, Deserialize)]
pub struct StructureData {
    #[allow(dead_code)]
    pub title: String,
    #[allow(dead_code)]
    pub atom_count: usize,
    pub residue_count: usize,
    pub radius: f32,
    #[serde(default)]
    pub centroid: [f32; 3],
    #[serde(default)]
    pub protein_bounds_min: [f32; 3],
    #[serde(default)]
    pub protein_bounds_max: [f32; 3],
    #[serde(default)]
    pub ligand_centroid: Option<[f32; 3]>,
    pub min_b: f32,
    pub max_b: f32,
    #[allow(dead_code)]
    pub ligand_names: Vec<String>,
    pub chains: Vec<StructureChain>,
    pub ligands: Vec<StructureLigand>,
    #[serde(default)]
    pub bonds: Vec<[usize; 2]>,
    #[serde(default)]
    pub surface_atoms: Vec<SurfaceAtom>,
    #[serde(default)]
    pub surface_area_a2: f32,
    #[serde(default)]
    pub surface_mesh: Option<SurfaceMesh>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct PreviewStructureResponse {
    pub source: String,
    pub structure: StructureData,
}

#[derive(Debug, Clone, Deserialize)]
pub struct AlignmentSeq {
    pub id: String,
    #[serde(default)]
    pub description: String,
    pub seq: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct AlignmentData {
    #[allow(dead_code)]
    pub format: String,
    pub total_sequences: usize,
    pub total_columns: usize,
    pub is_aligned: bool,
    pub truncated_seqs: bool,
    pub truncated_cols: bool,
    pub consensus: String,
    pub conservation: Vec<f32>,
    pub sequences: Vec<AlignmentSeq>,
}

pub fn format_bytes(bytes: u64) -> String {
    if bytes >= 1_073_741_824 {
        format!("{:.2} GB", bytes as f64 / 1_073_741_824.0)
    } else if bytes >= 1_048_576 {
        format!("{:.2} MB", bytes as f64 / 1_048_576.0)
    } else if bytes >= 1024 {
        format!("{:.1} KB", bytes as f64 / 1024.0)
    } else {
        format!("{bytes} B")
    }
}

pub fn resolve_output_port_type(port: &PortSpec, params: &Map<String, Value>) -> String {
    if let Some(spec) = &port.type_from_param {
        if let Some(val) = params.get(&spec.param) {
            let key = match val {
                Value::String(s) => s.clone(),
                other => other.to_string(),
            };
            if let Some(mapped) = spec.map.get(&key) {
                return mapped.clone();
            }
        }
    }
    port.port_type.clone()
}

pub fn is_port_compatible(
    src_type: &str,
    dst_type: &str,
    src_card: &str,
    dst_card: &str,
) -> Result<(), String> {
    let types_match = src_type == dst_type
        || (dst_type == "bio.any"
            && (src_type.starts_with("sequence.") || src_type.starts_with("alignment.")))
        || (dst_type == "sequence.any" && src_type.starts_with("sequence."))
        || (dst_type == "sequence.any.fasta"
            && (src_type == "sequence.protein.fasta" || src_type == "sequence.dna.fasta"))
        || (dst_type == "alignment.any" && src_type.starts_with("alignment."))
        || (dst_type == "reads.alignment.any"
            && (src_type == "reads.sam" || src_type == "reads.bam"))
        || (dst_type == "reads.query.any"
            && (src_type == "reads.fastq" || src_type == "sequence.dna.fasta"))
        || (dst_type == "structure.any" && src_type.starts_with("structure."))
        || (dst_type == "ligand.any" && src_type.starts_with("ligand."))
        || (dst_type == "table.any" && (src_type == "table.tsv" || src_type == "table.csv"));

    if !types_match {
        return Err(format!(
            "Incompatible types: output '{src_type}' cannot connect to input '{dst_type}'."
        ));
    }
    if src_card == "multi" && dst_card == "single" {
        return Err(
            "Cardinality mismatch: multi-record output cannot feed a single-record input directly."
                .to_string(),
        );
    }
    Ok(())
}

pub fn port_color(port_type: &str) -> egui::Color32 {
    if port_type.starts_with("sequence.") {
        egui::Color32::from_rgb(0x3B, 0x82, 0xF6)
    } else if port_type.starts_with("reads.") {
        egui::Color32::from_rgb(0x8B, 0x5C, 0xF6)
    } else if port_type.starts_with("variants.") {
        egui::Color32::from_rgb(0x10, 0xB9, 0x81)
    } else if port_type.starts_with("alignment.") || port_type == "bio.any" {
        egui::Color32::from_rgb(0x14, 0xB8, 0xA6)
    } else if port_type.starts_with("structure.")
        || port_type.starts_with("docking.")
        || port_type == "profile.hmm"
    {
        egui::Color32::from_rgb(0xF5, 0x9E, 0x0B)
    } else if port_type.starts_with("ligand.") {
        egui::Color32::from_rgb(0xEC, 0x48, 0x99)
    } else if port_type.starts_with("md.") {
        egui::Color32::from_rgb(0x06, 0xB6, 0xD4)
    } else {
        egui::Color32::from_rgb(0x94, 0xA3, 0xB8)
    }
}

pub fn port_pin_shape(port_type: &str) -> egui_snarl::ui::PinShape {
    if port_type.starts_with("alignment.")
        || port_type == "bio.any"
        || matches!(
            port_type,
            "reads.sam" | "reads.bam" | "reads.alignment.any"
        )
    {
        egui_snarl::ui::PinShape::Square
    } else if port_type.starts_with("structure.")
        || port_type.starts_with("docking.")
        || port_type.starts_with("ligand.")
        || port_type.starts_with("md.")
        || port_type == "profile.hmm"
    {
        egui_snarl::ui::PinShape::Triangle
    } else {
        egui_snarl::ui::PinShape::Circle
    }
}

pub fn format_display_name(slug: &str) -> String {
    match slug {
        "fasta" => "FASTA".to_string(),
        "genbank" => "GenBank".to_string(),
        "stockholm" => "Stockholm".to_string(),
        "clustal" => "Clustal".to_string(),
        "protein_fasta" => "Protein FASTA".to_string(),
        "dna_fasta" => "DNA FASTA".to_string(),
        "msa_fasta" => "MSA FASTA".to_string(),
        "table_tsv" => "TSV".to_string(),
        "table_csv" => "CSV".to_string(),
        "structure_pdb" => "PDB".to_string(),
        "structure_mmcif" => "mmCIF".to_string(),
        "structure_pdbqt" => "PDBQT".to_string(),
        "ligand_sdf" => "SDF".to_string(),
        "ligand_mol2" => "MOL2".to_string(),
        "ligand_pdbqt" => "Ligand PDBQT".to_string(),
        "md_ligand_bundle" => "Ligand MD".to_string(),
        "md_system_bundle" => "MD System".to_string(),
        "md_trajectory_bundle" => "MD Trajectory".to_string(),
        "profile_hmm" => "HMM".to_string(),
        "reads_fastq" => "FASTQ".to_string(),
        "reads_sam" => "SAM".to_string(),
        "reads_bam" => "BAM".to_string(),
        "variants_vcf" => "VCF".to_string(),
        "report_json" => "JSON".to_string(),
        "image_png" => "PNG".to_string(),
        other => other.to_string(),
    }
}

fn path_basename_for_badge(raw: &str) -> Option<String> {
    let cleaned = raw.trim().trim_matches('"').trim_matches('\'');
    if cleaned.is_empty() {
        return None;
    }
    let name = cleaned.rsplit(['/', '\\']).next().unwrap_or(cleaned).trim();
    if name.is_empty() {
        return None;
    }
    let char_count = name.chars().count();
    if char_count <= 18 {
        Some(name.to_string())
    } else {
        let short: String = name.chars().take(15).collect();
        Some(format!("{short}..."))
    }
}

pub fn format_io_badge(params: &Map<String, Value>) -> Option<String> {
    if let (Some(in_fmt), Some(out_fmt)) = (
        params.get("input_format").and_then(|v| v.as_str()),
        params.get("output_format").and_then(|v| v.as_str()),
    ) {
        return Some(format!(
            "{} -> {}",
            format_display_name(in_fmt),
            format_display_name(out_fmt)
        ));
    }
    if let Some(ft) = params.get("file_type").and_then(|v| v.as_str()) {
        let kind = format_display_name(ft);
        if let Some(fname) = params
            .get("file_path")
            .and_then(|v| v.as_str())
            .and_then(path_basename_for_badge)
        {
            return Some(format!("{kind} · {fname}"));
        }
        return Some(kind);
    }
    None
}

fn sniff_fasta_port_type(text: &str, ext: &str) -> &'static str {
    let mut complete_lengths: Vec<usize> = Vec::new();
    let mut partial_len: usize = 0;
    let mut in_record = false;
    let mut has_gaps = false;
    let mut alpha_total: usize = 0;
    let mut dna_total: usize = 0;

    let lines: Vec<&str> = text.lines().collect();
    for (idx, line) in lines.iter().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with('>') {
            if in_record {
                complete_lengths.push(partial_len);
            }
            in_record = true;
            partial_len = 0;
            continue;
        }
        if !in_record {
            continue;
        }
        for ch in trimmed.chars() {
            if ch == '-' || ch == '.' {
                has_gaps = true;
                partial_len += 1;
            } else if ch.is_ascii_alphabetic() {
                alpha_total += 1;
                if matches!(ch.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'U' | 'T' | 'N') {
                    dna_total += 1;
                }
                partial_len += 1;
            } else if ch == '*' {
                partial_len += 1;
            }
        }
        if idx + 1 == lines.len() && partial_len > 0 && text.len() < 32768 {
            complete_lengths.push(partial_len);
        }
    }

    if has_gaps {
        return "alignment.msa.fasta";
    }
    if complete_lengths.len() >= 3 {
        let first_len = complete_lengths[0];
        if first_len >= 15 && complete_lengths.iter().all(|&len| len == first_len) {
            return "alignment.msa.fasta";
        }
    }
    if ext == "faa" {
        return "sequence.protein.fasta";
    }
    if ext == "fna" || ext == "ffn" {
        return "sequence.dna.fasta";
    }
    if alpha_total >= 8 && dna_total * 10 >= alpha_total * 9 {
        return "sequence.dna.fasta";
    }
    "sequence.protein.fasta"
}

pub fn infer_semantic_port_type_from_bytes(filename: &str, head: &[u8]) -> Option<&'static str> {
    let lower_name = filename.to_ascii_lowercase();
    let ext = Path::new(filename)
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase())
        .unwrap_or_default();

    if head.starts_with(b"\x89PNG\r\n\x1a\n") || ext == "png" {
        return Some("image.png");
    }
    if matches!(ext.as_str(), "fastq" | "fq")
        || lower_name.ends_with(".fastq.gz")
        || lower_name.ends_with(".fq.gz")
    {
        return Some("reads.fastq");
    }
    if ext == "bam" {
        return Some("reads.bam");
    }
    if matches!(ext.as_str(), "vcf" | "bcf") || lower_name.ends_with(".vcf.gz") {
        return Some("variants.vcf");
    }
    if ext == "sam" {
        return Some("reads.sam");
    }
    if lower_name.ends_with(".tar.gz") || ext == "tgz" {
        if lower_name.contains("traj") || lower_name.contains("md_") {
            return Some("md.trajectory_bundle");
        }
        if lower_name.contains("system") || lower_name.contains("solv") {
            return Some("md.system_bundle");
        }
        if lower_name.contains("lig") {
            return Some("md.ligand_bundle");
        }
        return Some("md.trajectory_bundle");
    }
    if matches!(ext.as_str(), "html" | "htm") {
        return Some("report.html");
    }

    let text = String::from_utf8_lossy(head);
    let stripped = text.trim_start();

    if stripped.starts_with("# STOCKHOLM") || matches!(ext.as_str(), "sto" | "stk") {
        return Some("alignment.stockholm");
    }
    if stripped.starts_with("HMMER3/") || ext == "hmm" {
        return Some("profile.hmm");
    }
    if text.contains("@<TRIPOS>MOLECULE") || ext == "mol2" {
        return Some("ligand.mol2");
    }
    if matches!(ext.as_str(), "sdf" | "mol")
        || (text.contains("M  END")
            && (text.contains("V2000") || text.contains("V3000") || text.contains("$$$$")))
    {
        return Some("ligand.sdf");
    }
    if ext == "pdbqt" {
        for line in text.lines() {
            if let Some(tag) = line.split_whitespace().next() {
                if matches!(tag, "ROOT" | "BRANCH" | "TORSDOF") {
                    return Some("ligand.pdbqt");
                }
            }
        }
        return Some("structure.pdbqt");
    }
    if matches!(ext.as_str(), "cif" | "mmcif")
        || (stripped.get(..256).unwrap_or(stripped).contains("data_")
            && text.contains("_atom_site."))
    {
        return Some("structure.mmcif");
    }
    if matches!(ext.as_str(), "pdb" | "ent") {
        return Some("structure.pdb");
    }
    if stripped.starts_with("LOCUS ") || matches!(ext.as_str(), "gb" | "gbk" | "genbank") {
        return Some("sequence.genbank");
    }
    if stripped.starts_with("##fileformat=VCF") {
        return Some("variants.vcf");
    }
    if stripped.starts_with("@HD\t") || stripped.starts_with("@SQ\t") {
        return Some("reads.sam");
    }
    if matches!(ext.as_str(), "afa" | "aln" | "a3m") {
        return Some("alignment.msa.fasta");
    }
    if matches!(
        ext.as_str(),
        "fa" | "fasta" | "fas" | "faa" | "fna" | "ffn" | "seq"
    ) || stripped.starts_with('>')
    {
        return Some(sniff_fasta_port_type(&text, &ext));
    }
    if matches!(ext.as_str(), "tsv" | "tab") {
        return Some("table.tsv");
    }
    if ext == "csv" {
        return Some("table.csv");
    }
    if ext == "json" {
        return Some("report.json");
    }

    if text
        .lines()
        .take(25)
        .any(|l| l.starts_with("ATOM  ") || l.starts_with("HETATM") || l.starts_with("HEADER"))
    {
        for line in text.lines() {
            if let Some(tag) = line.split_whitespace().next() {
                if matches!(tag, "ROOT" | "BRANCH" | "TORSDOF") {
                    return Some("ligand.pdbqt");
                }
            }
        }
        return Some("structure.pdb");
    }
    if stripped.starts_with('{') || stripped.starts_with('[') {
        return Some("report.json");
    }
    if let Some(first_non_empty) = text.lines().map(str::trim).find(|l| !l.is_empty()) {
        if first_non_empty.contains('\t') {
            return Some("table.tsv");
        }
        if first_non_empty.contains(',') {
            return Some("table.csv");
        }
    }
    if !ext.is_empty() {
        return Some("table.tsv");
    }
    None
}

pub fn infer_semantic_port_type_from_path(path: &Path) -> Option<&'static str> {
    let filename = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    if filename.is_empty() && path.as_os_str().is_empty() {
        return None;
    }
    let mut head = Vec::new();
    if let Ok(file) = std::fs::File::open(path) {
        use std::io::Read;
        let _ = file.take(32768).read_to_end(&mut head);
    }
    infer_semantic_port_type_from_bytes(filename, &head)
}

pub fn category_sort_rank(cat: &str) -> usize {
    match cat.trim().to_ascii_lowercase().as_str() {
        "data-input" => 0,
        "dna-cloning" => 1,
        "sequence-qc" => 2,
        "genomics-ngs" => 3,
        "homology" => 4,
        "alignment" => 5,
        "analysis" => 6,
        "structure" => 7,
        "protein-design" => 8,
        "docking" => 9,
        "converter" => 10,
        _ => 99,
    }
}

pub fn category_display_name(cat: &str) -> String {
    match cat.trim().to_ascii_lowercase().as_str() {
        "data-input" => "Data Input & Fetchers".to_string(),
        "dna-cloning" => "DNA, Cloning & SynBio".to_string(),
        "sequence-qc" => "Sequence QC, Stats & Formatting".to_string(),
        "genomics-ngs" => "Genomics, Reads & Variants".to_string(),
        "homology" => "Homology, Motifs & Profiles".to_string(),
        "alignment" => "Multiple Sequence Alignment".to_string(),
        "analysis" => "Evolution, Phylogeny & Properties".to_string(),
        "structure" => "3D Structure & Geometry QC".to_string(),
        "protein-design" => "Protein Design & Stability".to_string(),
        "docking" => "Pockets, Docking & Interactions".to_string(),
        "converter" => "Format Converters".to_string(),
        other => other
            .split(['-', '_'])
            .filter(|w| !w.is_empty())
            .map(|w| {
                let mut ch = w.chars();
                match ch.next() {
                    Some(first) => format!("{}{}", first.to_ascii_uppercase(), ch.as_str()),
                    None => String::new(),
                }
            })
            .collect::<Vec<_>>()
            .join(" "),
    }
}

pub const LICENSE_COLOR_COMMERCIAL: egui::Color32 = egui::Color32::from_rgb(0xF5, 0x9E, 0x0B);
pub const LICENSE_COLOR_ACADEMIC: egui::Color32 = egui::Color32::from_rgb(0x3B, 0x82, 0xF6);

/// Return true if the upstream tool license permits commercial use.
pub fn is_commercial_license(license: &str) -> bool {
    let low = license.trim().to_ascii_lowercase();
    if low.is_empty() {
        return true;
    }
    !(low.contains("non-commercial")
        || low.contains("noncommercial")
        || low.contains("academic")
        || low.contains("-nc")
        || low.contains(" nc"))
}

/// Draw a flush upper-left rounded-corner triangle indicating commercial (yellow/orange) or academic/non-commercial (blue) use.
pub fn draw_license_corner_triangle(
    painter: &egui::Painter,
    rect: egui::Rect,
    corner_radius: f32,
    size: f32,
    commercial: bool,
) {
    if size <= 1.0 || !rect.is_finite() || rect.width() < size || rect.height() < size {
        return;
    }
    let fill = if commercial {
        LICENSE_COLOR_COMMERCIAL
    } else {
        LICENSE_COLOR_ACADEMIC
    };
    let r = corner_radius.clamp(0.0, size * 0.85);
    let mut pts = Vec::with_capacity(11);
    if r > 0.25 {
        let cx = rect.min.x + r;
        let cy = rect.min.y + r;
        let steps = 8_usize;
        for i in 0..=steps {
            let theta = std::f32::consts::PI + (i as f32 / steps as f32) * std::f32::consts::FRAC_PI_2;
            pts.push(egui::pos2(cx + r * theta.cos(), cy + r * theta.sin()));
        }
    } else {
        pts.push(rect.min);
    }
    pts.push(egui::pos2(rect.min.x + size, rect.min.y));
    pts.push(egui::pos2(rect.min.x, rect.min.y + size));
    painter.add(egui::Shape::convex_polygon(pts, fill, egui::Stroke::NONE));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_byte_sizes_human_readably() {
        assert_eq!(format_bytes(512), "512 B");
        assert_eq!(format_bytes(2048), "2.0 KB");
        assert_eq!(format_bytes(3 * 1_048_576), "3.00 MB");
    }

    #[test]
    fn formats_io_conversion_badge_when_both_params_exist() {
        let mut params = Map::new();
        assert_eq!(format_io_badge(&params), None);
        params.insert("input_format".into(), Value::String("fasta".into()));
        params.insert("output_format".into(), Value::String("protein_fasta".into()));
        assert_eq!(
            format_io_badge(&params),
            Some("FASTA -> Protein FASTA".to_string())
        );
    }

    #[test]
    fn port_compatibility_checks_types_and_cardinality() {
        assert!(is_port_compatible("sequence.protein.fasta", "sequence.any.fasta", "multi", "multi").is_ok());
        assert!(is_port_compatible("sequence.protein.fasta", "bio.any", "single", "multi").is_ok());
        assert!(is_port_compatible("structure.pdb", "sequence.protein.fasta", "single", "single").is_err());
        assert!(is_port_compatible("sequence.protein.fasta", "sequence.protein.fasta", "multi", "single").is_err());
        assert!(is_port_compatible("reads.sam", "reads.alignment.any", "single", "single").is_ok());
        assert!(is_port_compatible("reads.bam", "reads.alignment.any", "single", "single").is_ok());
        assert!(is_port_compatible("alignment.msa.fasta", "reads.alignment.any", "multi", "single").is_err());
        assert!(is_port_compatible("reads.fastq", "reads.query.any", "single", "multi").is_ok());
        assert!(is_port_compatible("sequence.dna.fasta", "reads.query.any", "single", "multi").is_ok());
        assert!(is_port_compatible("sequence.protein.fasta", "reads.query.any", "single", "multi").is_err());
    }

    #[test]
    fn resolves_dynamic_output_port_type() {
        let mut map = BTreeMap::new();
        map.insert("msa_fasta".into(), "alignment.msa.fasta".into());
        let port = PortSpec {
            name: "output_file".into(),
            label: "Output".into(),
            port_type: "sequence.protein.fasta".into(),
            cardinality: "multi".into(),
            required: true,
            filename: None,
            type_from_param: Some(TypeFromParam {
                param: "output_format".into(),
                map,
            }),
        };
        let mut params = Map::new();
        params.insert("output_format".into(), Value::String("msa_fasta".into()));
        assert_eq!(resolve_output_port_type(&port, &params), "alignment.msa.fasta");
    }

    #[test]
    fn category_names_and_ranks_cover_known_and_custom_slugs() {
        assert_eq!(category_display_name("data-input"), "Data Input & Fetchers");
        assert_eq!(category_display_name("dna-cloning"), "DNA, Cloning & SynBio");
        assert_eq!(category_display_name("sequence-qc"), "Sequence QC, Stats & Formatting");
        assert_eq!(category_display_name("genomics-ngs"), "Genomics, Reads & Variants");
        assert_eq!(category_display_name("protein-design"), "Protein Design & Stability");
        assert_eq!(category_display_name("custom-tools"), "Custom Tools");
        assert!(category_sort_rank("data-input") < category_sort_rank("dna-cloning"));
        assert!(category_sort_rank("dna-cloning") < category_sort_rank("sequence-qc"));
        assert!(category_sort_rank("sequence-qc") < category_sort_rank("genomics-ngs"));
        assert!(category_sort_rank("genomics-ngs") < category_sort_rank("homology"));
        assert!(category_sort_rank("sequence-qc") < category_sort_rank("alignment"));
        assert!(category_sort_rank("protein-design") < category_sort_rank("custom-tools"));
    }

    #[test]
    fn formats_file_import_badge_with_type_and_basename() {
        let mut params = Map::new();
        params.insert("file_type".into(), Value::String("table_tsv".into()));
        params.insert(
            "file_path".into(),
            Value::String(r"C:\Users\Alice\experiments\shannon_conservation.tsv".into()),
        );
        let badge = format_io_badge(&params).unwrap();
        assert!(badge.starts_with("TSV · shannon_conserv"));
    }

    #[test]
    fn infers_semantic_port_types_from_extension_and_content() {
        assert_eq!(
            infer_semantic_port_type_from_bytes("scores.tsv", b"pos\tscore\n1\t0.5\n"),
            Some("table.tsv")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("hits.fasta", b">seq1\nMSKGEELFTGVVPIL\n"),
            Some("sequence.protein.fasta")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("gene.fasta", b">cds1\nATGGCCCTGTGGATGCGC\n"),
            Some("sequence.dna.fasta")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes(
                "msa.fasta",
                b">s1\nMK-LVV\n>s2\nMKALVV\n>s3\nMKAL-V\n"
            ),
            Some("alignment.msa.fasta")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("lig.mol2", b"@<TRIPOS>MOLECULE\n"),
            Some("ligand.mol2")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes(
                "lig.pdbqt",
                b"ROOT\nATOM      1  C   LIG     1       0.0   0.0   0.0\nENDROOT\n"
            ),
            Some("ligand.pdbqt")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes(
                "rec.pdbqt",
                b"ATOM      1  CA  ALA A   1       1.0   2.0   3.0  1.00  0.00     0.000 C\n"
            ),
            Some("structure.pdbqt")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("sample.fastq.gz", b"\x1f\x8b\x08\x00"),
            Some("reads.fastq")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("aln.sam", b"@HD\tVN:1.6\n"),
            Some("reads.sam")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("aln.bam", b"\x1f\x8b\x08\x04"),
            Some("reads.bam")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("calls.vcf", b"##fileformat=VCFv4.2\n"),
            Some("variants.vcf")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("trajectory_bundle.tar.gz", b"\x1f\x8b\x08\x00"),
            Some("md.trajectory_bundle")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("system_bundle.tar.gz", b"\x1f\x8b\x08\x00"),
            Some("md.system_bundle")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("ligand_bundle.tar.gz", b"\x1f\x8b\x08\x00"),
            Some("md.ligand_bundle")
        );
        assert_eq!(
            infer_semantic_port_type_from_bytes("fastp_report.html", b"<html><body></body></html>"),
            Some("report.html")
        );
    }

    #[test]
    fn detects_commercial_vs_academic_licenses_and_roundtrips_edge_waypoints() {
        assert!(is_commercial_license("MIT"));
        assert!(is_commercial_license("Apache-2.0"));
        assert!(is_commercial_license("BSD-3-Clause"));
        assert!(is_commercial_license("GPL-3.0-or-later"));
        assert!(is_commercial_license("LGPL-2.1-only"));
        assert!(is_commercial_license("Public-Domain"));
        assert!(!is_commercial_license("Non-Commercial Academic (Cao Lab)"));
        assert!(!is_commercial_license("CC-BY-NC-4.0"));
        assert!(!is_commercial_license("Academic Free License (NonCommercial)"));

        let edge_plain: PresetEdge = serde_json::from_str(
            r#"{"from_node":"a","from_port":"out","to_node":"b","to_port":"in"}"#,
        )
        .unwrap();
        assert!(edge_plain.waypoints.is_empty());
        let plain_json = serde_json::to_string(&edge_plain).unwrap();
        assert!(!plain_json.contains("waypoints"));

        let edge_with_wp: PresetEdge = serde_json::from_str(
            r#"{"from_node":"a","from_port":"out","to_node":"b","to_port":"in","waypoints":[{"x":120.0,"y":80.0}]}"#,
        )
        .unwrap();
        assert_eq!(edge_with_wp.waypoints.len(), 1);
        assert_eq!(edge_with_wp.waypoints[0].x, 120.0);
        assert_eq!(edge_with_wp.waypoints[0].y, 80.0);
    }
}
