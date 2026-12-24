use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::path::PathBuf;
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::Arc;
use std::thread;
use std::time::Duration;

use eframe::egui::{
    self, vec2, Align, Color32, CornerRadius, CursorIcon, FontFamily, FontId, Layout, Margin,
    Pos2, RichText, Stroke, TextStyle, UiBuilder, Vec2,
};
use egui_snarl::{
    ui::{BackgroundPattern, NodeLayout, PinPlacement, SnarlStyle, SnarlWidget, WireStyle},
    InPinId, NodeId, OutPinId, Snarl,
};
use serde_json::Value;

use crate::api::{ApiClient, ApiSidecar, SharedSidecar};
use crate::dialogs;
use crate::graph::{
    add_canvas_group, auto_layout_snarl, blank_new_node_parameters, duplicate_node, graph_signature,
    load_preset_into_snarl_with_waypoints, max_node_id_suffix, next_unique_node_id,
    recommended_cores, snarl_to_preset, BioNode, BioViewer, CRISP_SCALE, NODE_CONTENT_WIDTH,
};
use crate::icons::{self, PinLegendShape};
use crate::models::{
    category_display_name, category_sort_rank, draw_license_corner_triangle, format_bytes,
    is_commercial_license, AlignmentData, AppSettings, HostHardware, Preset, PresetGroup,
    PresetMetadata, PreviewStructureResponse, RunFilePreview, RunHistoryEntry, RunJobStatus,
    RunManifest, StructureData, ToolManifest, ToolSummary, UpdateCheckResponse,
    LICENSE_COLOR_ACADEMIC, LICENSE_COLOR_COMMERCIAL,
};
use crate::theme::{Palette, ThemeMode};
use crate::viewers::{self, AlignmentViewState, DockingBoxSpec, StructureViewState};
use crate::webview::{StructureWebView, WebViewSlot};

const FONT_SANS_REG: &[u8] = include_bytes!("../assets/fonts/IBMPlexSans-Regular.ttf");
const FONT_SANS_SEMI: &[u8] = include_bytes!("../assets/fonts/IBMPlexSans-SemiBold.ttf");
const FONT_MONO_REG: &[u8] = include_bytes!("../assets/fonts/JetBrainsMono-Regular.ttf");

fn semibold_font(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name("semibold".into()))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BottomTab {
    Script,
    Output,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AppTab {
    Workbench,
    Results,
    Settings,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ResultViewMode {
    Formatted,
    Table,
    Raw,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ResultViewerKind {
    Structure,
    Alignment,
    GenBank,
    Sam,
    Fastq,
    Html,
    Image,
    Table,
    Json,
    RawOnly,
}

fn classify_result_file(name: &str) -> ResultViewerKind {
    let lower = name.to_ascii_lowercase();
    if lower.ends_with(".png") {
        ResultViewerKind::Image
    } else if lower.ends_with(".cif")
        || lower.ends_with(".mmcif")
        || lower.ends_with(".pdb")
        || lower.ends_with(".pdbqt")
        || lower.ends_with(".sdf")
        || lower.ends_with(".mol2")
    {
        ResultViewerKind::Structure
    } else if lower.ends_with(".fasta")
        || lower.ends_with(".fa")
        || lower.ends_with(".afa")
        || lower.ends_with(".faa")
        || lower.ends_with(".fna")
        || lower.ends_with(".sto")
        || lower.ends_with(".aln")
    {
        ResultViewerKind::Alignment
    } else if lower.ends_with(".gbk") || lower.ends_with(".gb") || lower.ends_with(".genbank") {
        ResultViewerKind::GenBank
    } else if lower.ends_with(".sam") {
        ResultViewerKind::Sam
    } else if lower.ends_with(".fastq") || lower.ends_with(".fq") {
        ResultViewerKind::Fastq
    } else if lower.ends_with(".html") || lower.ends_with(".htm") {
        ResultViewerKind::Html
    } else if lower.ends_with(".tsv") || lower.ends_with(".tab") || lower.ends_with(".csv") {
        ResultViewerKind::Table
    } else if lower.ends_with(".json") {
        ResultViewerKind::Json
    } else {
        ResultViewerKind::RawOnly
    }
}

#[derive(Clone)]
struct LoadedPipeline {
    label: String,
    preset: Preset,
    source_path: Option<PathBuf>,
}

enum WorkerEvent {
    Loaded {
        hardware: HostHardware,
        tools: Vec<ToolSummary>,
        pipelines: Vec<LoadedPipeline>,
        settings: Option<AppSettings>,
        history: Vec<RunHistoryEntry>,
    },
    HardwareRefreshed(HostHardware),
    ToolEnvChanged {
        tool_id: String,
        installed: bool,
        tools: Vec<ToolSummary>,
    },
    BulkInstallProgress {
        done: usize,
        total: usize,
        current_tool: String,
        tools: Option<Vec<ToolSummary>>,
    },
    BulkInstallFinished {
        installed_count: usize,
        failed: Vec<String>,
        tools: Vec<ToolSummary>,
    },
    ModeSaved(Vec<ToolSummary>),
    Validated(Vec<String>),
    Compiled(String),
    RunProgress(RunJobStatus),
    RunFinished(RunManifest),
    RunCancelled(Option<RunManifest>),
    SettingsLoaded(AppSettings),
    RunHistoryLoaded(Vec<RunHistoryEntry>),
    FilePreviewLoaded {
        request_id: u64,
        preview: RunFilePreview,
        structure: Option<StructureData>,
        alignment: Option<AlignmentData>,
        image_rgba: Option<(usize, usize, Vec<u8>)>,
        conservation: Option<Vec<viewers::ConservationRow>>,
        companion_plot_script: Option<(String, String)>,
        companion_svg_rel: Option<String>,
        viewer_error: Option<String>,
    },
    OutputFileSaved(PathBuf),
    NodeFilePicked {
        node_id: NodeId,
        field_name: String,
        is_static_input: bool,
        normalized_path: String,
        detected_port_type: Option<String>,
    },
    PipelineOpened {
        path: PathBuf,
        preset: Preset,
    },
    PipelineSaved {
        path: PathBuf,
        preset: Preset,
    },
    ScriptExported(PathBuf),
    UpdateChecked(UpdateCheckResponse),
    Error(String),
}

fn draw_running_dot(ui: &mut egui::Ui, size: f32, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(vec2(size, size), egui::Sense::hover());
    if ui.is_rect_visible(rect) {
        let center = rect.center();
        let outer_r = (size * 0.44).max(3.5);
        let inner_r = (size * 0.25).max(2.2);
        let halo = Color32::from_rgba_unmultiplied(color.r(), color.g(), color.b(), 64);
        ui.painter().circle_filled(center, outer_r, halo);
        ui.painter().circle_filled(center, inner_r, color);
    }
}

fn has_docking_box_params(manifest: &ToolManifest) -> bool {
    let has = |name: &str| manifest.parameters.iter().any(|p| p.name == name);
    has("center_x") && has("center_y") && has("center_z") && has("box_size_angstrom")
}

struct DockingBoxPopupState {
    open: bool,
    node_id: Option<NodeId>,
    node_name: String,
    box_mode: String,
    center: [f32; 3],
    box_size: f32,
    padding: f32,
    pdb_input: String,
    path_input: String,
    source_label: String,
    picked_hint: Option<String>,
    loading: bool,
    error: Option<String>,
    structure: Option<StructureData>,
    view_state: StructureViewState,
    rx: Option<Receiver<Result<PreviewStructureResponse, String>>>,
}

impl Default for DockingBoxPopupState {
    fn default() -> Self {
        Self {
            open: false,
            node_id: None,
            node_name: String::new(),
            box_mode: "auto_ligand".to_string(),
            center: [0.0, 0.0, 0.0],
            box_size: 24.0,
            padding: 8.0,
            pdb_input: String::new(),
            path_input: String::new(),
            source_label: String::new(),
            picked_hint: None,
            loading: false,
            error: None,
            structure: None,
            view_state: StructureViewState::default(),
            rx: None,
        }
    }
}

pub struct LocalBiolabApp {
    _sidecar: SharedSidecar,
    client: ApiClient,
    tx: Sender<WorkerEvent>,
    rx: Receiver<WorkerEvent>,

    theme: ThemeMode,
    active_tab: AppTab,
    hardware: Option<HostHardware>,
    tools: Vec<ToolSummary>,
    pipelines: Vec<LoadedPipeline>,
    active_pipeline_idx: Option<usize>,
    active_file_path: Option<PathBuf>,
    pipeline_meta: PresetMetadata,

    snarl: Snarl<BioNode>,
    snarl_style: SnarlStyle,
    snarl_epoch: u64,
    last_snarl_transform: egui::emath::TSTransform,
    selected_node: Option<NodeId>,
    next_node_counter: usize,
    dragging_palette_tool: Option<ToolSummary>,
    wire_waypoints: HashMap<(OutPinId, InPinId), Vec<Pos2>>,
    canvas_groups: Vec<PresetGroup>,
    undo_stack: Vec<Preset>,
    redo_stack: Vec<Preset>,
    last_undo_snapshot: Option<(String, Preset)>,

    show_all_descriptions: bool,
    show_inspector_help: bool,
    expanded_tool_ids: HashSet<String>,
    tool_search: String,
    collapsed_categories: HashSet<String>,
    busy_tool_id: Option<String>,
    install_queue: VecDeque<String>,
    bulk_install_open: bool,
    bulk_install_selected: BTreeSet<String>,
    bulk_install_search: String,
    bulk_install_progress: Option<(usize, usize, String)>,
    is_running: bool,
    stop_requested: bool,
    stop_sent_job_id: Option<String>,
    confirm_delete_pipeline: bool,

    show_bottom_panel: bool,
    bottom_tab: BottomTab,
    compiled_script: String,
    last_compiled_sig: String,
    run_result: Option<RunManifest>,
    run_status: Option<RunJobStatus>,
    runs_dir: String,
    default_runs_dir: String,
    runs_dir_input: String,
    default_cpu_cores: Option<u32>,
    default_cpu_cores_draft: u32,
    default_ram_gb: Option<f32>,
    default_ram_gb_draft: f32,
    run_resources_open: bool,
    run_split_rect: Option<egui::Rect>,
    run_history: Vec<RunHistoryEntry>,
    expanded_runs: BTreeSet<String>,
    expanded_result_nodes: BTreeSet<(String, String)>,
    selected_run_id: Option<String>,
    selected_file_rel: Option<String>,
    file_preview: Option<RunFilePreview>,
    structure_preview: Option<StructureData>,
    alignment_preview: Option<AlignmentData>,
    image_preview: Option<(usize, usize, egui::TextureHandle)>,
    image_zoom: f32,
    conservation_preview: Option<Vec<viewers::ConservationRow>>,
    companion_plot_script: Option<(String, String)>,
    companion_svg_rel: Option<String>,
    viewer_error: Option<String>,
    result_view_mode: ResultViewMode,
    structure_view: StructureViewState,
    structure_webview: StructureWebView,
    alignment_view: AlignmentViewState,
    conservation_view: viewers::ConservationPlotState,
    table_view: viewers::TableViewState,
    loading_preview: bool,
    preview_request_id: u64,
    docking_popup: DockingBoxPopupState,
    last_rendered_tab: AppTab,
    last_screen_size: Vec2,
    swapchain_flush_frames: u8,
    banner: Option<(bool, String)>,
    available_update: Option<UpdateCheckResponse>,
    initial_loaded: bool,
    startup_error: Option<String>,
}

fn configure_fonts(ctx: &egui::Context) {
    let mut fonts = egui::FontDefinitions::default();
    fonts.font_data.insert(
        "plex_regular".to_owned(),
        Arc::new(egui::FontData::from_static(FONT_SANS_REG)),
    );
    fonts.font_data.insert(
        "plex_semibold".to_owned(),
        Arc::new(egui::FontData::from_static(FONT_SANS_SEMI)),
    );
    fonts.font_data.insert(
        "jetbrains_mono".to_owned(),
        Arc::new(egui::FontData::from_static(FONT_MONO_REG)),
    );

    if let Some(family) = fonts.families.get_mut(&FontFamily::Proportional) {
        family.insert(0, "plex_regular".to_owned());
    }
    if let Some(family) = fonts.families.get_mut(&FontFamily::Monospace) {
        family.insert(0, "jetbrains_mono".to_owned());
    }
    fonts.families.insert(
        FontFamily::Name("semibold".into()),
        vec!["plex_semibold".to_owned(), "plex_regular".to_owned()],
    );
    ctx.set_fonts(fonts);
}

fn configure_visuals(ctx: &egui::Context, pal: Palette) {
    let mut visuals = if pal.is_dark {
        egui::Visuals::dark()
    } else {
        egui::Visuals::light()
    };
    visuals.window_fill = pal.bg_surface;
    visuals.window_stroke = Stroke::new(1.0_f32, pal.border_strong);
    visuals.window_shadow = egui::Shadow::NONE;
    visuals.panel_fill = pal.bg_panel;
    visuals.faint_bg_color = pal.bg_input;
    visuals.extreme_bg_color = pal.bg_input;
    visuals.override_text_color = Some(pal.ink);

    visuals.widgets.noninteractive.bg_fill = pal.bg_panel;
    visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0_f32, pal.border);
    visuals.widgets.noninteractive.fg_stroke = Stroke::new(1.0_f32, pal.ink);
    visuals.widgets.noninteractive.corner_radius = CornerRadius::same(6);

    visuals.widgets.inactive.weak_bg_fill = if pal.is_dark {
        pal.bg_surface
    } else {
        pal.bg_input
    };
    visuals.widgets.inactive.bg_fill = if pal.is_dark {
        pal.bg_surface
    } else {
        Color32::from_rgb(0xD8, 0xE2, 0xEC)
    };
    visuals.widgets.inactive.bg_stroke = Stroke::new(1.0_f32, pal.border);
    visuals.widgets.inactive.fg_stroke = Stroke::new(1.0_f32, pal.ink);
    visuals.widgets.inactive.corner_radius = CornerRadius::same(6);

    visuals.widgets.hovered.weak_bg_fill = pal.bg_hover;
    visuals.widgets.hovered.bg_fill = pal.bg_hover;
    visuals.widgets.hovered.bg_stroke = Stroke::new(1.0_f32, pal.border_strong);
    visuals.widgets.hovered.fg_stroke = Stroke::new(1.0_f32, pal.ink);
    visuals.widgets.hovered.corner_radius = CornerRadius::same(6);

    visuals.widgets.active.weak_bg_fill = pal.accent_dim;
    visuals.widgets.active.bg_fill = pal.accent_dim;
    visuals.widgets.active.bg_stroke = Stroke::new(1.5_f32, pal.accent);
    visuals.widgets.active.fg_stroke = Stroke::new(1.0_f32, pal.ink);
    visuals.widgets.active.corner_radius = CornerRadius::same(6);

    visuals.slider_trailing_fill = true;
    visuals.selection.bg_fill = pal.accent_dim;
    visuals.selection.stroke = Stroke::new(1.5_f32, pal.accent);
    ctx.set_visuals(visuals);

    ctx.style_mut(|style| {
        style
            .text_styles
            .insert(TextStyle::Heading, semibold_font(16.0));
        style
            .text_styles
            .insert(TextStyle::Body, FontId::proportional(13.5));
        style
            .text_styles
            .insert(TextStyle::Button, FontId::proportional(13.0));
        style
            .text_styles
            .insert(TextStyle::Small, FontId::proportional(11.5));
        style
            .text_styles
            .insert(TextStyle::Monospace, FontId::monospace(12.5));
        style.spacing.item_spacing = Vec2::new(8.0, 7.0);
        style.spacing.button_padding = Vec2::new(11.0, 6.0);
        style.spacing.scroll.bar_width = 7.0;
    });
}

fn build_snarl_style(pal: Palette) -> SnarlStyle {
    SnarlStyle {
        node_layout: Some(NodeLayout::sandwich().with_min_pin_row_height(24.0)),
        pin_placement: Some(PinPlacement::Edge),
        collapsible: Some(false),
        header_drag_space: Some(Vec2::ZERO),
        crisp_magnified_text: Some(true),
        node_frame: Some(egui::Frame {
            inner_margin: Margin::symmetric(10, 9),
            outer_margin: Margin::ZERO,
            corner_radius: CornerRadius::same(10),
            fill: pal.bg_surface,
            stroke: Stroke::new(1.0_f32, pal.node_border),
            shadow: egui::Shadow::NONE,
        }),
        header_frame: Some(egui::Frame {
            inner_margin: Margin::symmetric(8, 6),
            outer_margin: Margin::ZERO,
            corner_radius: CornerRadius::same(6),
            fill: pal.bg_panel,
            stroke: Stroke::NONE,
            shadow: egui::Shadow::NONE,
        }),
        pin_size: Some(10.0),
        pin_stroke: Some(Stroke::new(1.5_f32, pal.bg_surface)),
        wire_width: Some(0.0),
        wire_style: Some(WireStyle::Bezier5),
        bg_frame: Some(egui::Frame::new().fill(pal.bg_canvas)),
        bg_pattern: Some(BackgroundPattern::grid(Vec2::new(32.0, 32.0), 0.0)),
        bg_pattern_stroke: Some(Stroke::new(1.0_f32, pal.grid_stroke)),
        min_scale: Some(0.35),
        max_scale: Some(CRISP_SCALE),
        centering: Some(true),
        ..SnarlStyle::new()
    }
}

fn is_file_path_param(name: &str) -> bool {
    name == "file_path" || name.ends_with("_path")
}

fn apply_inferred_port_type(
    manifest: &ToolManifest,
    params: &mut serde_json::Map<String, Value>,
    detected_port_type: Option<&str>,
) {
    let auto_detect = params
        .get("auto_detect_type")
        .and_then(|v| v.as_bool())
        .unwrap_or(true);
    if !auto_detect {
        return;
    }
    let Some(port_type) = detected_port_type else {
        return;
    };
    for port in &manifest.ports.outputs {
        if let Some(tfp) = &port.type_from_param {
            if let Some((enum_key, _)) = tfp.map.iter().find(|(_, mapped)| mapped.as_str() == port_type) {
                params.insert(tfp.param.clone(), Value::String(enum_key.clone()));
            }
        }
    }
}

fn draw_param_control(
    ui: &mut egui::Ui,
    pal: Palette,
    node_id: &str,
    param: &crate::models::ParameterSpec,
    entry: &mut Value,
    col_w: f32,
    show_help: bool,
) -> bool {
    let safe_w = col_w.max(105.0);
    ui.set_max_width(safe_w);
    let mut browse_clicked = false;

    ui.add(
        egui::Label::new(
            RichText::new(&param.label)
                .font(semibold_font(12.5))
                .color(pal.ink),
        )
        .wrap(),
    )
    .on_hover_text(&param.help);
    ui.add_space(4.0);

    match param.param_type.as_str() {
        "enum" => {
            if let Some(opts) = &param.options {
                let current = entry.as_str().unwrap_or("").to_string();
                let mut selected = current.clone();
                egui::ComboBox::from_id_salt(format!("param_{}_{}", node_id, param.name))
                    .width((safe_w - 6.0).clamp(72.0, 220.0))
                    .selected_text(&selected)
                    .show_ui(ui, |ui| {
                        for opt in opts {
                            ui.selectable_value(&mut selected, opt.clone(), opt);
                        }
                    });
                if selected != current {
                    *entry = Value::String(selected);
                }
            }
        }
        "boolean" => {
            let mut b = entry.as_bool().unwrap_or(false);
            if ui.checkbox(&mut b, "Enabled").changed() {
                *entry = Value::Bool(b);
            }
        }
        "integer" => {
            let mut n = entry.as_i64().unwrap_or(0);
            let min = param.min.unwrap_or(-1_000_000.0) as i64;
            let max = param.max.unwrap_or(1_000_000.0) as i64;
            if ui
                .add(egui::DragValue::new(&mut n).range(min..=max))
                .changed()
            {
                *entry = Value::from(n);
            }
        }
        "number" => {
            let mut f = entry.as_f64().unwrap_or(0.0);
            let min = param.min.unwrap_or(-1e9);
            let max = param.max.unwrap_or(1e9);
            if ui
                .add(egui::DragValue::new(&mut f).speed(0.0001).range(min..=max))
                .changed()
            {
                if let Some(num) = serde_json::Number::from_f64(f) {
                    *entry = Value::Number(num);
                }
            }
        }
        _ => {
            let mut s = entry.as_str().unwrap_or("").to_string();
            if is_file_path_param(&param.name) {
                ui.horizontal(|ui| {
                    let browse_w = 68.0_f32;
                    let edit_w = (safe_w - browse_w - 8.0).max(70.0);
                    if ui
                        .add(
                            egui::TextEdit::singleline(&mut s)
                                .hint_text("Select or paste file path")
                                .desired_width(edit_w),
                        )
                        .changed()
                    {
                        *entry = Value::String(s.clone());
                    }
                    if ui
                        .add_sized(
                            vec2(browse_w, 24.0),
                            egui::Button::new(RichText::new("Browse...").size(11.5)),
                        )
                        .clicked()
                    {
                        browse_clicked = true;
                    }
                });
            } else {
                let hint = param
                    .default
                    .as_str()
                    .map(|d| d.trim())
                    .filter(|d| !d.is_empty())
                    .map(|d| format!("e.g. {d}"))
                    .unwrap_or_default();
                let mut te =
                    egui::TextEdit::singleline(&mut s).desired_width((safe_w - 6.0).max(96.0));
                if !hint.is_empty() {
                    te = te.hint_text(hint);
                }
                if ui.add(te).changed() {
                    *entry = Value::String(s);
                }
            }
        }
    }

    if show_help && !param.help.is_empty() {
        ui.add_space(4.0);
        ui.label(
            RichText::new(&param.help)
                .size(11.0)
                .color(pal.ink_secondary),
        );
    }
    browse_clicked
}

fn format_run_timestamp(run_id: &str) -> String {
    let bytes = run_id.as_bytes();
    if bytes.len() >= 15
        && bytes[0..8].iter().all(|b| b.is_ascii_digit())
        && bytes[8] == b'T'
        && bytes[9..13].iter().all(|b| b.is_ascii_digit())
    {
        return format!(
            "{}-{}-{} · {}:{}",
            &run_id[0..4],
            &run_id[4..6],
            &run_id[6..8],
            &run_id[9..11],
            &run_id[11..13],
        );
    }
    run_id.to_string()
}

fn file_kind_badge(filename: &str) -> (&'static str, Color32) {
    match classify_result_file(filename) {
        ResultViewerKind::Structure => ("3D", Color32::from_rgb(0xF5, 0x9E, 0x0B)),
        ResultViewerKind::Alignment => ("SEQ", Color32::from_rgb(0x14, 0xB8, 0xA6)),
        ResultViewerKind::GenBank => ("GBK", Color32::from_rgb(0x10, 0xB9, 0x81)),
        ResultViewerKind::Sam => ("SAM", Color32::from_rgb(0x06, 0xB6, 0xD4)),
        ResultViewerKind::Fastq => ("FQ", Color32::from_rgb(0x38, 0xBD, 0xF8)),
        ResultViewerKind::Html => ("HTML", Color32::from_rgb(0xEC, 0x48, 0x99)),
        ResultViewerKind::Image => ("IMG", Color32::from_rgb(0x10, 0xB9, 0x81)),
        ResultViewerKind::Table => {
            if filename.to_ascii_lowercase().ends_with(".csv") {
                ("CSV", Color32::from_rgb(0x3B, 0x82, 0xF6))
            } else {
                ("TSV", Color32::from_rgb(0x3B, 0x82, 0xF6))
            }
        }
        ResultViewerKind::Json => ("JSON", Color32::from_rgb(0xA8, 0x55, 0xF7)),
        ResultViewerKind::RawOnly => ("TXT", Color32::from_rgb(0x94, 0xA3, 0xB8)),
    }
}

fn fit_text_to_px(painter: &egui::Painter, text: &str, font: &FontId, max_w: f32) -> String {
    if max_w <= 12.0 || text.is_empty() {
        return String::new();
    }
    let full_galley = painter.layout_no_wrap(text.to_string(), font.clone(), Color32::WHITE);
    if full_galley.size().x <= max_w {
        return text.to_string();
    }
    let chars: Vec<char> = text.chars().collect();
    let mut lo = 0usize;
    let mut hi = chars.len();
    while lo < hi {
        let mid = (lo + hi + 1) / 2;
        let candidate: String = chars[..mid].iter().collect::<String>() + "…";
        let g = painter.layout_no_wrap(candidate, font.clone(), Color32::WHITE);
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

impl LocalBiolabApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        let theme = ThemeMode::load_saved();
        let pal = Palette::for_mode(theme);
        configure_fonts(&cc.egui_ctx);
        configure_visuals(&cc.egui_ctx, pal);
        let sidecar = SharedSidecar::new();
        let client = ApiClient::default();
        let (tx, rx) = mpsc::channel();

        let app = Self {
            _sidecar: sidecar,
            client,
            tx,
            rx,
            theme,
            active_tab: AppTab::Workbench,
            hardware: None,
            tools: Vec::new(),
            pipelines: Vec::new(),
            active_pipeline_idx: None,
            active_file_path: None,
            pipeline_meta: PresetMetadata {
                name: "New Pipeline".to_string(),
                description: "Created in LocalBiolab desktop workbench".to_string(),
                author: None,
            },
            snarl: Snarl::new(),
            snarl_style: build_snarl_style(pal),
            snarl_epoch: 1,
            last_snarl_transform: egui::emath::TSTransform::IDENTITY,
            selected_node: None,
            next_node_counter: 1,
            dragging_palette_tool: None,
            wire_waypoints: HashMap::new(),
            canvas_groups: Vec::new(),
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
            last_undo_snapshot: None,
            show_all_descriptions: false,
            show_inspector_help: false,
            expanded_tool_ids: HashSet::new(),
            tool_search: String::new(),
            collapsed_categories: HashSet::new(),
            busy_tool_id: None,
            install_queue: VecDeque::new(),
            bulk_install_open: false,
            bulk_install_selected: BTreeSet::new(),
            bulk_install_search: String::new(),
            bulk_install_progress: None,
            is_running: false,
            stop_requested: false,
            stop_sent_job_id: None,
            confirm_delete_pipeline: false,
            show_bottom_panel: false,
            bottom_tab: BottomTab::Script,
            compiled_script: String::new(),
            last_compiled_sig: String::new(),
            run_result: None,
            run_status: None,
            runs_dir: String::new(),
            default_runs_dir: String::new(),
            runs_dir_input: String::new(),
            default_cpu_cores: None,
            default_cpu_cores_draft: 4,
            default_ram_gb: None,
            default_ram_gb_draft: 8.0,
            run_resources_open: false,
            run_split_rect: None,
            run_history: Vec::new(),
            expanded_runs: BTreeSet::new(),
            expanded_result_nodes: BTreeSet::new(),
            selected_run_id: None,
            selected_file_rel: None,
            file_preview: None,
            structure_preview: None,
            alignment_preview: None,
            image_preview: None,
            image_zoom: 0.0,
            conservation_preview: None,
            companion_plot_script: None,
            companion_svg_rel: None,
            viewer_error: None,
            result_view_mode: ResultViewMode::Formatted,
            structure_view: StructureViewState::default(),
            structure_webview: StructureWebView::default(),
            alignment_view: AlignmentViewState::default(),
            conservation_view: viewers::ConservationPlotState::default(),
            table_view: viewers::TableViewState::default(),
            loading_preview: false,
            preview_request_id: 0,
            docking_popup: DockingBoxPopupState::default(),
            last_rendered_tab: AppTab::Workbench,
            last_screen_size: Vec2::ZERO,
            swapchain_flush_frames: 3,
            banner: None,
            available_update: None,
            initial_loaded: false,
            startup_error: None,
        };
        app.spawn_initial_load(cc.egui_ctx.clone());
        app
    }

    fn spawn_initial_load(&self, ctx: egui::Context) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        let sidecar_slot = self._sidecar.clone();
        thread::spawn(move || {
            let started_sidecar = ApiSidecar::ensure_running();
            sidecar_slot.store(started_sidecar);

            let mut last_err = String::new();
            for attempt in 0..5 {
                let res = (|| -> Result<
                    (
                        HostHardware,
                        Vec<ToolSummary>,
                        Vec<LoadedPipeline>,
                        Option<AppSettings>,
                        Vec<RunHistoryEntry>,
                    ),
                    String,
                > {
                    let (hw, tools, preset_entries, settings) = match client.get_bootstrap() {
                        Ok(boot) => (boot.hardware, boot.tools, boot.presets, Some(boot.settings)),
                        Err(_) => {
                            let hw = client.get_hardware()?;
                            let tools = client.get_tools()?;
                            let presets = client.get_presets()?;
                            let settings = client.get_settings().ok();
                            (hw, tools, presets, settings)
                        }
                    };
                    let mut pipelines = Vec::new();
                    for entry in preset_entries {
                        pipelines.push(LoadedPipeline {
                            label: format!("{} (Starter)", entry.preset.metadata.name),
                            preset: entry.preset,
                            source_path: None,
                        });
                    }
                    for path in dialogs::list_local_pipeline_files() {
                        if let Ok(text) = std::fs::read_to_string(&path) {
                            if let Ok(preset) = client.parse_preset_yaml(&text) {
                                pipelines.push(LoadedPipeline {
                                    label: preset.metadata.name.clone(),
                                    preset,
                                    source_path: Some(path),
                                });
                            }
                        }
                    }
                    Ok((hw, tools, pipelines, settings, Vec::new()))
                })();
                match res {
                    Ok((hardware, tools, pipelines, settings, history)) => {
                        let _ = tx.send(WorkerEvent::Loaded {
                            hardware,
                            tools,
                            pipelines,
                            settings,
                            history,
                        });
                        ctx.request_repaint();
                        return;
                    }
                    Err(err) => {
                        last_err = err;
                        if attempt < 4 {
                            thread::sleep(Duration::from_millis(500));
                        }
                    }
                }
            }
            let _ = tx.send(WorkerEvent::Error(last_err));
            ctx.request_repaint();
        });
    }

    fn spawn_compile(&self, ctx: egui::Context, preset: Preset) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let evt = match client.compile_preset(&preset) {
                Ok(res) => WorkerEvent::Compiled(res.script),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_update_check(&self, ctx: egui::Context) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            if let Ok(upd) = client.check_updates() {
                if upd.update_available {
                    let _ = tx.send(WorkerEvent::UpdateChecked(upd));
                    ctx.request_repaint();
                }
            }
        });
    }

    fn spawn_pick_file_for_node(
        &self,
        ctx: egui::Context,
        node_id: NodeId,
        field_name: String,
        is_static_input: bool,
        current_raw: &str,
    ) {
        let tx = self.tx.clone();
        let backend_is_wsl2 = self.hardware.as_ref().map(|h| h.is_wsl2).unwrap_or(false);
        let from_field_dir = if !current_raw.trim().is_empty() {
            let resolved = dialogs::host_readable_path(current_raw);
            if resolved.is_dir() {
                Some(resolved)
            } else {
                resolved.parent().filter(|p| p.exists()).map(PathBuf::from)
            }
        } else {
            None
        };
        let init_dir = from_field_dir
            .or_else(|| {
                self.active_file_path
                    .as_ref()
                    .and_then(|p| p.parent().map(PathBuf::from))
            })
            .or_else(dialogs::user_pipelines_dir);

        thread::spawn(move || {
            let Some(picked) = dialogs::pick_open_data_file(init_dir.as_deref()) else {
                return;
            };
            let normalized_path = dialogs::normalize_selected_file_path(&picked, backend_is_wsl2);
            let detected_port_type =
                crate::models::infer_semantic_port_type_from_path(&picked).map(|s| s.to_string());
            let _ = tx.send(WorkerEvent::NodeFilePicked {
                node_id,
                field_name,
                is_static_input,
                normalized_path,
                detected_port_type,
            });
            ctx.request_repaint();
        });
    }

    fn spawn_open_pipeline_dialog(&self, ctx: egui::Context) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        let init_dir = self
            .active_file_path
            .as_ref()
            .and_then(|p| p.parent().map(PathBuf::from))
            .or_else(dialogs::user_pipelines_dir);
        thread::spawn(move || {
            let Some(path) = dialogs::pick_open_pipeline_file(init_dir.as_deref()) else {
                return;
            };
            let evt = match std::fs::read_to_string(&path)
                .map_err(|e| format!("Could not read {}: {e}", path.display()))
                .and_then(|text| client.parse_preset_yaml(&text))
            {
                Ok(preset) => WorkerEvent::PipelineOpened { path, preset },
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_save_pipeline(&self, ctx: egui::Context, choose_path: bool) {
        let preset = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let client = self.client.clone();
        let tx = self.tx.clone();
        let existing_path = if choose_path {
            None
        } else {
            self.active_file_path.clone()
        };
        let default_dir = self
            .active_file_path
            .as_ref()
            .and_then(|p| p.parent().map(PathBuf::from))
            .or_else(dialogs::user_pipelines_dir);
        let default_name = format!("{}.localbiolab.yaml", dialogs::slugify_filename(&preset.metadata.name));

        thread::spawn(move || {
            let target_path = if let Some(path) = existing_path {
                Some(path)
            } else if choose_path {
                dialogs::pick_save_pipeline_file(default_dir.as_deref(), &default_name)
            } else {
                default_dir.map(|d| d.join(&default_name))
            };
            let Some(path) = target_path else {
                return;
            };

            let evt = (|| -> Result<WorkerEvent, String> {
                let yaml = client.serialize_preset_yaml(&preset)?;
                if let Some(parent) = path.parent() {
                    std::fs::create_dir_all(parent).map_err(|e| {
                        format!("Could not create folder {}: {e}", parent.display())
                    })?;
                }
                std::fs::write(&path, yaml)
                    .map_err(|e| format!("Could not write {}: {e}", path.display()))?;
                Ok(WorkerEvent::PipelineSaved { path, preset })
            })();

            let msg = match evt {
                Ok(e) => e,
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(msg);
            ctx.request_repaint();
        });
    }

    fn spawn_export_script(&self, ctx: egui::Context) {
        let preset = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let client = self.client.clone();
        let tx = self.tx.clone();
        let default_dir = self
            .active_file_path
            .as_ref()
            .and_then(|p| p.parent().map(PathBuf::from))
            .or_else(dialogs::user_pipelines_dir);
        let default_name = format!("{}.py", dialogs::slugify_filename(&preset.metadata.name));

        thread::spawn(move || {
            let Some(path) = dialogs::pick_save_script_file(default_dir.as_deref(), &default_name)
            else {
                return;
            };
            let evt = match client.compile_preset(&preset).and_then(|res| {
                std::fs::write(&path, res.script)
                    .map_err(|e| format!("Could not write {}: {e}", path.display()))
            }) {
                Ok(()) => WorkerEvent::ScriptExported(path),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_refresh_history(&self, ctx: egui::Context) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let evt = match client.get_run_history() {
                Ok(list) => WorkerEvent::RunHistoryLoaded(list),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_load_preview(&mut self, ctx: egui::Context, run_id: String, rel_path: String) {
        self.preview_request_id = self.preview_request_id.wrapping_add(1);
        let req_id = self.preview_request_id;
        self.selected_run_id = Some(run_id.clone());
        self.selected_file_rel = Some(rel_path.clone());
        self.structure_preview = None;
        self.alignment_preview = None;
        self.image_preview = None;
        self.conservation_preview = None;
        self.companion_plot_script = None;
        self.companion_svg_rel = None;
        self.viewer_error = None;
        self.loading_preview = true;
        let run_files = self
            .run_history
            .iter()
            .find(|r| r.run_id == run_id)
            .map(|r| &r.files);
        let size_hint = run_files
            .and_then(|files| files.iter().find(|f| f.rel_path == rel_path))
            .map(|f| f.size_bytes)
            .unwrap_or(0);
        let viewer_kind = classify_result_file(&rel_path);
        let (script_rel, companion_svg_rel) = if viewer_kind == ResultViewerKind::Image {
            let rel_path_obj = std::path::Path::new(&rel_path);
            let stem = rel_path_obj
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("");
            let parent_dir = rel_path_obj
                .parent()
                .and_then(|p| p.to_str())
                .filter(|s| !s.is_empty());
            let join_rel = |name: &str| -> String {
                match parent_dir {
                    Some(dir) => format!("{dir}/{name}"),
                    None => name.to_string(),
                }
            };
            let script_cand = (!stem.is_empty()).then(|| join_rel(&format!("reproduce_{stem}.py")));
            let svg_cand = (!stem.is_empty()).then(|| join_rel(&format!("{stem}.svg")));
            let srel = run_files.and_then(|files| {
                let c = script_cand.as_deref()?;
                files
                    .iter()
                    .find(|f| f.rel_path == c)
                    .map(|f| f.rel_path.clone())
            });
            let svgrel = run_files.and_then(|files| {
                let c = svg_cand.as_deref()?;
                files
                    .iter()
                    .find(|f| f.rel_path == c)
                    .map(|f| f.rel_path.clone())
            });
            (srel, svgrel)
        } else {
            (None, None)
        };
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            if viewer_kind == ResultViewerKind::Image {
                let filename = std::path::Path::new(&rel_path)
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or(&rel_path)
                    .to_string();
                let mut image_rgba = None;
                let mut viewer_error = None;
                match client.get_run_image(&run_id, &rel_path) {
                    Ok((w, h, rgba)) => image_rgba = Some((w, h, rgba)),
                    Err(err) => viewer_error = Some(err),
                }
                let companion_plot_script = script_rel.and_then(|srel| {
                    let sname = std::path::Path::new(&srel)
                        .file_name()
                        .and_then(|s| s.to_str())
                        .unwrap_or("reproduce_plot.py")
                        .to_string();
                    client
                        .get_run_file(&run_id, &srel, 131_072)
                        .ok()
                        .map(|rf| (sname, rf.content))
                });
                let _ = tx.send(WorkerEvent::FilePreviewLoaded {
                    request_id: req_id,
                    preview: RunFilePreview {
                        run_id,
                        rel_path,
                        filename,
                        size_bytes: size_hint,
                        truncated: false,
                        content: String::new(),
                    },
                    structure: None,
                    alignment: None,
                    image_rgba,
                    conservation: None,
                    companion_plot_script,
                    companion_svg_rel,
                    viewer_error,
                });
                ctx.request_repaint();
                return;
            }

            let max_bytes = if matches!(
                viewer_kind,
                ResultViewerKind::Table
                    | ResultViewerKind::GenBank
                    | ResultViewerKind::Sam
                    | ResultViewerKind::Fastq
            ) {
                524_288
            } else {
                131_072
            };
            let evt = match client.get_run_file(&run_id, &rel_path, max_bytes) {
                Ok(preview) => {
                    let mut structure = None;
                    let mut alignment = None;
                    let mut conservation = None;
                    let mut viewer_error = None;
                    match viewer_kind {
                        ResultViewerKind::Structure => {
                            match client.get_run_structure(&run_id, &rel_path) {
                                Ok(s) => structure = Some(s),
                                Err(err) => viewer_error = Some(err),
                            }
                        }
                        ResultViewerKind::Alignment => {
                            match client.get_run_alignment(&run_id, &rel_path) {
                                Ok(a) => alignment = Some(a),
                                Err(err) => viewer_error = Some(err),
                            }
                        }
                        ResultViewerKind::Table => {
                            conservation = viewers::parse_conservation_tsv(&preview.content);
                        }
                        ResultViewerKind::Image
                        | ResultViewerKind::GenBank
                        | ResultViewerKind::Sam
                        | ResultViewerKind::Fastq
                        | ResultViewerKind::Html
                        | ResultViewerKind::Json
                        | ResultViewerKind::RawOnly => {}
                    }
                    WorkerEvent::FilePreviewLoaded {
                        request_id: req_id,
                        preview,
                        structure,
                        alignment,
                        image_rgba: None,
                        conservation,
                        companion_plot_script: None,
                        companion_svg_rel: None,
                        viewer_error,
                    }
                }
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_change_runs_dir(&self, ctx: egui::Context, new_dir: String) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            match client.set_runs_dir(&new_dir) {
                Ok(settings) => {
                    let _ = tx.send(WorkerEvent::SettingsLoaded(settings));
                    if let Ok(hist) = client.get_run_history() {
                        let _ = tx.send(WorkerEvent::RunHistoryLoaded(hist));
                    }
                }
                Err(err) => {
                    let _ = tx.send(WorkerEvent::Error(err));
                }
            }
            ctx.request_repaint();
        });
    }

    fn spawn_pick_runs_dir(&self, ctx: egui::Context) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let Some(folder) = dialogs::pick_folder("Choose LocalBiolab Output Folder") else {
                return;
            };
            let path_str = folder.to_string_lossy().into_owned();
            match client.set_runs_dir(&path_str) {
                Ok(settings) => {
                    let _ = tx.send(WorkerEvent::SettingsLoaded(settings));
                    if let Ok(hist) = client.get_run_history() {
                        let _ = tx.send(WorkerEvent::RunHistoryLoaded(hist));
                    }
                }
                Err(err) => {
                    let _ = tx.send(WorkerEvent::Error(err));
                }
            }
            ctx.request_repaint();
        });
    }

    fn spawn_set_execution_resources(
        &self,
        ctx: egui::Context,
        cores: Option<u32>,
        ram_gb: Option<f32>,
    ) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            match client.set_execution_resources(cores, ram_gb) {
                Ok(settings) => {
                    let _ = tx.send(WorkerEvent::SettingsLoaded(settings));
                }
                Err(err) => {
                    let _ = tx.send(WorkerEvent::Error(err));
                }
            }
            ctx.request_repaint();
        });
    }

    fn apply_global_cores_to_snarl(&mut self) -> usize {
        let Some(target) = self.default_cpu_cores else {
            return 0;
        };
        let max_cores = self
            .hardware
            .as_ref()
            .map(|h| h.cpu_cores.max(1))
            .unwrap_or(16);
        let clamped = target.clamp(1, max_cores);
        let mut updated = 0usize;
        for (_, info) in self.snarl.nodes_ids_data_mut() {
            let node = &mut info.value;
            if node.mode == "local"
                && node
                    .tool
                    .manifest
                    .backends
                    .local
                    .as_ref()
                    .map(|b| b.requirements.cpu_cores.supports_multithreading)
                    .unwrap_or(false)
            {
                node.cpu_cores = clamped;
                updated += 1;
            }
        }
        updated
    }

    fn spawn_save_output_copy(
        &self,
        ctx: egui::Context,
        run_id: String,
        rel_path: String,
        filename: String,
    ) {
        let client = self.client.clone();
        let tx = self.tx.clone();
        let init_dir = dialogs::user_pipelines_dir();
        thread::spawn(move || {
            let Some(dest) = dialogs::pick_save_output_file(init_dir.as_deref(), &filename) else {
                return;
            };
            let evt = match client.get_run_file(&run_id, &rel_path, 0).and_then(|prev| {
                std::fs::write(&dest, prev.content)
                    .map_err(|e| format!("Could not write {}: {e}", dest.display()))
            }) {
                Ok(()) => WorkerEvent::OutputFileSaved(dest),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_save_text_file(&self, ctx: egui::Context, filename: String, content: String) {
        let tx = self.tx.clone();
        let init_dir = self
            .selected_run_id
            .as_deref()
            .and_then(|rid| self.run_history.iter().find(|r| r.run_id == rid))
            .map(|r| PathBuf::from(&r.run_dir))
            .or_else(dialogs::user_pipelines_dir);
        thread::spawn(move || {
            let Some(dest) = dialogs::pick_save_output_file(init_dir.as_deref(), &filename) else {
                return;
            };
            let evt = match std::fs::write(&dest, content)
                .map_err(|e| format!("Could not write {}: {e}", dest.display()))
            {
                Ok(()) => WorkerEvent::OutputFileSaved(dest),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn apply_run_history(&mut self, ctx: &egui::Context, list: Vec<RunHistoryEntry>) {
        self.run_history = list;
        let active_entry = self
            .selected_run_id
            .as_deref()
            .and_then(|rid| self.run_history.iter().find(|r| r.run_id == rid))
            .or_else(|| self.run_history.first())
            .cloned();

        if let Some(entry) = active_entry {
            let same_run = self.selected_run_id.as_deref() == Some(entry.run_id.as_str());
            let file_exists = same_run
                && self
                    .selected_file_rel
                    .as_deref()
                    .map(|rel| entry.files.iter().any(|f| f.rel_path == rel))
                    .unwrap_or(false);
            if !file_exists {
                self.selected_run_id = Some(entry.run_id.clone());
                self.expanded_runs.insert(entry.run_id.clone());
                self.file_preview = None;
                self.structure_preview = None;
                self.alignment_preview = None;
                self.viewer_error = None;
                if let Some(first_file) = entry.files.first() {
                    for f in &entry.files {
                        self.expanded_result_nodes
                            .insert((entry.run_id.clone(), f.node_id.clone()));
                    }
                    self.spawn_load_preview(
                        ctx.clone(),
                        entry.run_id,
                        first_file.rel_path.clone(),
                    );
                } else {
                    self.preview_request_id = self.preview_request_id.wrapping_add(1);
                    self.selected_file_rel = None;
                }
            }
        } else {
            self.preview_request_id = self.preview_request_id.wrapping_add(1);
            self.selected_run_id = None;
            self.selected_file_rel = None;
            self.file_preview = None;
            self.structure_preview = None;
            self.alignment_preview = None;
            self.viewer_error = None;
        }
    }

    fn create_new_pipeline(&mut self) {
        self.snarl = Snarl::new();
        self.snarl_epoch += 1;
        self.next_node_counter = 1;
        self.active_pipeline_idx = None;
        self.active_file_path = None;
        self.confirm_delete_pipeline = false;
        self.pipeline_meta = PresetMetadata {
            name: "New Pipeline".to_string(),
            description: "Created in LocalBiolab desktop workbench".to_string(),
            author: None,
        };
        self.selected_node = None;
        self.last_compiled_sig.clear();
        self.compiled_script.clear();
        self.run_result = None;
        self.run_status = None;
        self.active_tab = AppTab::Workbench;
        self.reset_undo_history();
        self.banner = Some((
            false,
            "Started a new blank pipeline. Add tools from the left panel or right-click the canvas."
                .to_string(),
        ));
    }

    fn load_pipeline_index(&mut self, idx: usize) {
        if let Some(entry) = self.pipelines.get(idx).cloned() {
            self.active_pipeline_idx = Some(idx);
            self.active_file_path = entry.source_path;
            self.confirm_delete_pipeline = false;
            self.pipeline_meta = entry.preset.metadata.clone();
            let (snarl, waypoints) = load_preset_into_snarl_with_waypoints(
                &entry.preset,
                &self.tools,
                self.hardware.as_ref(),
                self.default_cpu_cores,
            );
            self.snarl = snarl;
            self.wire_waypoints = waypoints;
            self.canvas_groups = entry.preset.groups;
            self.snarl_epoch += 1;
            self.next_node_counter = max_node_id_suffix(&self.snarl) + 1;
            self.selected_node = None;
            self.last_compiled_sig.clear();
            self.run_result = None;
            self.run_status = None;
            self.active_tab = AppTab::Workbench;
            self.reset_undo_history();
        }
    }

    fn reset_undo_history(&mut self) {
        self.undo_stack.clear();
        self.redo_stack.clear();
        let snap = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let sig = serde_json::to_string(&snap).unwrap_or_default();
        self.last_undo_snapshot = Some((sig, snap));
    }

    fn record_undo_checkpoint(&mut self, ctx: &egui::Context) {
        if self.active_tab != AppTab::Workbench {
            return;
        }
        if ctx.input(|i| i.pointer.any_down()) {
            return;
        }
        if self.is_running && !self.is_paused() {
            return;
        }
        let cur = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let sig = serde_json::to_string(&cur).unwrap_or_default();
        match &self.last_undo_snapshot {
            Some((prev_sig, prev_preset)) if prev_sig == &sig => {
                let _ = prev_preset;
            }
            Some((_, prev_preset)) => {
                self.undo_stack.push(prev_preset.clone());
                if self.undo_stack.len() > 40 {
                    let excess = self.undo_stack.len() - 40;
                    self.undo_stack.drain(0..excess);
                }
                self.redo_stack.clear();
                self.last_undo_snapshot = Some((sig, cur));
            }
            None => {
                self.last_undo_snapshot = Some((sig, cur));
            }
        }
    }

    fn apply_snapshot_preserving_run_states(&mut self, snap: Preset) {
        let prev_states: BTreeMap<String, Option<String>> = self
            .snarl
            .node_ids()
            .map(|(_, node)| (node.id.clone(), node.run_status.clone()))
            .collect();
        self.pipeline_meta = snap.metadata.clone();
        let (snarl, waypoints) = load_preset_into_snarl_with_waypoints(
            &snap,
            &self.tools,
            self.hardware.as_ref(),
            self.default_cpu_cores,
        );
        self.snarl = snarl;
        self.wire_waypoints = waypoints;
        self.canvas_groups = snap.groups;
        if self.is_running {
            let nids: Vec<NodeId> = self.snarl.node_ids().map(|(nid, _)| nid).collect();
            for nid in nids {
                if let Some(st) = prev_states.get(&self.snarl[nid].id).cloned() {
                    self.snarl[nid].run_status = st;
                }
            }
        }
        self.snarl_epoch += 1;
        self.next_node_counter = self
            .next_node_counter
            .max(max_node_id_suffix(&self.snarl) + 1);
        self.selected_node = None;
        let actual = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let sig = serde_json::to_string(&actual).unwrap_or_default();
        self.last_undo_snapshot = Some((sig, actual));
    }

    fn undo_graph(&mut self) {
        if self.is_running && !self.is_paused() {
            return;
        }
        let Some(prev) = self.undo_stack.pop() else {
            return;
        };
        let cur = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        self.redo_stack.push(cur);
        self.apply_snapshot_preserving_run_states(prev);
    }

    fn redo_graph(&mut self) {
        if self.is_running && !self.is_paused() {
            return;
        }
        let Some(next) = self.redo_stack.pop() else {
            return;
        };
        let cur = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        self.undo_stack.push(cur);
        self.apply_snapshot_preserving_run_states(next);
    }

    fn duplicate_selected_node(&mut self) {
        let Some(sel) = self.selected_node else {
            return;
        };
        if let Some(new_nid) = duplicate_node(&mut self.snarl, sel, &mut self.next_node_counter) {
            self.selected_node = Some(new_nid);
        }
    }

    fn delete_selected_node(&mut self) {
        let Some(sel) = self.selected_node else {
            return;
        };
        if let Some(node) = self.snarl.get_node(sel) {
            if matches!(
                node.run_status.as_deref(),
                Some("done") | Some("running")
            ) {
                self.banner = Some((
                    true,
                    "Completed or running steps cannot be removed while paused.".to_string(),
                ));
                return;
            }
            self.snarl.remove_node(sel);
            self.selected_node = None;
        }
    }

    fn upsert_pc_pipeline(&mut self, path: PathBuf, preset: Preset) -> usize {
        let label = preset.metadata.name.clone();
        if let Some(pos) = self
            .pipelines
            .iter()
            .position(|p| p.source_path.as_ref() == Some(&path))
        {
            self.pipelines[pos] = LoadedPipeline {
                label,
                preset,
                source_path: Some(path),
            };
            pos
        } else {
            self.pipelines.push(LoadedPipeline {
                label,
                preset,
                source_path: Some(path),
            });
            self.pipelines.len() - 1
        }
    }

    fn add_tool_to_canvas(&mut self, tool: &ToolSummary) {
        self.add_tool_to_canvas_at(tool, None);
    }

    fn add_tool_to_canvas_at(&mut self, tool: &ToolSummary, graph_pos: Option<egui::Pos2>) {
        let id = next_unique_node_id(&self.snarl, &tool.manifest.id, &mut self.next_node_counter);
        let pos = graph_pos.unwrap_or_else(|| {
            let count = self.snarl.node_ids().count() as f32;
            egui::pos2(
                (100.0 + (count % 4.0) * 245.0) * CRISP_SCALE,
                (120.0 + count * 30.0) * CRISP_SCALE,
            )
        });
        let mode = tool.active_mode.clone();
        let cpu_cores = recommended_cores(
            tool,
            &mode,
            self.hardware.as_ref(),
            self.default_cpu_cores,
        );
        let nid = self.snarl.insert_node(
            pos,
            BioNode {
                id,
                tool: tool.clone(),
                mode,
                cpu_cores,
                pause_after: false,
                parameters: blank_new_node_parameters(tool),
                extra_args: String::new(),
                static_inputs: Default::default(),
                run_status: None,
            },
        );
        self.selected_node = Some(nid);
    }

    fn handle_palette_tool_drag_and_drop(
        &mut self,
        ctx: &egui::Context,
        canvas_rect: egui::Rect,
        pal: Palette,
    ) {
        let Some(tool) = self.dragging_palette_tool.clone() else {
            return;
        };

        let (primary_down, ptr_pos) =
            ctx.input(|i| (i.pointer.primary_down(), i.pointer.latest_pos()));

        if !primary_down {
            self.dragging_palette_tool = None;
            if self.active_tab == AppTab::Workbench {
                if let Some(drop_pos) = ptr_pos {
                    if canvas_rect.contains(drop_pos) {
                        let graph_pos = self.last_snarl_transform.inverse() * drop_pos
                            - vec2(NODE_CONTENT_WIDTH * 0.5 * CRISP_SCALE, 18.0 * CRISP_SCALE);
                        self.add_tool_to_canvas_at(&tool, Some(graph_pos));
                    }
                }
            }
            return;
        }

        ctx.set_cursor_icon(CursorIcon::Grabbing);

        let over_canvas = self.active_tab == AppTab::Workbench
            && ptr_pos.is_some_and(|p| canvas_rect.contains(p));
        if over_canvas {
            let overlay = egui::LayerId::new(egui::Order::Foreground, egui::Id::new("drop_zone_outline"));
            ctx.layer_painter(overlay).rect_stroke(
                canvas_rect.shrink(3.0),
                CornerRadius::same(8),
                Stroke::new(2.0_f32, pal.accent),
                egui::StrokeKind::Inside,
            );
        }

        if let Some(pos) = ptr_pos {
            let ghost_w = 196.0;
            let ghost_h = 54.0;
            let ghost_rect = egui::Rect::from_center_size(pos, vec2(ghost_w, ghost_h));
            egui::Area::new(egui::Id::new("palette_drag_ghost"))
                .order(egui::Order::Tooltip)
                .interactable(false)
                .fixed_pos(ghost_rect.min)
                .show(ctx, |ui| {
                    egui::Frame::new()
                        .fill(pal.bg_surface.gamma_multiply(0.92))
                        .stroke(Stroke::new(
                            1.5_f32,
                            if over_canvas { pal.accent } else { pal.node_border },
                        ))
                        .corner_radius(CornerRadius::same(10))
                        .inner_margin(Margin::symmetric(10, 8))
                        .show(ui, |ui| {
                            ui.set_min_width(ghost_w - 20.0);
                            ui.label(
                                RichText::new(&tool.manifest.name)
                                    .font(semibold_font(12.5))
                                    .color(pal.ink),
                            );
                            let (badge_col, mode_lbl) = if tool.active_mode == "online" {
                                (pal.online_ink, "Online")
                            } else {
                                (pal.accent_ink, "Local")
                            };
                            ui.label(
                                RichText::new(if over_canvas {
                                    format!("{mode_lbl} · Release to drop")
                                } else {
                                    mode_lbl.to_string()
                                })
                                .size(11.0)
                                .color(badge_col),
                            );
                        });
                });
        }
        ctx.request_repaint();
    }

    fn sync_tools_into_snarl(&mut self, next_tools: Vec<ToolSummary>) {
        self.tools = next_tools;
        for (_, node_info) in self.snarl.nodes_ids_data_mut() {
            let node = &mut node_info.value;
            if let Some(updated) = self
                .tools
                .iter()
                .find(|t| t.manifest.id == node.tool.manifest.id)
            {
                node.tool = updated.clone();
            }
        }
    }

    fn poll_events(&mut self, ctx: &egui::Context) {
        while let Ok(evt) = self.rx.try_recv() {
            match evt {
                WorkerEvent::Loaded {
                    hardware,
                    tools,
                    pipelines,
                    settings,
                    history,
                } => {
                    self.hardware = Some(hardware);
                    self.tools = tools;
                    self.pipelines = pipelines;
                    let fallback_cores = self
                        .hardware
                        .as_ref()
                        .map(|h| (h.cpu_cores.max(1) / 2).max(1))
                        .unwrap_or(4);
                    if let Some(s) = settings {
                        self.runs_dir = s.runs_dir.clone();
                        self.default_runs_dir = s.default_runs_dir;
                        self.runs_dir_input = s.runs_dir;
                        self.default_cpu_cores = s.default_cpu_cores;
                        self.default_cpu_cores_draft = s.default_cpu_cores.unwrap_or(fallback_cores);
                        self.default_ram_gb = s.default_ram_gb;
                        let fallback_ram = self
                            .hardware
                            .as_ref()
                            .map(|h| {
                                let max_r = (h.ram_gb as f32).max(1.0);
                                (max_r * 0.75).max(1.0).min(max_r)
                            })
                            .unwrap_or(8.0);
                        self.default_ram_gb_draft = s.default_ram_gb.unwrap_or(fallback_ram);
                    } else {
                        self.default_cpu_cores_draft = fallback_cores;
                        if let Some(h) = &self.hardware {
                            let max_r = (h.ram_gb as f32).max(1.0);
                            self.default_ram_gb_draft = (max_r * 0.75).max(1.0).min(max_r);
                        }
                    }
                    self.apply_run_history(ctx, history);
                    if self.snarl.node_ids().next().is_none() && !self.pipelines.is_empty() {
                        self.load_pipeline_index(0);
                    } else {
                        self.sync_tools_into_snarl(self.tools.clone());
                    }
                    self.banner = None;
                    self.initial_loaded = true;
                    self.startup_error = None;
                    self.swapchain_flush_frames = self.swapchain_flush_frames.max(2);
                    if self
                        .hardware
                        .as_ref()
                        .map(|h| h.gpu_name.is_none())
                        .unwrap_or(false)
                    {
                        let client_hw = self.client.clone();
                        let tx_hw = self.tx.clone();
                        let ctx_hw = ctx.clone();
                        thread::spawn(move || {
                            thread::sleep(Duration::from_millis(1800));
                            if let Ok(hw) = client_hw.get_hardware() {
                                if hw.gpu_name.is_some() {
                                    let _ = tx_hw.send(WorkerEvent::HardwareRefreshed(hw));
                                    ctx_hw.request_repaint();
                                }
                            }
                        });
                    }
                    self.spawn_refresh_history(ctx.clone());
                    self.spawn_update_check(ctx.clone());
                }
                WorkerEvent::HardwareRefreshed(hw) => {
                    self.hardware = Some(hw);
                }
                WorkerEvent::ToolEnvChanged {
                    tool_id,
                    installed,
                    tools,
                } => {
                    self.busy_tool_id = None;
                    self.sync_tools_into_snarl(tools);
                    let msg = if installed {
                        format!("Installed isolated environment for {tool_id}.")
                    } else {
                        format!("Removed isolated environment for {tool_id}.")
                    };
                    self.banner = Some((false, msg));
                    self.drain_install_queue(ctx);
                }
                WorkerEvent::BulkInstallProgress {
                    done,
                    total,
                    current_tool,
                    tools,
                } => {
                    self.bulk_install_progress = Some((done, total, current_tool));
                    if let Some(next_tools) = tools {
                        for t in &next_tools {
                            if t.installed {
                                self.bulk_install_selected.remove(&t.manifest.id);
                            }
                        }
                        self.sync_tools_into_snarl(next_tools);
                    }
                }
                WorkerEvent::BulkInstallFinished {
                    installed_count,
                    failed,
                    tools,
                } => {
                    self.bulk_install_progress = None;
                    for t in &tools {
                        if t.installed {
                            self.bulk_install_selected.remove(&t.manifest.id);
                        }
                    }
                    self.sync_tools_into_snarl(tools);
                    if failed.is_empty() {
                        self.banner = Some((
                            false,
                            format!("Bulk install finished: {installed_count} tool(s) ready."),
                        ));
                    } else {
                        self.banner = Some((
                            true,
                            format!(
                                "Installed {installed_count} tool(s); failed: {}",
                                failed.join(", ")
                            ),
                        ));
                    }
                    self.drain_install_queue(ctx);
                }
                WorkerEvent::ModeSaved(tools) => self.sync_tools_into_snarl(tools),
                WorkerEvent::Validated(order) => {
                    self.banner = Some((false, format!("Pipeline valid: {}", order.join(" -> "))));
                }
                WorkerEvent::Compiled(script) => {
                    self.compiled_script = script;
                }
                WorkerEvent::RunProgress(status) => {
                    let was_paused = self
                        .run_status
                        .as_ref()
                        .map(|s| s.state == "paused")
                        .unwrap_or(false);
                    for (_, node_info) in self.snarl.nodes_ids_data_mut() {
                        let node = &mut node_info.value;
                        if let Some(st) = status.node_states.get(&node.id) {
                            node.run_status = Some(match st.as_str() {
                                "queued" => "Queued".to_string(),
                                "running" => "Running...".to_string(),
                                "done" => if status.dry_run { "dry-run ok" } else { "Done" }.to_string(),
                                "failed" => "Failed".to_string(),
                                "cancelled" => "Cancelled".to_string(),
                                other => other.to_string(),
                            });
                        }
                    }
                    let now_paused = status.state == "paused";
                    if now_paused && !was_paused {
                        if let Some(rid) = status.run_id.clone() {
                            self.selected_run_id = Some(rid);
                        }
                        self.spawn_refresh_history(ctx.clone());
                        self.banner = Some((
                            false,
                            "Pipeline paused. Inspect intermediate outputs in Results, edit queued downstream nodes if needed, then click Resume.".to_string(),
                        ));
                    }
                    if self.stop_requested
                        && self.is_running
                        && matches!(status.state.as_str(), "running" | "paused")
                        && self.stop_sent_job_id.as_deref() != Some(status.job_id.as_str())
                    {
                        self.spawn_cancel_job(status.job_id.clone(), ctx.clone());
                    }
                    self.run_status = Some(status);
                }
                WorkerEvent::RunFinished(manifest) => {
                    self.is_running = false;
                    self.stop_requested = false;
                    self.stop_sent_job_id = None;
                    let step_count = manifest.execution_order.len();
                    let dry = manifest.dry_run;
                    for (_, node_info) in self.snarl.nodes_ids_data_mut() {
                        node_info.value.run_status =
                            Some(if dry { "dry-run ok" } else { "done" }.to_string());
                    }
                    self.run_result = Some(manifest);
                    self.show_bottom_panel = true;
                    self.bottom_tab = BottomTab::Output;
                    self.active_tab = AppTab::Workbench;
                    self.selected_run_id = None;
                    self.spawn_refresh_history(ctx.clone());
                    self.banner = Some((
                        false,
                        if dry {
                            format!("Dry run verified {step_count} steps.")
                        } else {
                            format!("Pipeline completed ({step_count} steps). View outputs in the Results tab.")
                        },
                    ));
                }
                WorkerEvent::RunCancelled(opt_manifest) => {
                    self.is_running = false;
                    self.stop_requested = false;
                    self.stop_sent_job_id = None;
                    for (_, node_info) in self.snarl.nodes_ids_data_mut() {
                        let node = &mut node_info.value;
                        if matches!(node.run_status.as_deref(), Some("Queued") | Some("Running...")) {
                            node.run_status = Some("Cancelled".to_string());
                        }
                    }
                    if let Some(manifest) = opt_manifest {
                        self.run_result = Some(manifest);
                    }
                    self.show_bottom_panel = true;
                    self.bottom_tab = BottomTab::Output;
                    self.spawn_refresh_history(ctx.clone());
                    self.banner = Some((
                        true,
                        "Pipeline stopped. Any completed steps remain available in the Results tab."
                            .to_string(),
                    ));
                }
                WorkerEvent::SettingsLoaded(settings) => {
                    let dir_changed = self.runs_dir != settings.runs_dir;
                    let cores_changed = self.default_cpu_cores != settings.default_cpu_cores;
                    let ram_changed = self.default_ram_gb != settings.default_ram_gb;
                    self.runs_dir = settings.runs_dir.clone();
                    self.default_runs_dir = settings.default_runs_dir;
                    self.runs_dir_input = settings.runs_dir;
                    self.default_cpu_cores = settings.default_cpu_cores;
                    if let Some(c) = settings.default_cpu_cores {
                        self.default_cpu_cores_draft = c;
                    }
                    self.default_ram_gb = settings.default_ram_gb;
                    if let Some(r) = settings.default_ram_gb {
                        self.default_ram_gb_draft = r;
                    }
                    if dir_changed {
                        self.banner = Some((false, format!("Output folder set to {}", self.runs_dir)));
                    } else if cores_changed || ram_changed {
                        let cores_txt = match self.default_cpu_cores {
                            Some(c) => format!("{c} CPU cores"),
                            None => "Auto cores".to_string(),
                        };
                        let ram_txt = match self.default_ram_gb {
                            Some(r) => format!("{r:.1} GB RAM"),
                            None => "Auto RAM".to_string(),
                        };
                        self.banner = Some((
                            false,
                            format!("Execution resources updated: {cores_txt}, {ram_txt}"),
                        ));
                    }
                }
                WorkerEvent::RunHistoryLoaded(list) => {
                    self.apply_run_history(ctx, list);
                }
                WorkerEvent::FilePreviewLoaded {
                    request_id,
                    preview,
                    structure,
                    alignment,
                    image_rgba,
                    conservation,
                    companion_plot_script,
                    companion_svg_rel,
                    viewer_error,
                } => {
                    if request_id != self.preview_request_id {
                        continue;
                    }
                    self.loading_preview = false;
                    self.image_preview = image_rgba.map(|(w, h, pixels)| {
                        let color_img = egui::ColorImage::from_rgba_unmultiplied([w, h], &pixels);
                        let tex = ctx.load_texture(
                            format!("run_img_{}_{}", preview.run_id, preview.rel_path),
                            color_img,
                            egui::TextureOptions::LINEAR,
                        );
                        (w, h, tex)
                    });
                    self.conservation_preview = conservation;
                    self.companion_plot_script = companion_plot_script;
                    self.companion_svg_rel = companion_svg_rel;
                    self.image_zoom = 0.0;
                    self.alignment_view.layout_mode = viewers::SequenceLayoutMode::Auto;
                    self.alignment_view.search_query.clear();
                    self.table_view.reset_for_file(&preview.rel_path);
                    self.file_preview = Some(preview);
                    if structure.is_some() {
                        self.structure_view.reset_camera();
                    }
                    self.structure_preview = structure;
                    self.alignment_preview = alignment;
                    self.viewer_error = viewer_error;
                    self.result_view_mode = ResultViewMode::Formatted;
                }
                WorkerEvent::OutputFileSaved(path) => {
                    self.banner = Some((false, format!("Saved copy to {}", path.display())));
                }
                WorkerEvent::NodeFilePicked {
                    node_id,
                    field_name,
                    is_static_input,
                    normalized_path,
                    detected_port_type,
                } => {
                    if let Some(node) = self.snarl.get_node_mut(node_id) {
                        if is_static_input {
                            if normalized_path.trim().is_empty() {
                                node.static_inputs.remove(&field_name);
                            } else {
                                node.static_inputs.insert(field_name, normalized_path);
                            }
                        } else {
                            node.parameters
                                .insert(field_name, Value::String(normalized_path));
                            apply_inferred_port_type(
                                &node.tool.manifest,
                                &mut node.parameters,
                                detected_port_type.as_deref(),
                            );
                        }
                    }
                }
                WorkerEvent::PipelineOpened { path, preset } => {
                    let idx = self.upsert_pc_pipeline(path.clone(), preset);
                    self.load_pipeline_index(idx);
                    self.confirm_delete_pipeline = false;
                    self.banner = Some((false, format!("Opened {}", path.display())));
                }
                WorkerEvent::PipelineSaved { path, preset } => {
                    let idx = self.upsert_pc_pipeline(path.clone(), preset);
                    self.active_pipeline_idx = Some(idx);
                    self.active_file_path = Some(path.clone());
                    self.confirm_delete_pipeline = false;
                    self.banner = Some((false, format!("Saved {}", path.display())));
                }
                WorkerEvent::ScriptExported(path) => {
                    self.banner = Some((false, format!("Exported script to {}", path.display())));
                }
                WorkerEvent::UpdateChecked(upd) => {
                    if upd.update_available {
                        self.available_update = Some(upd);
                    }
                }
                WorkerEvent::Error(err) => {
                    if !self.initial_loaded {
                        self.startup_error = Some(err.clone());
                    }
                    let was_tool_busy = self.busy_tool_id.take().is_some();
                    if !self.is_paused() {
                        self.is_running = false;
                        self.stop_requested = false;
                        self.stop_sent_job_id = None;
                    }
                    self.loading_preview = false;
                    if was_tool_busy && self.bulk_install_progress.is_none() && !self.install_queue.is_empty() {
                        self.drain_install_queue(ctx);
                        if let Some(ref next_tid) = self.busy_tool_id {
                            self.banner = Some((
                                true,
                                format!("{err} (continuing with queued {next_tid}...)"),
                            ));
                        } else {
                            self.banner = Some((true, err));
                        }
                    } else {
                        self.banner = Some((true, err));
                    }
                }
            }
        }
    }

    fn set_theme(&mut self, ctx: &egui::Context, next: ThemeMode) {
        if self.theme != next {
            self.theme = next;
            next.save();
            let pal = Palette::for_mode(next);
            configure_visuals(ctx, pal);
            self.snarl_style = build_snarl_style(pal);
        }
    }

    fn draw_startup_screen(&mut self, ctx: &egui::Context, pal: Palette) {
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(pal.bg_canvas))
            .show(ctx, |ui| {
                let rect = ui.max_rect();
                let box_width = (rect.width() - 48.0).clamp(240.0, 520.0);
                let box_rect = egui::Rect::from_center_size(rect.center(), vec2(box_width, 180.0));
                ui.scope_builder(egui::UiBuilder::new().max_rect(box_rect), |ui| {
                    ui.vertical_centered(|ui| {
                        ui.label(
                            RichText::new("LocalBiolab")
                                .family(FontFamily::Name("semibold".into()))
                                .size(24.0)
                                .color(pal.ink),
                        );
                        ui.add_space(12.0);
                        if let Some(err) = self.startup_error.clone() {
                            ui.label(RichText::new(err).size(13.0).color(pal.error));
                            ui.add_space(12.0);
                            if ui.button("Retry").clicked() {
                                self.startup_error = None;
                                self.spawn_initial_load(ctx.clone());
                            }
                        } else {
                            let status_text = "Starting LocalBiolab engine...";
                            let font_id = egui::FontId::proportional(13.5);
                            let galley = ui.painter().layout_no_wrap(
                                status_text.to_string(),
                                font_id,
                                pal.ink_secondary,
                            );
                            let row_w = 18.0 + 8.0 + galley.size().x;
                            ui.horizontal(|ui| {
                                let pad = ((ui.available_width() - row_w) * 0.5).max(0.0);
                                ui.add_space(pad);
                                ui.add(egui::Spinner::new().size(16.0).color(pal.accent));
                                ui.add_space(6.0);
                                ui.label(
                                    RichText::new(status_text)
                                        .size(13.5)
                                        .color(pal.ink_secondary),
                                );
                            });
                            ctx.request_repaint_after(Duration::from_millis(50));
                        }
                    });
                });
            });
    }

    fn draw_topbar(&mut self, ctx: &egui::Context, pal: Palette) {
        egui::TopBottomPanel::top("topbar")
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_shell)
                    .inner_margin(Margin::symmetric(14, 7))
                    .stroke(Stroke::new(1.0_f32, pal.border)),
            )
            .show(ctx, |ui| {
                const TOPBAR_ROW_H: f32 = 30.0;
                const TOPBAR_CTRL_H: f32 = 28.0;
                let row_w = if ui.available_width().is_finite() {
                    ui.available_width().max(240.0)
                } else {
                    1100.0
                };
                let single_row = row_w >= 1120.0;
                let right_cluster_w = if self.is_running {
                    if self.is_paused() {
                        420.0_f32
                    } else {
                        360.0_f32
                    }
                } else {
                    455.0_f32
                };

                ui.allocate_ui_with_layout(
                    vec2(row_w, TOPBAR_ROW_H),
                    egui::Layout::left_to_right(egui::Align::Center),
                    |ui| {
                        ui.style_mut().spacing.interact_size.y = TOPBAR_CTRL_H;
                        ui.spacing_mut().button_padding = vec2(10.0, 4.0);
                        icons::draw_brand_mark(ui, 18.0, pal.accent);
                        ui.label(
                            RichText::new("LocalBiolab")
                                .font(semibold_font(15.0))
                                .color(pal.ink),
                        );
                        ui.add_space(6.0);

                        egui::Frame::new()
                            .fill(pal.bg_input)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(6)
                            .inner_margin(Margin::symmetric(3, 2))
                            .show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    ui.spacing_mut().item_spacing.x = 2.0;
                                    ui.spacing_mut().button_padding = vec2(9.0, 2.0);
                                    ui.style_mut().spacing.interact_size.y = TOPBAR_CTRL_H - 4.0;
                                    for (tab, label) in [
                                        (AppTab::Workbench, "Workbench"),
                                        (AppTab::Results, "Results"),
                                        (AppTab::Settings, "Settings"),
                                    ] {
                                        let active = self.active_tab == tab;
                                        let btn = egui::Button::new(
                                            RichText::new(label).size(13.0).color(if active {
                                                pal.ink
                                            } else {
                                                pal.ink_secondary
                                            }),
                                        )
                                        .fill(if active {
                                            pal.bg_surface
                                        } else {
                                            Color32::TRANSPARENT
                                        })
                                        .stroke(if active {
                                            Stroke::new(1.0_f32, pal.border)
                                        } else {
                                            Stroke::NONE
                                        })
                                        .corner_radius(4)
                                        .min_size(vec2(0.0, TOPBAR_CTRL_H - 4.0));
                                        if ui.add(btn).clicked() {
                                            self.active_tab = tab;
                                            if tab != AppTab::Settings {
                                                self.confirm_delete_pipeline = false;
                                            }
                                            if tab == AppTab::Results {
                                                self.spawn_refresh_history(ctx.clone());
                                            }
                                        }
                                    }
                                });
                            });
                        ui.add_space(6.0);

                        let current_label = if self.active_pipeline_idx.is_none()
                            && self.pipeline_meta.name.is_empty()
                        {
                            "New Pipeline"
                        } else {
                            self.pipeline_meta.name.as_str()
                        };

                        let selected_display = if current_label.chars().count() > 35 {
                            let prefix: String = current_label.chars().take(32).collect();
                            format!("{}...", prefix.trim_end())
                        } else {
                            current_label.to_string()
                        };

                        let mut next_action: Option<i64> = None;
                        egui::ComboBox::from_id_salt(("pipeline_selector", self.pipelines.len()))
                            .width(275.0)
                            .truncate()
                            .selected_text(selected_display)
                            .show_ui(ui, |ui| {
                                if ui.button("+ Create new pipeline").clicked() {
                                    next_action = Some(-1);
                                    ui.close();
                                }
                                if ui.button("Open pipeline from PC...").clicked() {
                                    next_action = Some(-2);
                                    ui.close();
                                }
                                if !self.pipelines.is_empty() {
                                    ui.separator();
                                }
                                for (idx, entry) in self.pipelines.iter().enumerate() {
                                    let selected = self.active_pipeline_idx == Some(idx);
                                    if ui.selectable_label(selected, &entry.label).clicked() {
                                        next_action = Some(idx as i64);
                                        ui.close();
                                    }
                                }
                            });

                        match next_action {
                            Some(-1) => self.create_new_pipeline(),
                            Some(-2) => self.spawn_open_pipeline_dialog(ctx.clone()),
                            Some(idx) if idx >= 0 => self.load_pipeline_index(idx as usize),
                            _ => {}
                        }

                        if let Some(hw) = &self.hardware {
                            let ram_kind = if hw.is_wsl2 { "WSL2 RAM" } else { "RAM" };
                            let compact = if hw.gpu_name.is_some() {
                                format!(
                                    "{}c | {:.1} GB {} | {:.1} GB GPU",
                                    hw.cpu_cores, hw.ram_gb, ram_kind, hw.gpu_vram_gb
                                )
                            } else {
                                format!("{}c | {:.1} GB {}", hw.cpu_cores, hw.ram_gb, ram_kind)
                            };
                            let est_hw_w = (compact.chars().count() as f32) * 7.4 + 24.0;
                            let reserve_w = if single_row { right_cluster_w } else { 8.0 };
                            if ui.available_width() > reserve_w + est_hw_w {
                                ui.add_space(4.0);
                                let mut tip = format!(
                                    "OS: {}\nCPU cores: {}\nRAM: {:.1} GB {}",
                                    hw.os_name, hw.cpu_cores, hw.ram_gb, ram_kind
                                );
                                if let Some(gpu) = &hw.gpu_name {
                                    tip.push_str(&format!(
                                        "\nGPU: {} ({:.1} GB VRAM)",
                                        gpu, hw.gpu_vram_gb
                                    ));
                                }
                                if let Some(note) = &hw.ram_note {
                                    tip.push_str(&format!("\n\n{note}"));
                                }
                                ui.label(RichText::new(compact).size(12.0).color(pal.ink_secondary))
                                    .on_hover_text(tip);
                            }
                        }

                        if single_row {
                            self.draw_topbar_actions(ui, ctx, pal);
                        }
                    },
                );

                if !single_row {
                    ui.add_space(4.0);
                    ui.allocate_ui_with_layout(
                        vec2(row_w, TOPBAR_ROW_H),
                        egui::Layout::left_to_right(egui::Align::Center),
                        |ui| {
                            ui.style_mut().spacing.interact_size.y = TOPBAR_CTRL_H;
                            ui.spacing_mut().button_padding = vec2(10.0, 4.0);
                            self.draw_topbar_actions(ui, ctx, pal);
                        },
                    );
                }
            });
    }

    fn draw_topbar_actions(&mut self, ui: &mut egui::Ui, ctx: &egui::Context, pal: Palette) {
        const TOPBAR_CTRL_H: f32 = 28.0;
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.style_mut().spacing.interact_size.y = TOPBAR_CTRL_H;
            ui.spacing_mut().button_padding = vec2(10.0, 4.0);
            let script_btn = egui::Button::new("Script & output")
                .selected(self.show_bottom_panel)
                .min_size(vec2(0.0, TOPBAR_CTRL_H));
            if ui.add(script_btn).clicked() {
                self.show_bottom_panel = !self.show_bottom_panel;
                self.active_tab = AppTab::Workbench;
            }

            if self.is_running {
                let is_paused = self.is_paused();
                let pause_pending = self
                    .run_status
                    .as_ref()
                    .map(|s| s.pause_requested)
                    .unwrap_or(false);

                let stop_lbl = if self.stop_requested { "Stopping..." } else { "Stop" };
                if is_paused {
                    if ui
                        .add_enabled(
                            !self.stop_requested,
                            egui::Button::new(RichText::new(stop_lbl).color(pal.error))
                                .min_size(vec2(0.0, TOPBAR_CTRL_H)),
                        )
                        .on_hover_text("Stop the active step immediately and cancel remaining queued steps")
                        .clicked()
                    {
                        self.trigger_cancel(ctx.clone());
                    }

                    if ui
                        .add(
                            egui::Button::new("Inspect Results")
                                .min_size(vec2(0.0, TOPBAR_CTRL_H)),
                        )
                        .on_hover_text("Open intermediate files generated up to this pause point")
                        .clicked()
                    {
                        if let Some(rid) = self
                            .run_status
                            .as_ref()
                            .and_then(|s| s.run_id.clone())
                        {
                            self.selected_run_id = Some(rid);
                        }
                        self.active_tab = AppTab::Results;
                        self.spawn_refresh_history(ctx.clone());
                    }

                    let resume_resp = egui::Frame::new()
                        .fill(pal.accent)
                        .corner_radius(6)
                        .inner_margin(Margin::symmetric(12, 0))
                        .show(ui, |ui| {
                            ui.set_height(TOPBAR_CTRL_H);
                            ui.spacing_mut().item_spacing.x = 5.0;
                            ui.label(
                                RichText::new("Resume")
                                    .font(semibold_font(13.5))
                                    .color(pal.accent_cta_ink),
                            );
                            icons::draw_play(ui, 11.0, pal.accent_cta_ink);
                        })
                        .response
                        .interact(egui::Sense::click())
                        .on_hover_text("Apply any edits to queued downstream nodes and continue");
                    if resume_resp.clicked() {
                        self.trigger_resume(ctx.clone());
                    }
                } else {
                    // Visual left-to-right order: [Status pill] [Pause | Stop] [Script & output]
                    egui::Frame::new()
                        .fill(pal.bg_surface)
                        .stroke(Stroke::new(1.0_f32, pal.border))
                        .corner_radius(6)
                        .inner_margin(Margin::symmetric(6, 0))
                        .show(ui, |ui| {
                            ui.set_height(TOPBAR_CTRL_H);
                            ui.spacing_mut().item_spacing.x = 6.0;
                            ui.style_mut().spacing.interact_size.y = 22.0;
                            if ui
                                .add_enabled(
                                    !self.stop_requested,
                                    egui::Button::new(
                                        RichText::new(stop_lbl).size(12.5).color(pal.error),
                                    )
                                    .fill(Color32::TRANSPARENT)
                                    .stroke(Stroke::NONE),
                                )
                                .on_hover_text("Stop the active step immediately and cancel remaining queued steps")
                                .clicked()
                            {
                                self.trigger_cancel(ctx.clone());
                            }

                            let (sep_rect, _) =
                                ui.allocate_exact_size(vec2(1.0, 14.0), egui::Sense::hover());
                            ui.painter().line_segment(
                                [sep_rect.center_top(), sep_rect.center_bottom()],
                                Stroke::new(1.0_f32, pal.border),
                            );

                            let pause_lbl = if pause_pending { "Pausing..." } else { "Pause" };
                            if ui
                                .add_enabled(
                                    !pause_pending,
                                    egui::Button::new(
                                        RichText::new(pause_lbl).size(12.5).color(pal.warn),
                                    )
                                    .fill(Color32::TRANSPARENT)
                                    .stroke(Stroke::NONE),
                                )
                                .on_hover_text("Finish the active step, then pause to inspect outputs or edit downstream nodes")
                                .clicked()
                            {
                                self.trigger_pause(ctx.clone());
                            }
                        });

                    let status_txt = match &self.run_status {
                        Some(st) if st.total_steps > 0 => format!(
                            "Running {}/{}",
                            st.current_step.max(1).min(st.total_steps),
                            st.total_steps
                        ),
                        _ => "Running...".to_string(),
                    };
                    egui::Frame::new()
                        .fill(pal.bg_input)
                        .stroke(Stroke::new(1.0_f32, pal.border))
                        .corner_radius(6)
                        .inner_margin(Margin::symmetric(8, 0))
                        .show(ui, |ui| {
                            ui.set_height(TOPBAR_CTRL_H);
                            ui.spacing_mut().item_spacing.x = 6.0;
                            ui.label(
                                RichText::new(status_txt)
                                    .size(12.0)
                                    .color(pal.ink_secondary),
                            );
                            let (dot_r, _) =
                                ui.allocate_exact_size(vec2(7.0, 7.0), egui::Sense::hover());
                            ui.painter().circle_filled(dot_r.center(), 3.0, pal.online_ink);
                        });
                }
            } else {
                let split_frame = egui::Frame::new()
                    .fill(pal.accent)
                    .corner_radius(6)
                    .inner_margin(Margin::same(0))
                    .show(ui, |ui| {
                        ui.set_height(TOPBAR_CTRL_H);
                        ui.spacing_mut().item_spacing.x = 0.0;
                        let mut res_tip =
                            "Allocate CPU cores & RAM for all multi-core local tools".to_string();
                        if self.default_cpu_cores.is_some() || self.default_ram_gb.is_some() {
                            let c_lbl = self
                                .default_cpu_cores
                                .map(|c| format!("{c} cores"))
                                .unwrap_or_else(|| "Auto cores".to_string());
                            let r_lbl = self
                                .default_ram_gb
                                .map(|r| format!("{r:.1} GB RAM"))
                                .unwrap_or_else(|| "Auto RAM".to_string());
                            res_tip = format!("Active budget: {c_lbl}, {r_lbl}\nClick to adjust");
                        }
                        let (arrow_rect, arrow_resp) =
                            ui.allocate_exact_size(vec2(22.0, TOPBAR_CTRL_H), egui::Sense::click());
                        if self.run_resources_open || arrow_resp.hovered() {
                            ui.painter().rect_filled(
                                arrow_rect.shrink(2.0),
                                CornerRadius::same(4),
                                Color32::from_rgba_unmultiplied(0, 0, 0, 32),
                            );
                        }
                        icons::draw_chevron_at(
                            ui.painter(),
                            arrow_rect,
                            true,
                            pal.accent_cta_ink,
                        );
                        let arrow_resp = arrow_resp.on_hover_text(res_tip);
                        if arrow_resp.hovered() {
                            ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
                        }
                        if arrow_resp.clicked() {
                            self.run_resources_open = !self.run_resources_open;
                        }

                        let (div_rect, _) =
                            ui.allocate_exact_size(vec2(1.0, 14.0), egui::Sense::hover());
                        ui.painter().line_segment(
                            [div_rect.center_top(), div_rect.center_bottom()],
                            Stroke::new(
                                1.0_f32,
                                Color32::from_rgba_unmultiplied(255, 255, 255, 70),
                            ),
                        );

                        let run_seg = egui::Frame::new()
                            .inner_margin(Margin::symmetric(9, 0))
                            .show(ui, |ui| {
                                ui.set_height(TOPBAR_CTRL_H);
                                ui.spacing_mut().item_spacing.x = 5.0;
                                ui.label(
                                    RichText::new("Run pipeline")
                                        .font(semibold_font(13.5))
                                        .color(pal.accent_cta_ink),
                                );
                                icons::draw_play(ui, 10.5, pal.accent_cta_ink);
                            })
                            .response
                            .interact(egui::Sense::click())
                            .on_hover_text(
                                "Execute the pipeline with the configured CPU cores & RAM budget",
                            );
                        if run_seg.hovered() {
                            ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
                            ui.painter().rect_filled(
                                run_seg.rect.shrink(2.0),
                                CornerRadius::same(4),
                                Color32::from_rgba_unmultiplied(255, 255, 255, 22),
                            );
                        }
                        if run_seg.clicked() {
                            self.run_resources_open = false;
                            self.trigger_run(ctx.clone(), false);
                        }
                    });
                self.run_split_rect = Some(split_frame.response.rect);

                if ui
                    .add(egui::Button::new("Dry run").min_size(vec2(0.0, TOPBAR_CTRL_H)))
                    .clicked()
                {
                    self.run_resources_open = false;
                    self.trigger_run(ctx.clone(), true);
                }

                if ui
                    .add(egui::Button::new("Validate").min_size(vec2(0.0, TOPBAR_CTRL_H)))
                    .clicked()
                {
                    self.run_resources_open = false;
                    let preset = snarl_to_preset(
                        &self.snarl,
                        self.pipeline_meta.clone(),
                        &self.wire_waypoints,
                        &self.canvas_groups,
                    );
                    let client = self.client.clone();
                    let tx = self.tx.clone();
                    let ctx_c = ctx.clone();
                    thread::spawn(move || {
                        let evt = match client.validate_preset(&preset) {
                            Ok(res) => WorkerEvent::Validated(res.execution_order),
                            Err(err) => WorkerEvent::Error(err),
                        };
                        let _ = tx.send(evt);
                        ctx_c.request_repaint();
                    });
                }
            }
        });
    }

    fn is_paused(&self) -> bool {
        self.is_running
            && self
                .run_status
                .as_ref()
                .map(|s| s.state == "paused")
                .unwrap_or(false)
    }

    fn trigger_pause(&mut self, ctx: egui::Context) {
        let Some(job_id) = self.run_status.as_ref().map(|s| s.job_id.clone()) else {
            return;
        };
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let evt = match client.pause_run(&job_id) {
                Ok(status) => WorkerEvent::RunProgress(status),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn trigger_resume(&mut self, ctx: egui::Context) {
        let Some(job_id) = self.run_status.as_ref().map(|s| s.job_id.clone()) else {
            return;
        };
        self.apply_global_cores_to_snarl();
        let preset = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let evt = match client.resume_run(&job_id, &preset) {
                Ok(status) => WorkerEvent::RunProgress(status),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn spawn_cancel_job(&mut self, job_id: String, ctx: egui::Context) {
        self.stop_sent_job_id = Some(job_id.clone());
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let evt = match client.cancel_run(&job_id) {
                Ok(status) => WorkerEvent::RunProgress(status),
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx.request_repaint();
        });
    }

    fn trigger_cancel(&mut self, ctx: egui::Context) {
        self.stop_requested = true;
        if let Some(job_id) = self.run_status.as_ref().map(|s| s.job_id.clone()) {
            if self.stop_sent_job_id.as_deref() != Some(job_id.as_str()) {
                self.spawn_cancel_job(job_id, ctx);
            }
        }
    }

    fn trigger_run(&mut self, ctx: egui::Context, dry_run: bool) {
        self.apply_global_cores_to_snarl();
        self.is_running = true;
        self.stop_requested = false;
        self.stop_sent_job_id = None;
        self.banner = None;
        self.run_result = None;
        self.run_status = None;
        for (_, node_info) in self.snarl.nodes_ids_data_mut() {
            node_info.value.run_status = Some("Queued".to_string());
        }
        let preset = snarl_to_preset(
            &self.snarl,
            self.pipeline_meta.clone(),
            &self.wire_waypoints,
            &self.canvas_groups,
        );
        let client = self.client.clone();
        let tx = self.tx.clone();
        thread::spawn(move || {
            let initial = match client.start_run_preset(&preset, dry_run) {
                Ok(status) => status,
                Err(err) => {
                    let _ = tx.send(WorkerEvent::Error(err));
                    ctx.request_repaint();
                    return;
                }
            };
            let job_id = initial.job_id.clone();
            let _ = tx.send(WorkerEvent::RunProgress(initial));
            ctx.request_repaint();

            loop {
                thread::sleep(Duration::from_millis(1000));
                match client.get_run_status(&job_id) {
                    Ok(status) => {
                        let state = status.state.clone();
                        let result = status.result.clone();
                        let err_msg = status.error.clone();
                        let _ = tx.send(WorkerEvent::RunProgress(status));
                        ctx.request_repaint();

                        if state == "completed" {
                            if let Some(manifest) = result {
                                let _ = tx.send(WorkerEvent::RunFinished(manifest));
                            } else {
                                let _ = tx.send(WorkerEvent::Error(
                                    "Pipeline finished without returning a run manifest.".to_string(),
                                ));
                            }
                            ctx.request_repaint();
                            return;
                        } else if state == "cancelled" {
                            let _ = tx.send(WorkerEvent::RunCancelled(result));
                            ctx.request_repaint();
                            return;
                        } else if state == "failed" {
                            let msg = err_msg.unwrap_or_else(|| "Pipeline execution failed.".to_string());
                            let _ = tx.send(WorkerEvent::Error(msg));
                            ctx.request_repaint();
                            return;
                        }
                    }
                    Err(err) => {
                        let _ = tx.send(WorkerEvent::Error(err));
                        ctx.request_repaint();
                        return;
                    }
                }
            }
        });
    }

    fn draw_tools_panel(&mut self, ctx: &egui::Context, pal: Palette) {
        let mut add_tool: Option<ToolSummary> = None;
        let mut install_id: Option<String> = None;
        let mut uninstall_id: Option<String> = None;

        egui::SidePanel::left("tools_panel")
            .resizable(true)
            .default_width(272.0)
            .width_range(220.0..=380.0)
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .inner_margin(Margin::same(12))
                    .stroke(Stroke::new(1.0_f32, pal.border)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new("Tools")
                            .font(semibold_font(14.0))
                            .color(pal.ink),
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let desc_btn = egui::Button::new("Description")
                            .selected(self.show_all_descriptions)
                            .small();
                        if ui
                            .add(desc_btn)
                            .on_hover_text("Show or hide all tool descriptions")
                            .clicked()
                        {
                            self.show_all_descriptions = !self.show_all_descriptions;
                            if !self.show_all_descriptions {
                                self.expanded_tool_ids.clear();
                            }
                        }
                        if ui
                            .small_button("Bulk Install")
                            .on_hover_text("Select multiple or all local tools to install together")
                            .clicked()
                        {
                            self.bulk_install_open = true;
                        }
                    });
                });
                ui.add_space(6.0);
                let search_w = if ui.available_width().is_finite() {
                    ui.available_width().max(80.0)
                } else {
                    220.0
                };
                ui.allocate_ui_with_layout(
                    vec2(search_w, 24.0),
                    Layout::right_to_left(Align::Center),
                    |ui| {
                        ui.spacing_mut().item_spacing.x = 4.0;
                        if !self.tool_search.is_empty() {
                            ui.spacing_mut().button_padding = vec2(6.0, 2.0);
                            if ui.small_button("×").clicked() {
                                self.tool_search.clear();
                            }
                        }
                        ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
                            ui.add(
                                egui::TextEdit::singleline(&mut self.tool_search)
                                    .id(egui::Id::new("tools_panel_search_input"))
                                    .hint_text("Search tools...")
                                    .desired_width(f32::INFINITY),
                            );
                        });
                    },
                );
                ui.add_space(5.0);
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 5.0;
                    let (sw, _) = ui.allocate_exact_size(vec2(10.0, 10.0), egui::Sense::hover());
                    if ui.is_rect_visible(sw) {
                        ui.painter().rect_filled(sw, CornerRadius::same(2), pal.bg_surface);
                        draw_license_corner_triangle(ui.painter(), sw, 2.0, 9.0, false);
                    }
                    ui.label(
                        RichText::new("Academic / Non-Commercial only")
                            .size(10.5)
                            .color(pal.ink_secondary),
                    );
                });
                ui.add_space(5.0);
                ui.separator();
                ui.add_space(4.0);

                let q_lower = self.tool_search.trim().to_ascii_lowercase();
                let searching = !q_lower.is_empty();
                let mut grouped: BTreeMap<(usize, String, String), Vec<&ToolSummary>> =
                    BTreeMap::new();
                for tool in &self.tools {
                    let cat_slug = &tool.manifest.category;
                    let cat_label = category_display_name(cat_slug);
                    if searching
                        && !tool.manifest.name.to_ascii_lowercase().contains(&q_lower)
                        && !tool.manifest.id.to_ascii_lowercase().contains(&q_lower)
                        && !cat_label.to_ascii_lowercase().contains(&q_lower)
                        && !tool
                            .manifest
                            .description
                            .summary
                            .to_ascii_lowercase()
                            .contains(&q_lower)
                    {
                        continue;
                    }
                    grouped
                        .entry((category_sort_rank(cat_slug), cat_label, cat_slug.clone()))
                        .or_default()
                        .push(tool);
                }

                egui::ScrollArea::vertical().show(ui, |ui| {
                    if grouped.is_empty() {
                        ui.add_space(12.0);
                        ui.label(
                            RichText::new("No tools match your search.")
                                .size(12.0)
                                .color(pal.ink_secondary),
                        );
                        return;
                    }

                    for ((_rank, cat_label, cat_slug), mut cat_tools) in grouped {
                        cat_tools.sort_by(|a, b| a.manifest.name.cmp(&b.manifest.name));
                        let is_open =
                            searching || !self.collapsed_categories.contains(&cat_slug);

                        let hdr_w = ui.available_width();
                        let (hdr_rect, hdr_resp) =
                            ui.allocate_exact_size(vec2(hdr_w, 28.0), egui::Sense::click());
                        let hdr_resp = hdr_resp.on_hover_cursor(CursorIcon::PointingHand);
                        let hdr_fill = if hdr_resp.hovered() {
                            pal.bg_hover
                        } else {
                            pal.bg_surface
                        };
                        ui.painter().rect_filled(hdr_rect, CornerRadius::same(6), hdr_fill);

                        let count_label = cat_tools.len().to_string();
                        ui.scope_builder(
                            UiBuilder::new()
                                .max_rect(hdr_rect.shrink2(vec2(7.0, 4.0)))
                                .layout(Layout::right_to_left(Align::Center)),
                            |ui| {
                                egui::Frame::new()
                                    .fill(pal.badge_muted_bg)
                                    .corner_radius(5)
                                    .inner_margin(Margin::symmetric(5, 1))
                                    .show(ui, |ui| {
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(count_label)
                                                    .size(10.5)
                                                    .color(pal.ink_secondary),
                                            )
                                            .selectable(false),
                                        );
                                    });
                                ui.add_space(4.0);
                                let left_rect = ui.available_rect_before_wrap();
                                ui.scope_builder(
                                    UiBuilder::new()
                                        .max_rect(left_rect)
                                        .layout(Layout::left_to_right(Align::Center)),
                                    |ui| {
                                        icons::draw_chevron(ui, is_open, pal.ink_secondary);
                                        let (folder_rect, _) = ui.allocate_exact_size(
                                            vec2(14.0, 14.0),
                                            egui::Sense::hover(),
                                        );
                                        icons::draw_folder(
                                            &ui.painter_at(folder_rect),
                                            folder_rect,
                                            is_open,
                                            pal.accent_ink,
                                        );
                                        ui.add_space(4.0);
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(&cat_label)
                                                    .font(semibold_font(12.0))
                                                    .color(pal.ink_secondary),
                                            )
                                            .truncate()
                                            .selectable(false),
                                        );
                                    },
                                );
                            },
                        );

                        if hdr_resp.clicked() && !searching {
                            if is_open {
                                self.collapsed_categories.insert(cat_slug.clone());
                            } else {
                                self.collapsed_categories.remove(&cat_slug);
                            }
                        }

                        if !is_open {
                            ui.add_space(4.0);
                            continue;
                        }

                        ui.add_space(2.0);
                        for tool in cat_tools {
                            let id = &tool.manifest.id;
                            let is_expanded = self.show_all_descriptions
                                || self.expanded_tool_ids.contains(id);
                            let has_local = tool.manifest.backends.local.is_some();

                            let row_width = ui.available_width();
                            let (row_rect, row_resp) = ui.allocate_exact_size(
                                vec2(row_width, 32.0),
                                egui::Sense::click_and_drag(),
                            );
                            let row_cursor = if row_resp.dragged() {
                                CursorIcon::Grabbing
                            } else {
                                CursorIcon::Grab
                            };
                            let commercial = is_commercial_license(&tool.manifest.license);
                            let lic_note = if commercial {
                                format!(
                                    "Commercial use allowed ({})\nDrag onto canvas to place, or click for details",
                                    tool.manifest.license
                                )
                            } else {
                                format!(
                                    "Academic / Non-commercial only ({})\nDrag onto canvas to place, or click for details",
                                    tool.manifest.license
                                )
                            };
                            let row_resp = row_resp
                                .on_hover_cursor(row_cursor)
                                .on_hover_text(lic_note);
                            let indented_bg = egui::Rect::from_min_max(
                                egui::pos2(row_rect.min.x + 8.0, row_rect.min.y),
                                row_rect.max,
                            );
                            if is_expanded || row_resp.hovered() {
                                ui.painter().rect_filled(
                                    indented_bg,
                                    CornerRadius::same(6),
                                    pal.bg_hover,
                                );
                            }
                            if !commercial {
                                draw_license_corner_triangle(
                                    ui.painter(),
                                    indented_bg,
                                    6.0,
                                    11.0,
                                    false,
                                );
                            }

                            let mut add_clicked = false;
                            let mut inner_rect = row_rect.shrink2(vec2(8.0, 4.0));
                            inner_rect.min.x += 8.0;
                            ui.scope_builder(
                                UiBuilder::new()
                                    .max_rect(inner_rect)
                                    .layout(Layout::right_to_left(Align::Center)),
                                |ui| {
                                    if icons::icon_button(
                                        ui,
                                        22.0,
                                        pal.accent_dim,
                                        pal.accent,
                                        pal.ink,
                                        "Add to canvas",
                                        icons::draw_plus,
                                    )
                                    .clicked()
                                    {
                                        add_clicked = true;
                                        add_tool = Some(tool.clone());
                                    }
                                    ui.add_space(4.0);
                                    let (dot_col, mode_label) = if tool.active_mode == "online" {
                                        (pal.online_ink, "Online")
                                    } else {
                                        (pal.accent_ink, "Local")
                                    };
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(mode_label).size(11.0).color(dot_col),
                                        )
                                        .selectable(false),
                                    );
                                    ui.add_space(6.0);

                                    let left_rect = ui.available_rect_before_wrap();
                                    ui.scope_builder(
                                        UiBuilder::new()
                                            .max_rect(left_rect)
                                            .layout(Layout::left_to_right(Align::Center)),
                                        |ui| {
                                            icons::draw_chevron(
                                                ui,
                                                is_expanded,
                                                pal.ink_secondary,
                                            );
                                            ui.add_space(2.0);
                                            ui.add(
                                                egui::Label::new(
                                                    RichText::new(&tool.manifest.name)
                                                        .font(semibold_font(12.5))
                                                        .color(pal.ink),
                                                )
                                                .truncate()
                                                .selectable(false),
                                            );
                                        },
                                    );
                                },
                            );

                            if !add_clicked
                                && row_resp.drag_started_by(egui::PointerButton::Primary)
                            {
                                self.dragging_palette_tool = Some(tool.clone());
                            }
                            if row_resp.clicked() && !add_clicked && !self.show_all_descriptions {
                                if !self.expanded_tool_ids.remove(id) {
                                    self.expanded_tool_ids.insert(id.clone());
                                }
                            }

                            if is_expanded {
                                egui::Frame::new()
                                    .fill(pal.bg_input)
                                    .corner_radius(6)
                                    .inner_margin(Margin::same(10))
                                    .outer_margin(Margin {
                                        left: 10,
                                        right: 0,
                                        top: 0,
                                        bottom: 2,
                                    })
                                    .show(ui, |ui| {
                                        ui.label(
                                            RichText::new(&tool.manifest.description.summary)
                                                .size(12.0)
                                                .color(pal.ink_secondary),
                                        );
                                        ui.add_space(8.0);
                                        ui.horizontal_wrapped(|ui| {
                                            if let Some(local) = &tool.manifest.backends.local {
                                                let size_txt = if local.requirements.db_size_gb
                                                    > 0.0
                                                {
                                                    format!(
                                                        "{} GB DB",
                                                        local.requirements.db_size_gb
                                                    )
                                                } else {
                                                    format!(
                                                        "{} MB env",
                                                        local.requirements.env_size_mb
                                                    )
                                                };
                                                ui.label(
                                                    RichText::new(size_txt)
                                                        .size(11.5)
                                                        .color(pal.ink_secondary),
                                                );
                                                if local.requirements.gpu.mode == "required" {
                                                    ui.label(
                                                        RichText::new(format!(
                                                            "GPU >= {:.0} GB",
                                                            local.requirements.gpu.vram_gb
                                                        ))
                                                        .size(11.5)
                                                        .color(pal.online_ink),
                                                    );
                                                } else if local.requirements.gpu.mode == "optional"
                                                {
                                                    ui.label(
                                                        RichText::new("GPU optional")
                                                            .size(11.5)
                                                            .color(pal.ink_secondary),
                                                    );
                                                }
                                                ui.label(
                                                    RichText::new(if tool.installed {
                                                        "Installed"
                                                    } else {
                                                        "Not installed"
                                                    })
                                                    .size(11.5)
                                                    .color(if tool.installed {
                                                        pal.accent_ink
                                                    } else {
                                                        pal.ink_secondary
                                                    }),
                                                );
                                            }
                                            let lic_col = if is_commercial_license(&tool.manifest.license) {
                                                LICENSE_COLOR_COMMERCIAL
                                            } else {
                                                LICENSE_COLOR_ACADEMIC
                                            };
                                            let lic_scope = if is_commercial_license(&tool.manifest.license) {
                                                "Commercial OK"
                                            } else {
                                                "Academic only"
                                            };
                                            ui.label(
                                                RichText::new(format!(
                                                    "{lic_scope} ({})",
                                                    tool.manifest.license
                                                ))
                                                .size(11.0)
                                                .color(lic_col),
                                            );
                                        });

                                        if has_local {
                                            ui.add_space(6.0);
                                            let busy = self.busy_tool_id.as_deref() == Some(id);
                                            let is_queued = self.install_queue.iter().any(|q| q == id);
                                            let any_installing = self.busy_tool_id.is_some()
                                                || self.bulk_install_progress.is_some();
                                            if !tool.installed {
                                                let enabled = !busy && !is_queued;
                                                let lbl = if busy {
                                                    "Installing..."
                                                } else if is_queued {
                                                    "Queued"
                                                } else if any_installing {
                                                    "Queue install"
                                                } else {
                                                    "Install local"
                                                };
                                                if ui.add_enabled(enabled, egui::Button::new(lbl).small()).clicked() {
                                                    install_id = Some(id.clone());
                                                }
                                            } else {
                                                let can_remove = self.busy_tool_id.is_none()
                                                    && self.bulk_install_progress.is_none();
                                                if ui.add_enabled(can_remove, egui::Button::new("Remove env").small()).clicked() {
                                                    uninstall_id = Some(id.clone());
                                                }
                                            }
                                        }
                                    });
                            }
                        }

                        let sep_rect = ui.available_rect_before_wrap();
                        ui.painter().line_segment(
                            [
                                egui::pos2(sep_rect.left(), sep_rect.top() + 3.0),
                                egui::pos2(sep_rect.right(), sep_rect.top() + 3.0),
                            ],
                            Stroke::new(1.0_f32, pal.divider),
                        );
                        ui.add_space(6.0);
                    }
                });
            });

        if let Some(tool) = add_tool {
            self.add_tool_to_canvas(&tool);
        }
        if let Some(tid) = install_id {
            self.spawn_install_tool(ctx, tid);
        }
        if let Some(tid) = uninstall_id {
            self.busy_tool_id = Some(tid.clone());
            let client = self.client.clone();
            let tx = self.tx.clone();
            let ctx_c = ctx.clone();
            thread::spawn(move || {
                let evt = match client.uninstall_tool(&tid).and_then(|_| client.get_tools()) {
                    Ok(tools) => WorkerEvent::ToolEnvChanged {
                        tool_id: tid,
                        installed: false,
                        tools,
                    },
                    Err(err) => WorkerEvent::Error(err),
                };
                let _ = tx.send(evt);
                ctx_c.request_repaint();
            });
        }
    }

    fn spawn_install_tool(&mut self, ctx: &egui::Context, tid: String) {
        if self.busy_tool_id.as_deref() == Some(tid.as_str())
            || self.install_queue.iter().any(|q| q == &tid)
        {
            return;
        }
        if self.busy_tool_id.is_some() || self.bulk_install_progress.is_some() {
            self.install_queue.push_back(tid.clone());
            self.banner = Some((
                false,
                format!(
                    "Queued {tid} for installation ({} queued)...",
                    self.install_queue.len()
                ),
            ));
            return;
        }
        self.busy_tool_id = Some(tid.clone());
        let suffix = if self.install_queue.is_empty() {
            String::new()
        } else {
            format!(" ({} more queued)", self.install_queue.len())
        };
        self.banner = Some((
            false,
            format!("Installing isolated environment for {tid}{suffix}..."),
        ));
        let client = self.client.clone();
        let tx = self.tx.clone();
        let ctx_c = ctx.clone();
        thread::spawn(move || {
            let evt = match client.install_tool(&tid).and_then(|_| client.get_tools()) {
                Ok(tools) => WorkerEvent::ToolEnvChanged {
                    tool_id: tid,
                    installed: true,
                    tools,
                },
                Err(err) => WorkerEvent::Error(err),
            };
            let _ = tx.send(evt);
            ctx_c.request_repaint();
        });
    }

    fn drain_install_queue(&mut self, ctx: &egui::Context) {
        while self.busy_tool_id.is_none() && self.bulk_install_progress.is_none() {
            let Some(next_tid) = self.install_queue.pop_front() else {
                break;
            };
            let already_installed = self
                .tools
                .iter()
                .any(|t| t.manifest.id == next_tid && t.installed);
            if already_installed {
                continue;
            }
            self.spawn_install_tool(ctx, next_tid);
            break;
        }
    }

    fn draw_inspector_panel(&mut self, ctx: &egui::Context, pal: Palette) {
        let Some(node_id) = self.selected_node else {
            return;
        };
        if self.snarl.get_node(node_id).is_none() {
            self.selected_node = None;
            return;
        }

        let mut close_clicked = false;
        let mut open_box_preview = false;
        let mut persist_mode: Option<(String, String)> = None;
        let mut pick_file_request: Option<(String, bool, String)> = None;
        let mut install_tool_id: Option<String> = None;
        let mut unqueue_tool_id: Option<String> = None;
        let busy_tid = self.busy_tool_id.clone();
        let bulk_busy = self.bulk_install_progress.is_some();
        let selected_tid = self.snarl[node_id].tool.manifest.id.clone();
        let queue_pos = self.install_queue.iter().position(|q| q == &selected_tid);
        let max_cores = self
            .hardware
            .as_ref()
            .map(|h| h.cpu_cores.max(1))
            .unwrap_or(16);

        let is_run_active = self.is_running;
        let is_paused = self.is_paused();
        let is_dense_tool = self.snarl[node_id].tool.manifest.parameters.len() > 4;
        let panel = if is_dense_tool {
            egui::SidePanel::right("inspector_panel_dense")
                .resizable(true)
                .default_width(384.0)
                .width_range(300.0..=500.0)
        } else {
            egui::SidePanel::right("inspector_panel_compact")
                .resizable(true)
                .default_width(316.0)
                .width_range(260.0..=440.0)
        };
        panel
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .inner_margin(Margin::same(14))
                    .stroke(Stroke::new(1.0_f32, pal.border)),
            )
            .show(ctx, |ui| {
                let node = &mut self.snarl[node_id];
                let manifest = &node.tool.manifest;

                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(&manifest.name)
                            .font(semibold_font(15.0))
                            .color(pal.ink),
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if icons::icon_button(
                            ui,
                            24.0,
                            Color32::TRANSPARENT,
                            pal.bg_hover,
                            pal.ink_secondary,
                            "Close inspector",
                            icons::draw_close,
                        )
                        .clicked()
                        {
                            close_clicked = true;
                        }
                    });
                });
                let needs_local_install = manifest.backends.local.is_some()
                    && !node.tool.installed
                    && (node.mode != "online" || manifest.backends.online.is_none());
                if needs_local_install {
                    let is_this_installing = busy_tid.as_deref() == Some(manifest.id.as_str());
                    let size_suffix = manifest
                        .backends
                        .local
                        .as_ref()
                        .map(|local| {
                            if local.requirements.db_size_gb > 0.0 {
                                format!(
                                    " · {:.0} MB + {:.0} GB DB",
                                    local.requirements.env_size_mb, local.requirements.db_size_gb
                                )
                            } else if local.requirements.env_size_mb > 0.0 {
                                format!(" · {:.0} MB", local.requirements.env_size_mb)
                            } else {
                                String::new()
                            }
                        })
                        .unwrap_or_default();
                    ui.add_space(6.0);
                    egui::Frame::new()
                        .fill(pal.bg_input)
                        .stroke(Stroke::new(1.0_f32, pal.border))
                        .corner_radius(5)
                        .inner_margin(Margin::symmetric(8, 6))
                        .show(ui, |ui| {
                            ui.set_min_width(ui.available_width());
                            ui.horizontal(|ui| {
                                if is_this_installing {
                                    ui.spinner();
                                    ui.add_space(4.0);
                                    ui.label(
                                        RichText::new("Installing environment...")
                                            .size(12.0)
                                            .color(pal.accent_ink),
                                    );
                                } else if let Some(pos) = queue_pos {
                                    let (dot_rect, _) =
                                        ui.allocate_exact_size(vec2(8.0, 12.0), egui::Sense::hover());
                                    if ui.is_rect_visible(dot_rect) {
                                        ui.painter().circle_filled(
                                            dot_rect.center(),
                                            3.0,
                                            pal.accent,
                                        );
                                    }
                                    ui.label(
                                        RichText::new(format!("Queued for install (#{})", pos + 1))
                                            .size(11.5)
                                            .color(pal.ink_secondary),
                                    );
                                    ui.with_layout(
                                        egui::Layout::right_to_left(egui::Align::Center),
                                        |ui| {
                                            if ui
                                                .small_button("Remove")
                                                .on_hover_text("Remove this tool from the install queue")
                                                .clicked()
                                            {
                                                unqueue_tool_id = Some(manifest.id.clone());
                                            }
                                        },
                                    );
                                } else {
                                    let (dot_rect, _) =
                                        ui.allocate_exact_size(vec2(8.0, 12.0), egui::Sense::hover());
                                    if ui.is_rect_visible(dot_rect) {
                                        ui.painter().circle_filled(
                                            dot_rect.center(),
                                            3.0,
                                            pal.warn,
                                        );
                                    }
                                    ui.label(
                                        RichText::new(format!("Not installed{size_suffix}"))
                                            .size(11.5)
                                            .color(pal.ink_secondary),
                                    );
                                    ui.with_layout(
                                        egui::Layout::right_to_left(egui::Align::Center),
                                        |ui| {
                                            let will_queue = busy_tid.is_some() || bulk_busy;
                                            let btn_lbl = if will_queue { "Queue" } else { "Install" };
                                            let btn = egui::Button::new(
                                                RichText::new(btn_lbl)
                                                    .font(semibold_font(12.0))
                                                    .color(pal.bg_shell),
                                            )
                                            .fill(pal.accent)
                                            .corner_radius(4)
                                            .min_size(vec2(62.0, 22.0));
                                            let hover = if will_queue {
                                                "Queue this tool's isolated environment to install right after the current installation finishes"
                                            } else {
                                                "Install this tool's isolated Pixi environment locally"
                                            };
                                            if ui
                                                .add(btn)
                                                .on_hover_text(hover)
                                                .clicked()
                                            {
                                                install_tool_id = Some(manifest.id.clone());
                                            }
                                        },
                                    );
                                }
                            });
                        });
                }
                ui.add_space(8.0);
                ui.separator();
                ui.add_space(10.0);

                egui::ScrollArea::vertical().show(ui, |ui| {
                    let content_w = if ui.available_width().is_finite() {
                        (ui.available_width() - 10.0).clamp(220.0, 480.0)
                    } else {
                        320.0
                    };

                    ui.label(
                        RichText::new(&manifest.description.summary)
                            .size(12.5)
                            .color(pal.ink_secondary),
                    );
                    ui.add_space(8.0);
                    ui.collapsing("When to use & documentation", |ui| {
                        ui.add_space(4.0);
                        ui.label(RichText::new(&manifest.description.when_to_use).size(12.0));
                        ui.add_space(4.0);
                        ui.label(
                            RichText::new(&manifest.description.citation)
                                .size(11.5)
                                .color(pal.ink_secondary),
                        );
                        let lic_col = if is_commercial_license(&manifest.license) {
                            LICENSE_COLOR_COMMERCIAL
                        } else {
                            LICENSE_COLOR_ACADEMIC
                        };
                        let lic_prefix = if is_commercial_license(&manifest.license) {
                            "Commercial use allowed"
                        } else {
                            "Academic / Non-commercial only"
                        };
                        ui.label(
                            RichText::new(format!("{lic_prefix} · {}", manifest.license))
                                .size(11.5)
                                .color(lic_col),
                        );
                        if ui
                            .link(format!("Open documentation ({})", manifest.license))
                            .on_hover_text(&manifest.description.docs_url)
                            .clicked()
                        {
                            if let Err(err) =
                                dialogs::open_url_in_browser(&manifest.description.docs_url)
                            {
                                self.banner = Some((true, err));
                            }
                        }
                    });

                    ui.add_space(12.0);
                    ui.separator();
                    ui.add_space(10.0);

                    let is_done_locked = is_run_active
                        && matches!(
                            node.run_status.as_deref(),
                            Some("Done") | Some("dry-run ok") | Some("Running...")
                        );
                    if is_done_locked {
                        egui::Frame::new()
                            .fill(pal.bg_input)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(5)
                            .inner_margin(Margin::symmetric(8, 6))
                            .show(ui, |ui| {
                                ui.label(
                                    RichText::new("Already executed in this run — settings are locked.")
                                        .size(11.5)
                                        .color(pal.ink_secondary),
                                );
                            });
                        ui.add_space(8.0);
                    } else if is_paused {
                        egui::Frame::new()
                            .fill(pal.accent_dim)
                            .stroke(Stroke::new(1.0_f32, pal.accent))
                            .corner_radius(5)
                            .inner_margin(Margin::symmetric(8, 6))
                            .show(ui, |ui| {
                                ui.label(
                                    RichText::new("Queued while paused — edits made here will apply when you click Resume.")
                                        .size(11.5)
                                        .color(pal.accent_ink),
                                );
                            });
                        ui.add_space(8.0);
                    }

                    ui.add_enabled_ui(!is_done_locked, |ui| {
                    if manifest.backends.online.is_some() || manifest.backends.local.is_some() {
                        ui.label(
                            RichText::new("Execution mode")
                                .font(semibold_font(13.0))
                                .color(pal.ink),
                        );
                        ui.add_space(6.0);
                        ui.horizontal(|ui| {
                            if let Some(online) = &manifest.backends.online {
                                let label =
                                    format!("Online ({} GB DB)", online.requirements.db_size_gb);
                                if ui.selectable_label(node.mode == "online", label).clicked() {
                                    node.mode = "online".to_string();
                                    persist_mode = Some((manifest.id.clone(), "online".to_string()));
                                }
                            }
                            if let Some(local) = &manifest.backends.local {
                                let size_txt = if local.requirements.db_size_gb > 0.0 {
                                    format!("Local ({} GB DB)", local.requirements.db_size_gb)
                                } else {
                                    format!("Local ({} MB env)", local.requirements.env_size_mb)
                                };
                                if ui.selectable_label(node.mode == "local", size_txt).clicked() {
                                    node.mode = "local".to_string();
                                    persist_mode = Some((manifest.id.clone(), "local".to_string()));
                                }
                            }
                        });
                        if node.mode == "online" {
                            if let Some(online) = &manifest.backends.online {
                                ui.add_space(6.0);
                                ui.label(
                                    RichText::new(format!(
                                        "{} {}",
                                        online.limits, online.privacy_note
                                    ))
                                    .size(11.5)
                                    .color(pal.ink_secondary),
                                );
                            }
                        } else if let Some(warnings) = node.tool.warnings.get("local") {
                            if !warnings.is_empty() {
                                ui.add_space(6.0);
                                ui.label(
                                    RichText::new(warnings.join(" "))
                                        .size(11.5)
                                        .color(pal.warn),
                                );
                            }
                        }
                        ui.add_space(12.0);
                        ui.separator();
                        ui.add_space(10.0);
                    }

                    let _ = max_cores;
                    if !manifest.ports.inputs.is_empty() {
                        ui.label(
                            RichText::new("Direct input file paths (optional)")
                                .font(semibold_font(13.0))
                                .color(pal.ink),
                        );
                        ui.add_space(6.0);
                        for port in &manifest.ports.inputs {
                            ui.label(
                                RichText::new(&port.label)
                                    .size(12.0)
                                    .color(pal.ink_secondary),
                            );
                            ui.add_space(3.0);
                            let mut val =
                                node.static_inputs.get(&port.name).cloned().unwrap_or_default();
                            ui.horizontal(|ui| {
                                let browse_w = 68.0_f32;
                                let edit_w = (content_w - browse_w - 8.0).max(96.0);
                                if ui
                                    .add(
                                        egui::TextEdit::singleline(&mut val)
                                            .hint_text("Wired from upstream node")
                                            .desired_width(edit_w),
                                    )
                                    .changed()
                                {
                                    if val.trim().is_empty() {
                                        node.static_inputs.remove(&port.name);
                                    } else {
                                        node.static_inputs.insert(port.name.clone(), val.clone());
                                    }
                                }
                                if ui
                                    .add_sized(
                                        vec2(browse_w, 24.0),
                                        egui::Button::new(RichText::new("Browse...").size(11.5)),
                                    )
                                    .clicked()
                                {
                                    pick_file_request = Some((port.name.clone(), true, val.clone()));
                                }
                            });
                            ui.add_space(8.0);
                        }
                        ui.add_space(4.0);
                        ui.separator();
                        ui.add_space(10.0);
                    }

                    if !manifest.parameters.is_empty() {
                        let dense_mode = is_dense_tool && content_w >= 276.0;
                        ui.horizontal(|ui| {
                            ui.set_max_width(content_w);
                            ui.with_layout(
                                egui::Layout::right_to_left(egui::Align::Center),
                                |ui| {
                                    if dense_mode {
                                        let lbl = if self.show_inspector_help {
                                            "Hide help"
                                        } else {
                                            "Show help"
                                        };
                                        if ui
                                            .small_button(RichText::new(lbl).size(11.0))
                                            .clicked()
                                        {
                                            self.show_inspector_help = !self.show_inspector_help;
                                        }
                                    }
                                    ui.with_layout(
                                        egui::Layout::left_to_right(egui::Align::Center),
                                        |ui| {
                                            ui.label(
                                                RichText::new("Parameters")
                                                    .font(semibold_font(13.0))
                                                    .color(pal.ink),
                                            );
                                        },
                                    );
                                },
                            );
                        });
                        ui.add_space(8.0);

                        if has_docking_box_params(manifest) {
                            let btn = egui::Button::new(
                                RichText::new("Preview Search Box in 3D...")
                                    .font(semibold_font(12.5))
                                    .color(pal.accent_ink),
                            )
                            .fill(pal.accent_dim)
                            .stroke(Stroke::new(1.0_f32, pal.accent))
                            .min_size(vec2(content_w, 30.0));
                            if ui.add(btn).clicked() {
                                open_box_preview = true;
                            }
                            ui.add_space(10.0);
                        }

                        let prev_auto_detect = node
                            .parameters
                            .get("auto_detect_type")
                            .and_then(|v| v.as_bool())
                            .unwrap_or(true);
                        let mut changed_path_value: Option<String> = None;

                        if !dense_mode {
                            for param in &manifest.parameters {
                                let before_str = if is_file_path_param(&param.name) {
                                    node.parameters
                                        .get(&param.name)
                                        .and_then(|v| v.as_str())
                                        .unwrap_or("")
                                        .to_string()
                                } else {
                                    String::new()
                                };
                                let entry = node
                                    .parameters
                                    .entry(param.name.clone())
                                    .or_insert_with(|| param.default.clone());
                                if draw_param_control(
                                    ui,
                                    pal,
                                    &node.id,
                                    param,
                                    entry,
                                    content_w,
                                    true,
                                ) {
                                    let current_s = entry.as_str().unwrap_or("").to_string();
                                    pick_file_request = Some((param.name.clone(), false, current_s));
                                }
                                if is_file_path_param(&param.name) {
                                    let after_str = entry.as_str().unwrap_or("");
                                    if after_str != before_str && !after_str.trim().is_empty() {
                                        changed_path_value = Some(after_str.to_string());
                                    }
                                }
                                ui.add_space(12.0);
                            }
                        } else {
                            let show_help = self.show_inspector_help;
                            let gap = 10.0;
                            let col_w = ((content_w - gap) * 0.5).max(110.0);
                            let mut compact_pair: Vec<&crate::models::ParameterSpec> =
                                Vec::with_capacity(2);

                            for param in &manifest.parameters {
                                if param.param_type == "string" {
                                    if let Some(left) = compact_pair.pop() {
                                        let entry = node
                                            .parameters
                                            .entry(left.name.clone())
                                            .or_insert_with(|| left.default.clone());
                                        draw_param_control(
                                            ui, pal, &node.id, left, entry, col_w, show_help,
                                        );
                                        ui.add_space(10.0);
                                    }
                                    let before_str = if is_file_path_param(&param.name) {
                                        node.parameters
                                            .get(&param.name)
                                            .and_then(|v| v.as_str())
                                            .unwrap_or("")
                                            .to_string()
                                    } else {
                                        String::new()
                                    };
                                    let entry = node
                                        .parameters
                                        .entry(param.name.clone())
                                        .or_insert_with(|| param.default.clone());
                                    if draw_param_control(
                                        ui, pal, &node.id, param, entry, content_w, show_help,
                                    ) {
                                        let current_s = entry.as_str().unwrap_or("").to_string();
                                        pick_file_request =
                                            Some((param.name.clone(), false, current_s));
                                    }
                                    if is_file_path_param(&param.name) {
                                        let after_str = entry.as_str().unwrap_or("");
                                        if after_str != before_str && !after_str.trim().is_empty() {
                                            changed_path_value = Some(after_str.to_string());
                                        }
                                    }
                                    ui.add_space(10.0);
                                } else {
                                    compact_pair.push(param);
                                    if compact_pair.len() == 2 {
                                        let left = compact_pair[0];
                                        let right = compact_pair[1];
                                        compact_pair.clear();
                                        let node_key = node.id.clone();
                                        let mut left_val = node
                                            .parameters
                                            .get(&left.name)
                                            .cloned()
                                            .unwrap_or_else(|| left.default.clone());
                                        let mut right_val = node
                                            .parameters
                                            .get(&right.name)
                                            .cloned()
                                            .unwrap_or_else(|| right.default.clone());
                                        ui.horizontal_top(|ui| {
                                            ui.spacing_mut().item_spacing.x = 0.0;
                                            ui.allocate_ui_with_layout(
                                                vec2(col_w, 0.0),
                                                egui::Layout::top_down(egui::Align::LEFT),
                                                |ui| {
                                                    draw_param_control(
                                                        ui,
                                                        pal,
                                                        &node_key,
                                                        left,
                                                        &mut left_val,
                                                        col_w,
                                                        show_help,
                                                    );
                                                },
                                            );
                                            ui.add_space(gap);
                                            ui.allocate_ui_with_layout(
                                                vec2(col_w, 0.0),
                                                egui::Layout::top_down(egui::Align::LEFT),
                                                |ui| {
                                                    draw_param_control(
                                                        ui,
                                                        pal,
                                                        &node_key,
                                                        right,
                                                        &mut right_val,
                                                        col_w,
                                                        show_help,
                                                    );
                                                },
                                            );
                                        });
                                        node.parameters.insert(left.name.clone(), left_val);
                                        node.parameters.insert(right.name.clone(), right_val);
                                        ui.add_space(10.0);
                                    }
                                }
                            }
                            if let Some(left) = compact_pair.pop() {
                                let entry = node
                                    .parameters
                                    .entry(left.name.clone())
                                    .or_insert_with(|| left.default.clone());
                                draw_param_control(
                                    ui, pal, &node.id, left, entry, col_w, show_help,
                                );
                                ui.add_space(10.0);
                            }
                        }

                        let now_auto_detect = node
                            .parameters
                            .get("auto_detect_type")
                            .and_then(|v| v.as_bool())
                            .unwrap_or(true);
                        let target_path_for_detect = changed_path_value.or_else(|| {
                            if !prev_auto_detect && now_auto_detect {
                                manifest.parameters.iter().find_map(|p| {
                                    if is_file_path_param(&p.name) {
                                        node.parameters
                                            .get(&p.name)
                                            .and_then(|v| v.as_str())
                                            .map(|s| s.trim().to_string())
                                            .filter(|s| !s.is_empty())
                                    } else {
                                        None
                                    }
                                })
                            } else {
                                None
                            }
                        });
                        if let Some(raw_p) = target_path_for_detect {
                            let host_p = dialogs::host_readable_path(&raw_p);
                            let detected = crate::models::infer_semantic_port_type_from_path(&host_p);
                            apply_inferred_port_type(manifest, &mut node.parameters, detected);
                        }
                    }

                    if node.mode == "local" {
                        ui.add_space(8.0);
                        ui.separator();
                        ui.add_space(8.0);
                        ui.label(
                            RichText::new("Extra CLI flags (optional)")
                                .font(semibold_font(12.0))
                                .color(pal.ink),
                        )
                        .on_hover_text(
                            "Pass custom flags to the local tool command (space-separated; quotes supported). Saved in presets and exported Python scripts.",
                        );
                        ui.add_space(3.0);
                        ui.add(
                            egui::TextEdit::singleline(&mut node.extra_args)
                                .hint_text("e.g. --quiet --seed 42")
                                .font(egui::FontId::monospace(11.5))
                                .desired_width(f32::INFINITY),
                        );
                        ui.label(
                            RichText::new(
                                "Appended directly to this step's local CLI command when run or exported.",
                            )
                            .size(11.0)
                            .color(pal.ink_secondary),
                        );
                    }

                    ui.add_space(8.0);
                    ui.separator();
                    ui.add_space(8.0);
                    ui.checkbox(
                        &mut node.pause_after,
                        RichText::new("Pause pipeline after this step (breakpoint)").size(12.0),
                    )
                    .on_hover_text("Automatically pause right after this node finishes so you can inspect outputs or adjust downstream tools");
                    });
                });
            });

        if close_clicked {
            self.selected_node = None;
        }
        if let Some(tid) = unqueue_tool_id {
            self.install_queue.retain(|q| q != &tid);
            self.banner = Some((false, format!("Removed {tid} from install queue.")));
        }
        if let Some(tid) = install_tool_id {
            self.spawn_install_tool(ctx, tid);
        }
        if open_box_preview {
            self.open_docking_box_popup(ctx, node_id);
        }
        if let Some((field_name, is_static_input, current_raw)) = pick_file_request {
            self.spawn_pick_file_for_node(
                ctx.clone(),
                node_id,
                field_name,
                is_static_input,
                &current_raw,
            );
        }
        if let Some((tid, mode)) = persist_mode {
            let client = self.client.clone();
            let tx = self.tx.clone();
            let ctx_c = ctx.clone();
            thread::spawn(move || {
                let evt = match client.set_tool_mode(&tid, &mode).and_then(|_| client.get_tools()) {
                    Ok(tools) => WorkerEvent::ModeSaved(tools),
                    Err(err) => WorkerEvent::Error(err),
                };
                let _ = tx.send(evt);
                ctx_c.request_repaint();
            });
        }
    }

    fn spawn_docking_preview_fetch(
        &mut self,
        ctx: &egui::Context,
        pdb_id: Option<String>,
        path: Option<String>,
    ) {
        let (tx, rx) = mpsc::channel();
        self.docking_popup.rx = Some(rx);
        self.docking_popup.loading = true;
        self.docking_popup.error = None;
        let client = self.client.clone();
        let ctx_c = ctx.clone();
        thread::spawn(move || {
            let res = client.get_preview_structure(pdb_id.as_deref(), path.as_deref());
            let _ = tx.send(res);
            ctx_c.request_repaint();
        });
    }

    fn open_docking_box_popup(&mut self, ctx: &egui::Context, node_id: NodeId) {
        let Some(node) = self.snarl.get_node(node_id) else {
            return;
        };
        let box_mode = node
            .parameters
            .get("box_mode")
            .and_then(|v| v.as_str())
            .unwrap_or("auto_ligand")
            .to_string();
        let cx = node
            .parameters
            .get("center_x")
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0) as f32;
        let cy = node
            .parameters
            .get("center_y")
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0) as f32;
        let cz = node
            .parameters
            .get("center_z")
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0) as f32;
        let box_size = node
            .parameters
            .get("box_size_angstrom")
            .and_then(|v| v.as_f64())
            .unwrap_or(24.0) as f32;
        let padding = node
            .parameters
            .get("box_padding_angstrom")
            .and_then(|v| v.as_f64())
            .unwrap_or(8.0) as f32;

        // Resolve structure source modularly (zero hardcoded tool IDs):
        // 1) Node static input path on any `structure.*` port
        // 2) Upstream wired node's `pdb_id` parameter, latest run output path, or static input
        let mut resolved_path: Option<String> = node
            .tool
            .manifest
            .ports
            .inputs
            .iter()
            .filter(|p| p.port_type.starts_with("structure."))
            .find_map(|p| {
                node.static_inputs
                    .get(&p.name)
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
            });
        let mut resolved_pdb: Option<String> = None;

        if resolved_path.is_none() {
            let wires: Vec<_> = self.snarl.wires().collect();
            for (out_pin, in_pin) in wires {
                if in_pin.node != node_id {
                    continue;
                }
                let is_struct_in = node
                    .tool
                    .manifest
                    .ports
                    .inputs
                    .get(in_pin.input)
                    .map(|p| p.port_type.starts_with("structure."))
                    .unwrap_or(false);
                if !is_struct_in {
                    continue;
                }
                if let Some(src_node) = self.snarl.get_node(out_pin.node) {
                    if let Some(pid) = src_node
                        .parameters
                        .get("pdb_id")
                        .and_then(|v| v.as_str())
                        .map(|s| s.trim().to_uppercase())
                        .filter(|s| !s.is_empty())
                    {
                        resolved_pdb = Some(pid);
                        break;
                    }
                    let src_port_name = src_node
                        .tool
                        .manifest
                        .ports
                        .outputs
                        .get(out_pin.output)
                        .map(|p| p.name.as_str());
                    for run in &self.run_history {
                        if let Some(f) = run.files.iter().find(|f| {
                            f.node_id == src_node.id
                                && src_port_name.map(|pn| pn == f.port).unwrap_or(true)
                        }) {
                            let cand = PathBuf::from(&run.run_dir).join(&f.rel_path);
                            if cand.is_file() {
                                resolved_path = Some(cand.to_string_lossy().into_owned());
                                break;
                            }
                        }
                    }
                    if resolved_path.is_some() {
                        break;
                    }
                    if let Some(spath) = src_node
                        .static_inputs
                        .values()
                        .map(|s| s.trim().to_string())
                        .find(|s| !s.is_empty())
                    {
                        resolved_path = Some(spath);
                        break;
                    }
                }
            }
        }

        let node_name = node.tool.manifest.name.clone();
        self.docking_popup = DockingBoxPopupState {
            open: true,
            node_id: Some(node_id),
            node_name,
            box_mode,
            center: [cx, cy, cz],
            box_size: box_size.clamp(10.0, 47.0),
            padding: padding.clamp(2.0, 20.0),
            pdb_input: resolved_pdb.clone().unwrap_or_default(),
            path_input: resolved_path.clone().unwrap_or_default(),
            source_label: String::new(),
            picked_hint: None,
            loading: false,
            error: None,
            structure: None,
            view_state: StructureViewState::default(),
            rx: None,
        };

        if resolved_pdb.is_some() || resolved_path.is_some() {
            self.spawn_docking_preview_fetch(ctx, resolved_pdb, resolved_path);
        }
    }

    fn draw_run_resources_popover(&mut self, ctx: &egui::Context, pal: Palette) {
        if !self.run_resources_open || self.is_running {
            self.run_resources_open = false;
            return;
        }
        if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.run_resources_open = false;
            return;
        }

        let max_cores = self
            .hardware
            .as_ref()
            .map(|h| h.cpu_cores.max(1))
            .unwrap_or(16);
        let max_ram = self
            .hardware
            .as_ref()
            .map(|h| (h.ram_gb as f32).max(1.0))
            .unwrap_or(32.0_f32);
        self.default_cpu_cores_draft = self.default_cpu_cores_draft.clamp(1, max_cores);
        self.default_ram_gb_draft = self.default_ram_gb_draft.clamp(1.0_f32, max_ram);

        let screen = ctx.content_rect();
        let anchor = self
            .run_split_rect
            .map(|r| egui::pos2(r.right().min(screen.right() - 12.0), r.bottom() + 6.0))
            .unwrap_or_else(|| egui::pos2(screen.right() - 140.0, 50.0));

        let mut changed_to_persist = false;
        let area_resp = egui::Area::new(egui::Id::new("run_resources_popover"))
            .order(egui::Order::Foreground)
            .pivot(egui::Align2::RIGHT_TOP)
            .fixed_pos(anchor)
            .show(ctx, |ui| {
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .stroke(Stroke::new(1.0_f32, pal.border_strong))
                    .corner_radius(8)
                    .inner_margin(Margin::same(14))
                    .show(ui, |ui| {
                        ui.set_width(276.0);
                        ui.label(
                            RichText::new("Execution resources")
                                .font(semibold_font(13.5))
                                .color(pal.ink),
                        );
                        ui.add_space(2.0);
                        ui.label(
                            RichText::new("Applies to all multi-core local tools in this run")
                                .size(11.5)
                                .color(pal.ink_secondary),
                        );
                        ui.add_space(10.0);

                        // CPU cores row
                        ui.horizontal(|ui| {
                            ui.label(
                                RichText::new("CPU cores")
                                    .font(semibold_font(12.5))
                                    .color(pal.ink),
                            );
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                let label = match self.default_cpu_cores {
                                    Some(c) => format!("{c} / {max_cores}"),
                                    None => format!("Auto ({})", self.default_cpu_cores_draft),
                                };
                                ui.label(
                                    RichText::new(label)
                                        .font(FontId::monospace(11.5))
                                        .color(if self.default_cpu_cores.is_some() {
                                            pal.accent_ink
                                        } else {
                                            pal.ink_secondary
                                        }),
                                );
                            });
                        });
                        ui.add_space(4.0);
                        let cpu_slider = ui.add(
                            egui::Slider::new(&mut self.default_cpu_cores_draft, 1..=max_cores)
                                .show_value(false),
                        );
                        if cpu_slider.changed() {
                            self.default_cpu_cores = Some(self.default_cpu_cores_draft);
                            self.apply_global_cores_to_snarl();
                        }
                        if cpu_slider.drag_stopped() {
                            changed_to_persist = true;
                        }

                        ui.add_space(10.0);

                        // RAM allocation row
                        ui.horizontal(|ui| {
                            ui.label(
                                RichText::new("RAM limit")
                                    .font(semibold_font(12.5))
                                    .color(pal.ink),
                            );
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                let label = match self.default_ram_gb {
                                    Some(r) => format!("{r:.1} / {max_ram:.1} GB"),
                                    None => format!("Auto ({:.1} GB)", max_ram),
                                };
                                ui.label(
                                    RichText::new(label)
                                        .font(FontId::monospace(11.5))
                                        .color(if self.default_ram_gb.is_some() {
                                            pal.accent_ink
                                        } else {
                                            pal.ink_secondary
                                        }),
                                );
                            });
                        });
                        ui.add_space(4.0);
                        let ram_slider = ui.add(
                            egui::Slider::new(&mut self.default_ram_gb_draft, 1.0..=max_ram)
                                .step_by(0.5)
                                .show_value(false),
                        );
                        if ram_slider.changed() {
                            self.default_ram_gb = Some(self.default_ram_gb_draft);
                        }
                        if ram_slider.drag_stopped() {
                            changed_to_persist = true;
                        }

                        ui.add_space(10.0);
                        ui.separator();
                        ui.add_space(8.0);

                        ui.horizontal(|ui| {
                            if ui.small_button("Reset to Auto").clicked() {
                                self.default_cpu_cores = None;
                                self.default_ram_gb = None;
                                changed_to_persist = true;
                            }
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("Done").clicked() {
                                    changed_to_persist = true;
                                    self.run_resources_open = false;
                                }
                            });
                        });
                    });
            });

        if changed_to_persist {
            self.spawn_set_execution_resources(
                ctx.clone(),
                self.default_cpu_cores,
                self.default_ram_gb,
            );
        }

        // Dismiss popover when clicking outside both the popover and the split button
        if self.run_resources_open && ctx.input(|i| i.pointer.primary_clicked()) {
            if let Some(pos) = ctx.input(|i| i.pointer.interact_pos()) {
                let in_pop = area_resp.response.rect.contains(pos);
                let in_btn = self.run_split_rect.map(|r| r.contains(pos)).unwrap_or(false);
                if !in_pop && !in_btn {
                    self.run_resources_open = false;
                }
            }
        }
    }

    fn draw_docking_box_popup(&mut self, ctx: &egui::Context, pal: Palette) {
        if let Some(rx) = &self.docking_popup.rx {
            if let Ok(res) = rx.try_recv() {
                self.docking_popup.loading = false;
                self.docking_popup.rx = None;
                match res {
                    Ok(payload) => {
                        self.docking_popup.source_label = payload.source;
                        self.docking_popup.structure = Some(payload.structure);
                        self.docking_popup.error = None;
                        self.docking_popup.view_state.reset_camera();
                    }
                    Err(err) => {
                        self.docking_popup.error = Some(err);
                    }
                }
            }
        }

        if !self.docking_popup.open {
            return;
        }

        let mut keep_open = self.docking_popup.open;
        let mut apply_params = false;
        let mut cancel_clicked = false;
        let mut fetch_req: Option<(Option<String>, Option<String>)> = None;

        let effective_box = {
            let st_opt = self.docking_popup.structure.as_ref();
            match self.docking_popup.box_mode.as_str() {
                "whole_protein" => {
                    if let Some(s) = st_opt {
                        let c = [
                            (s.protein_bounds_min[0] + s.protein_bounds_max[0]) * 0.5,
                            (s.protein_bounds_min[1] + s.protein_bounds_max[1]) * 0.5,
                            (s.protein_bounds_min[2] + s.protein_bounds_max[2]) * 0.5,
                        ];
                        let pad = self.docking_popup.padding.max(0.0);
                        let sz = [
                            (s.protein_bounds_max[0] - s.protein_bounds_min[0]).max(1.0) + pad,
                            (s.protein_bounds_max[1] - s.protein_bounds_min[1]).max(1.0) + pad,
                            (s.protein_bounds_max[2] - s.protein_bounds_min[2]).max(1.0) + pad,
                        ];
                        DockingBoxSpec { center: c, size: sz }
                    } else {
                        DockingBoxSpec {
                            center: self.docking_popup.center,
                            size: [self.docking_popup.box_size; 3],
                        }
                    }
                }
                "auto_ligand" => {
                    let c = st_opt
                        .and_then(|s| s.ligand_centroid)
                        .or_else(|| st_opt.map(|s| s.centroid))
                        .unwrap_or(self.docking_popup.center);
                    DockingBoxSpec {
                        center: c,
                        size: [self.docking_popup.box_size; 3],
                    }
                }
                _ => DockingBoxSpec {
                    center: self.docking_popup.center,
                    size: [self.docking_popup.box_size; 3],
                },
            }
        };

        let screen_rect = ctx.input(|i| i.content_rect());
        let bounds = screen_rect.shrink(10.0);
        let max_win_w = bounds.width().clamp(280.0, 960.0);
        let max_win_h = bounds.height().clamp(220.0, 640.0);
        let min_win_w = 540.0_f32.min(max_win_w);
        let min_win_h = 360.0_f32.min(max_win_h);
        let def_w = 780.0_f32.min(max_win_w);
        let def_h = 500.0_f32.min(max_win_h);
        let def_pos = egui::pos2(
            (bounds.center().x - def_w * 0.5).max(bounds.left()),
            (bounds.center().y - def_h * 0.5).max(bounds.top()),
        );
        let win_id = egui::Id::new("docking_box_preview_win");
        let prev_rect = ctx.memory(|m| m.area_rect(win_id));
        let active_pos = prev_rect
            .map(|r| {
                egui::pos2(
                    r.left()
                        .clamp(bounds.left(), (bounds.right() - min_win_w).max(bounds.left())),
                    r.top()
                        .clamp(bounds.top(), (bounds.bottom() - min_win_h).max(bounds.top())),
                )
            })
            .unwrap_or(def_pos);
        let rem_w = (bounds.right() - active_pos.x).clamp(min_win_w, max_win_w);
        let rem_h = (bounds.bottom() - active_pos.y).clamp(min_win_h, max_win_h);

        let title = format!("Docking Search Box Preview — {}", self.docking_popup.node_name);
        let mut win = egui::Window::new(title)
            .id(win_id)
            .order(egui::Order::Foreground)
            .open(&mut keep_open)
            .collapsible(false)
            .resizable(true)
            .constrain_to(bounds)
            .default_pos(def_pos)
            .default_size(vec2(def_w, def_h))
            .min_size(vec2(min_win_w, min_win_h))
            .max_size(vec2(rem_w, rem_h))
            .frame(
                egui::Frame::window(&ctx.style())
                    .fill(pal.bg_surface)
                    .stroke(Stroke::new(1.0_f32, pal.border_strong))
                    .inner_margin(Margin::same(14)),
            );
        if let Some(pr) = prev_rect {
            if pr.left() < bounds.left()
                || pr.top() < bounds.top()
                || pr.right() > bounds.right() + 1.0
                || pr.bottom() > bounds.bottom() + 1.0
            {
                let clamped_x = pr
                    .left()
                    .clamp(bounds.left(), (bounds.right() - pr.width().min(max_win_w)).max(bounds.left()));
                let clamped_y = pr
                    .top()
                    .clamp(bounds.top(), (bounds.bottom() - pr.height().min(max_win_h)).max(bounds.top()));
                win = win.current_pos(egui::pos2(clamped_x, clamped_y));
            }
        }
        win.show(ctx, |ui| {
                let inner_w = if ui.available_width().is_finite() {
                    ui.available_width().min(rem_w).max(160.0)
                } else {
                    def_w - 28.0
                };
                let inner_h = if ui.available_height().is_finite() {
                    ui.available_height().min(rem_h).max(160.0)
                } else {
                    def_h - 48.0
                };
                let gap = 10.0_f32;
                let max_side = (inner_w - gap - 140.0).max(120.0);
                let side_w = (inner_w * 0.35).clamp(200.0, 310.0).min(max_side);
                let view_w = (inner_w - side_w - gap).max(120.0);

                ui.horizontal_top(|ui| {
                    ui.spacing_mut().item_spacing.x = 0.0;
                    ui.allocate_ui_with_layout(
                        vec2(view_w, inner_h),
                        egui::Layout::top_down(egui::Align::LEFT),
                        |ui| {
                            if self.docking_popup.loading {
                                ui.centered_and_justified(|ui| {
                                    ui.horizontal(|ui| {
                                        ui.spinner();
                                        ui.label(
                                            RichText::new("Loading receptor structure for 3D preview...")
                                                .size(13.0)
                                                .color(pal.ink_secondary),
                                        );
                                    });
                                });
                            } else if let Some(ref structure) = self.docking_popup.structure {
                                let pick = viewers::draw_docking_box_preview(
                                    ui,
                                    pal,
                                    structure,
                                    &mut self.docking_popup.view_state,
                                    &effective_box,
                                );
                                if let Some(picked) = pick.picked_center {
                                    self.docking_popup.center = [
                                        (picked[0] * 10.0).round() / 10.0,
                                        (picked[1] * 10.0).round() / 10.0,
                                        (picked[2] * 10.0).round() / 10.0,
                                    ];
                                    self.docking_popup.box_mode = "manual".to_string();
                                    self.docking_popup.picked_hint = pick.picked_label;
                                }
                            } else {
                                egui::Frame::new()
                                    .fill(pal.bg_input)
                                    .corner_radius(6)
                                    .stroke(Stroke::new(1.0_f32, pal.border))
                                    .show(ui, |ui| {
                                        ui.set_min_size(vec2(
                                            (view_w - 4.0).max(80.0),
                                            (inner_h - 4.0).max(80.0),
                                        ));
                                        ui.centered_and_justified(|ui| {
                                            ui.vertical_centered(|ui| {
                                                ui.add_space(40.0);
                                                ui.label(
                                                    RichText::new("No structure loaded yet")
                                                        .font(semibold_font(14.0))
                                                        .color(pal.ink),
                                                );
                                                ui.add_space(6.0);
                                                ui.label(
                                                    RichText::new(
                                                        self.docking_popup.error.clone().unwrap_or_else(|| {
                                                            "Connect a receptor node or enter a 4-letter PDB ID on the right to preview the search box.".to_string()
                                                        }),
                                                    )
                                                    .size(12.0)
                                                    .color(if self.docking_popup.error.is_some() {
                                                        pal.warn
                                                    } else {
                                                        pal.ink_secondary
                                                    }),
                                                );
                                            });
                                        });
                                    });
                            }
                        },
                    );

                    ui.add_space(gap);

                    ui.allocate_ui_with_layout(
                        vec2(side_w, inner_h),
                        egui::Layout::top_down(egui::Align::LEFT),
                        |ui| {
                            egui::ScrollArea::vertical().show(ui, |ui| {
                                ui.label(
                                    RichText::new("Receptor structure")
                                        .font(semibold_font(12.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(4.0);
                                if !self.docking_popup.source_label.is_empty() {
                                    ui.label(
                                        RichText::new(format!("Loaded: {}", self.docking_popup.source_label))
                                            .size(11.5)
                                            .color(pal.accent_ink),
                                    );
                                    ui.add_space(4.0);
                                }
                                ui.horizontal(|ui| {
                                    ui.label(RichText::new("PDB ID:").size(12.0).color(pal.ink_secondary));
                                    let resp = ui.add(
                                        egui::TextEdit::singleline(&mut self.docking_popup.pdb_input)
                                            .hint_text("e.g. 4HHB")
                                            .desired_width(82.0),
                                    );
                                    let enter = resp.lost_focus()
                                        && ui.input(|i| i.key_pressed(egui::Key::Enter));
                                    if (ui.small_button("Load PDB").clicked() || enter)
                                        && !self.docking_popup.pdb_input.trim().is_empty()
                                    {
                                        fetch_req = Some((
                                            Some(self.docking_popup.pdb_input.trim().to_string()),
                                            None,
                                        ));
                                    }
                                });
                                if !self.docking_popup.path_input.is_empty() {
                                    ui.horizontal(|ui| {
                                        if ui.small_button("Reload local file").clicked() {
                                            fetch_req = Some((
                                                None,
                                                Some(self.docking_popup.path_input.clone()),
                                            ));
                                        }
                                    });
                                }
                                if let Some(ref err) = self.docking_popup.error {
                                    if self.docking_popup.structure.is_some() {
                                        ui.add_space(4.0);
                                        ui.label(RichText::new(err).size(11.0).color(pal.warn));
                                    }
                                }

                                ui.add_space(8.0);
                                ui.separator();
                                ui.add_space(8.0);

                                ui.label(
                                    RichText::new("Search region mode")
                                        .font(semibold_font(12.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(4.0);
                                ui.horizontal_wrapped(|ui| {
                                    for (val, lbl) in [
                                        ("auto_ligand", "Auto Ligand"),
                                        ("whole_protein", "Whole Protein"),
                                        ("manual", "Manual"),
                                    ] {
                                        let active = self.docking_popup.box_mode == val;
                                        if ui.selectable_label(active, lbl).clicked() {
                                            if val == "manual" && !active {
                                                self.docking_popup.center = effective_box.center;
                                            }
                                            self.docking_popup.box_mode = val.to_string();
                                        }
                                    }
                                });

                                ui.add_space(8.0);
                                if self.docking_popup.box_mode == "whole_protein" {
                                    ui.label(
                                        RichText::new("Whole-protein padding (Å)")
                                            .font(semibold_font(12.0))
                                            .color(pal.ink),
                                    );
                                    ui.add(
                                        egui::Slider::new(&mut self.docking_popup.padding, 2.0..=20.0)
                                            .step_by(0.5)
                                            .suffix(" Å"),
                                    );
                                } else {
                                    ui.label(
                                        RichText::new("Box size (Å per axis)")
                                            .font(semibold_font(12.0))
                                            .color(pal.ink),
                                    );
                                    ui.add(
                                        egui::Slider::new(&mut self.docking_popup.box_size, 10.0..=47.0)
                                            .step_by(0.5)
                                            .suffix(" Å"),
                                    );
                                }

                                ui.add_space(8.0);
                                ui.separator();
                                ui.add_space(8.0);

                                ui.label(
                                    RichText::new("Box center (Å)")
                                        .font(semibold_font(12.5))
                                        .color(pal.ink),
                                );
                                let (bmin, bmax) = self
                                    .docking_popup
                                    .structure
                                    .as_ref()
                                    .map(|s| (s.protein_bounds_min, s.protein_bounds_max))
                                    .unwrap_or(([-100.0; 3], [100.0; 3]));
                                let is_manual = self.docking_popup.box_mode == "manual";
                                if !is_manual {
                                    ui.label(
                                        RichText::new("Click any residue/ligand in 3D or drag sliders to switch to Manual.")
                                            .size(11.0)
                                            .color(pal.ink_secondary),
                                    );
                                }
                                ui.add_space(4.0);

                                let mut displayed = effective_box.center;
                                let mut edited = false;
                                for (axis_idx, axis_lbl, axis_col) in [
                                    (0usize, "X", Color32::from_rgb(0xF8, 0x71, 0x71)),
                                    (1usize, "Y", Color32::from_rgb(0x4A, 0xDE, 0x80)),
                                    (2usize, "Z", Color32::from_rgb(0x60, 0xA5, 0xFA)),
                                ] {
                                    let lo = (bmin[axis_idx] - 25.0).min(displayed[axis_idx] - 20.0);
                                    let hi = (bmax[axis_idx] + 25.0).max(displayed[axis_idx] + 20.0);
                                    ui.horizontal(|ui| {
                                        ui.label(RichText::new(axis_lbl).strong().color(axis_col));
                                        let s_resp = ui.add(
                                            egui::Slider::new(&mut displayed[axis_idx], lo..=hi)
                                                .fixed_decimals(2),
                                        );
                                        if s_resp.changed()
                                            && (s_resp.dragged()
                                                || s_resp.lost_focus()
                                                || s_resp.has_focus())
                                        {
                                            edited = true;
                                        }
                                    });
                                }
                                if edited {
                                    self.docking_popup.center = displayed;
                                    self.docking_popup.box_mode = "manual".to_string();
                                }

                                if let Some(ref s) = self.docking_popup.structure {
                                    ui.add_space(6.0);
                                    ui.horizontal_wrapped(|ui| {
                                        if let Some(lc) = s.ligand_centroid {
                                            if ui.small_button("Snap to Ligand").clicked() {
                                                self.docking_popup.center = lc;
                                                self.docking_popup.box_mode = "manual".to_string();
                                            }
                                        }
                                        if ui.small_button("Snap to Protein").clicked() {
                                            self.docking_popup.center = s.centroid;
                                            self.docking_popup.box_mode = "manual".to_string();
                                        }
                                    });
                                }

                                if let Some(ref picked) = self.docking_popup.picked_hint {
                                    ui.add_space(4.0);
                                    ui.label(
                                        RichText::new(format!("Picked: {picked}"))
                                            .size(11.5)
                                            .color(pal.accent_ink),
                                    );
                                }

                                ui.add_space(8.0);
                                egui::Frame::new()
                                    .fill(pal.bg_input)
                                    .corner_radius(6)
                                    .inner_margin(Margin::same(8))
                                    .stroke(Stroke::new(1.0_f32, pal.border))
                                    .show(ui, |ui| {
                                        ui.label(
                                            RichText::new(format!(
                                                "Center: ({:.1}, {:.1}, {:.1}) Å\nSpan: {:.1} × {:.1} × {:.1} Å",
                                                effective_box.center[0],
                                                effective_box.center[1],
                                                effective_box.center[2],
                                                effective_box.size[0],
                                                effective_box.size[1],
                                                effective_box.size[2],
                                            ))
                                            .monospace()
                                            .size(11.5)
                                            .color(pal.ink),
                                        );
                                    });

                                ui.add_space(12.0);
                                ui.horizontal(|ui| {
                                    let apply_btn = egui::Button::new(
                                        RichText::new("Apply to Node")
                                            .font(semibold_font(12.5))
                                            .color(pal.accent_ink),
                                    )
                                    .fill(pal.accent_dim)
                                    .stroke(Stroke::new(1.0_f32, pal.accent));
                                    if ui.add(apply_btn).clicked() {
                                        apply_params = true;
                                    }
                                    if ui.button("Cancel").clicked() {
                                        cancel_clicked = true;
                                    }
                                });
                            });
                        },
                    );
                });
            });

        if let Some((pdb_id, path)) = fetch_req {
            self.spawn_docking_preview_fetch(ctx, pdb_id, path);
        }

        if apply_params {
            if let Some(nid) = self.docking_popup.node_id {
                if let Some(node) = self.snarl.get_node_mut(nid) {
                    node.parameters.insert(
                        "box_mode".to_string(),
                        Value::String(self.docking_popup.box_mode.clone()),
                    );
                    let set_num = |map: &mut serde_json::Map<String, Value>, k: &str, v: f32| {
                        let rounded = ((v as f64) * 100.0).round() / 100.0;
                        if let Some(num) = serde_json::Number::from_f64(rounded) {
                            map.insert(k.to_string(), Value::Number(num));
                        }
                    };
                    set_num(&mut node.parameters, "center_x", effective_box.center[0]);
                    set_num(&mut node.parameters, "center_y", effective_box.center[1]);
                    set_num(&mut node.parameters, "center_z", effective_box.center[2]);
                    set_num(
                        &mut node.parameters,
                        "box_size_angstrom",
                        self.docking_popup.box_size,
                    );
                    set_num(
                        &mut node.parameters,
                        "box_padding_angstrom",
                        self.docking_popup.padding,
                    );
                    self.banner = Some((
                        false,
                        format!(
                            "Updated docking box ({}, center {:.1}, {:.1}, {:.1} Å).",
                            self.docking_popup.box_mode,
                            effective_box.center[0],
                            effective_box.center[1],
                            effective_box.center[2],
                        ),
                    ));
                }
            }
            keep_open = false;
        }
        if cancel_clicked {
            keep_open = false;
        }
        self.docking_popup.open = keep_open;
    }

    fn spawn_bulk_install(&mut self, ctx: &egui::Context, tool_ids: Vec<String>) {
        if tool_ids.is_empty() || self.bulk_install_progress.is_some() || self.busy_tool_id.is_some() {
            return;
        }
        let total = tool_ids.len();
        self.bulk_install_progress = Some((0, total, tool_ids[0].clone()));
        self.banner = Some((
            false,
            format!("Installing {total} isolated tool environment(s)..."),
        ));
        let client = self.client.clone();
        let tx = self.tx.clone();
        let ctx_c = ctx.clone();
        thread::spawn(move || {
            let mut installed_count = 0usize;
            let mut failed: Vec<String> = Vec::new();
            for (idx, tid) in tool_ids.iter().enumerate() {
                let _ = tx.send(WorkerEvent::BulkInstallProgress {
                    done: idx,
                    total,
                    current_tool: tid.clone(),
                    tools: None,
                });
                ctx_c.request_repaint();
                match client.install_tool(tid) {
                    Ok(_) => {
                        installed_count += 1;
                    }
                    Err(err) => {
                        failed.push(format!("{tid} ({err})"));
                    }
                }
                let latest_tools = client.get_tools().ok();
                let _ = tx.send(WorkerEvent::BulkInstallProgress {
                    done: idx + 1,
                    total,
                    current_tool: tid.clone(),
                    tools: latest_tools,
                });
                ctx_c.request_repaint();
            }
            match client.get_tools() {
                Ok(tools) => {
                    let _ = tx.send(WorkerEvent::BulkInstallFinished {
                        installed_count,
                        failed,
                        tools,
                    });
                }
                Err(err) => {
                    let _ = tx.send(WorkerEvent::Error(err));
                }
            }
            ctx_c.request_repaint();
        });
    }

    fn draw_bulk_install_modal(&mut self, ctx: &egui::Context, pal: Palette) {
        if !self.bulk_install_open {
            return;
        }
        let mut keep_open = self.bulk_install_open;
        let mut close_clicked = false;
        let mut start_install: Option<Vec<String>> = None;
        let busy = self.bulk_install_progress.is_some() || self.busy_tool_id.is_some();

        let screen = ctx.input(|i| i.content_rect());
        let win_w = (screen.width() - 48.0).clamp(420.0, 740.0);
        let win_h = (screen.height() - 64.0).clamp(360.0, 620.0);

        egui::Window::new("Bulk Local Tool Installer")
            .id(egui::Id::new("bulk_tool_installer_win"))
            .order(egui::Order::Foreground)
            .open(&mut keep_open)
            .collapsible(false)
            .resizable(true)
            .default_size(vec2(win_w, win_h))
            .anchor(egui::Align2::CENTER_CENTER, Vec2::ZERO)
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .stroke(Stroke::new(1.0_f32, pal.border))
                    .corner_radius(8)
                    .inner_margin(Margin::same(14)),
            )
            .show(ctx, |ui| {
                ui.label(
                    RichText::new("Select multiple or all local tools to install into isolated Pixi/Micromamba environments.")
                        .size(12.5)
                        .color(pal.ink_secondary),
                );
                ui.add_space(8.0);

                ui.horizontal_wrapped(|ui| {
                    ui.add(
                        egui::TextEdit::singleline(&mut self.bulk_install_search)
                            .hint_text("Filter tools or categories...")
                            .desired_width(220.0),
                    );
                    if !self.bulk_install_search.is_empty() && ui.small_button("×").clicked() {
                        self.bulk_install_search.clear();
                    }
                    ui.add_enabled_ui(!busy, |ui| {
                        if ui.button("Select All Missing").clicked() {
                            for tool in &self.tools {
                                if let Some(local) = &tool.manifest.backends.local {
                                    if !tool.installed && local.requirements.db_size_gb < 10.0 {
                                        self.bulk_install_selected.insert(tool.manifest.id.clone());
                                    }
                                }
                            }
                        }
                        if ui.button("Clear").clicked() {
                            self.bulk_install_selected.clear();
                        }
                    });
                });

                let mut total_mb = 0.0_f64;
                let mut total_db_gb = 0.0_f64;
                let mut selected_ids: Vec<String> = Vec::new();
                for tool in &self.tools {
                    if let Some(local) = &tool.manifest.backends.local {
                        if !tool.installed && self.bulk_install_selected.contains(&tool.manifest.id) {
                            selected_ids.push(tool.manifest.id.clone());
                            total_mb += local.requirements.env_size_mb;
                            total_db_gb += local.requirements.db_size_gb;
                        }
                    }
                }

                ui.add_space(6.0);
                let size_summary = if total_db_gb > 0.0 {
                    format!(
                        "Selected: {} tool(s)  |  Est. download: {:.1} GB env + {:.1} GB DB",
                        selected_ids.len(),
                        total_mb / 1024.0,
                        total_db_gb
                    )
                } else {
                    format!(
                        "Selected: {} tool(s)  |  Est. env size: {:.0} MB ({:.2} GB)",
                        selected_ids.len(),
                        total_mb,
                        total_mb / 1024.0
                    )
                };
                ui.label(RichText::new(size_summary).size(12.0).color(pal.ink_secondary));

                if let Some((done, total, ref current_tool)) = self.bulk_install_progress {
                    ui.add_space(6.0);
                    let frac = if total > 0 {
                        (done as f32) / (total as f32)
                    } else {
                        0.0
                    };
                    ui.add(
                        egui::ProgressBar::new(frac)
                            .text(format!("Installing {done}/{total}: {current_tool}"))
                            .animate(false),
                    );
                }

                ui.add_space(8.0);
                ui.separator();
                ui.add_space(6.0);

                let q = self.bulk_install_search.trim().to_ascii_lowercase();
                let mut grouped: BTreeMap<(usize, String, String), Vec<&ToolSummary>> = BTreeMap::new();
                for tool in &self.tools {
                    if tool.manifest.backends.local.is_none() {
                        continue;
                    }
                    let cat_slug = &tool.manifest.category;
                    let cat_label = category_display_name(cat_slug);
                    if !q.is_empty()
                        && !tool.manifest.name.to_ascii_lowercase().contains(&q)
                        && !tool.manifest.id.to_ascii_lowercase().contains(&q)
                        && !cat_label.to_ascii_lowercase().contains(&q)
                    {
                        continue;
                    }
                    grouped
                        .entry((category_sort_rank(cat_slug), cat_label, cat_slug.clone()))
                        .or_default()
                        .push(tool);
                }

                let list_h = (win_h - 210.0).max(160.0);
                egui::ScrollArea::vertical()
                    .max_height(list_h)
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        for ((_, cat_label, _), items) in &grouped {
                            let uninstalled_in_cat: Vec<String> = items
                                .iter()
                                .filter(|t| !t.installed)
                                .map(|t| t.manifest.id.clone())
                                .collect();
                            let mut all_cat_checked = !uninstalled_in_cat.is_empty()
                                && uninstalled_in_cat
                                    .iter()
                                    .all(|id| self.bulk_install_selected.contains(id));

                            ui.horizontal(|ui| {
                                ui.add_enabled_ui(!busy && !uninstalled_in_cat.is_empty(), |ui| {
                                    if ui
                                        .checkbox(
                                            &mut all_cat_checked,
                                            RichText::new(format!(
                                                "{cat_label} ({}/{})",
                                                items.len() - uninstalled_in_cat.len(),
                                                items.len()
                                            ))
                                            .font(semibold_font(13.0))
                                            .color(pal.ink),
                                        )
                                        .changed()
                                    {
                                        if all_cat_checked {
                                            for id in &uninstalled_in_cat {
                                                self.bulk_install_selected.insert(id.clone());
                                            }
                                        } else {
                                            for id in &uninstalled_in_cat {
                                                self.bulk_install_selected.remove(id);
                                            }
                                        }
                                    }
                                });
                            });

                            ui.indent(egui::Id::new(("bulk_cat", cat_label)), |ui| {
                                for tool in items {
                                    let id = &tool.manifest.id;
                                    let local = tool.manifest.backends.local.as_ref();
                                    let size_txt = local
                                        .map(|l| {
                                            if l.requirements.db_size_gb > 0.0 {
                                                format!(
                                                    "{:.0} MB + {:.0} GB DB",
                                                    l.requirements.env_size_mb,
                                                    l.requirements.db_size_gb
                                                )
                                            } else {
                                                format!("{:.0} MB", l.requirements.env_size_mb)
                                            }
                                        })
                                        .unwrap_or_default();
                                    let gpu_txt = local
                                        .map(|l| match l.requirements.gpu.mode.as_str() {
                                            "required" => " [GPU req]",
                                            "optional" => " [GPU opt]",
                                            _ => "",
                                        })
                                        .unwrap_or("");

                                    ui.horizontal(|ui| {
                                        if tool.installed {
                                            let mut checked = true;
                                            ui.add_enabled(
                                                false,
                                                egui::Checkbox::new(&mut checked, &tool.manifest.name),
                                            );
                                            ui.label(
                                                RichText::new("Installed")
                                                    .size(11.5)
                                                    .color(pal.accent_ink),
                                            );
                                        } else {
                                            let mut checked = self.bulk_install_selected.contains(id);
                                            ui.add_enabled_ui(!busy, |ui| {
                                                if ui
                                                    .checkbox(&mut checked, &tool.manifest.name)
                                                    .changed()
                                                {
                                                    if checked {
                                                        self.bulk_install_selected.insert(id.clone());
                                                    } else {
                                                        self.bulk_install_selected.remove(id);
                                                    }
                                                }
                                            });
                                        }
                                        ui.label(
                                            RichText::new(format!("{size_txt}{gpu_txt}"))
                                                .size(11.5)
                                                .color(pal.ink_secondary),
                                        );
                                    });
                                }
                            });
                            ui.add_space(4.0);
                        }
                    });

                ui.add_space(8.0);
                ui.separator();
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    ui.add_enabled_ui(!busy && !selected_ids.is_empty(), |ui| {
                        let btn = egui::Button::new(
                            RichText::new(format!("Install Selected ({})", selected_ids.len()))
                                .color(pal.bg_panel),
                        )
                        .fill(pal.accent);
                        if ui.add(btn).clicked() {
                            start_install = Some(selected_ids.clone());
                        }
                    });
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                });
            });

        if close_clicked {
            keep_open = false;
        }
        self.bulk_install_open = keep_open;
        if let Some(ids) = start_install {
            self.spawn_bulk_install(ctx, ids);
        }
    }

    fn draw_bottom_panel(&mut self, ctx: &egui::Context, pal: Palette) {
        if !self.show_bottom_panel {
            return;
        }
        if self.bottom_tab == BottomTab::Script {
            let sig = graph_signature(&self.snarl);
            if sig != self.last_compiled_sig && self.snarl.node_ids().next().is_some() {
                self.last_compiled_sig = sig;
                let preset = snarl_to_preset(
                    &self.snarl,
                    self.pipeline_meta.clone(),
                    &self.wire_waypoints,
                    &self.canvas_groups,
                );
                self.spawn_compile(ctx.clone(), preset);
            }
        }

        let max_h = (ctx.content_rect().height() * 0.7).max(160.0);
        egui::TopBottomPanel::bottom("bottom_drawer")
            .resizable(true)
            .default_height(220.0)
            .height_range(120.0..=max_h)
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .inner_margin(Margin::same(12))
                    .stroke(Stroke::new(1.0_f32, pal.border)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    if ui
                        .selectable_label(self.bottom_tab == BottomTab::Script, "Compiled script")
                        .clicked()
                    {
                        self.bottom_tab = BottomTab::Script;
                    }
                    if ui
                        .selectable_label(self.bottom_tab == BottomTab::Output, "Run output")
                        .clicked()
                    {
                        self.bottom_tab = BottomTab::Output;
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if icons::icon_button(
                            ui,
                            24.0,
                            Color32::TRANSPARENT,
                            pal.bg_hover,
                            pal.ink_secondary,
                            "Close panel",
                            icons::draw_close,
                        )
                        .clicked()
                        {
                            self.show_bottom_panel = false;
                        }
                        if self.bottom_tab == BottomTab::Script
                            && !self.compiled_script.is_empty()
                            && ui.small_button("Copy script").clicked()
                        {
                            ui.ctx().copy_text(self.compiled_script.clone());
                            self.banner =
                                Some((false, "Copied compiled script to clipboard.".to_string()));
                        }
                    });
                });
                ui.add_space(6.0);
                ui.separator();
                ui.add_space(6.0);

                egui::Frame::new()
                    .fill(pal.bg_input)
                    .corner_radius(6)
                    .inner_margin(Margin::same(10))
                    .show(ui, |ui| {
                        egui::ScrollArea::both().show(ui, |ui| {
                            let text = match self.bottom_tab {
                                BottomTab::Script => {
                                    if self.compiled_script.is_empty() {
                                        "# Add nodes to compile the runnable LocalBiolab Python script."
                                            .to_string()
                                    } else {
                                        self.compiled_script.clone()
                                    }
                                }
                                BottomTab::Output => match &self.run_result {
                                    Some(res) => {
                                        serde_json::to_string_pretty(res).unwrap_or_default()
                                    }
                                    None => {
                                        "Run or dry-run the pipeline to inspect staged outputs."
                                            .to_string()
                                    }
                                },
                            };
                            ui.add(
                                egui::Label::new(
                                    RichText::new(text).monospace().size(12.5).color(pal.ink),
                                )
                                .selectable(true),
                            );
                        });
                    });
            });
    }

    fn draw_port_legend(&self, ctx: &egui::Context, canvas_rect: egui::Rect, pal: Palette) {
        let pos = egui::pos2(canvas_rect.left() + 14.0, canvas_rect.bottom() - 42.0);
        let resp = egui::Area::new(egui::Id::new("port_legend"))
            .order(egui::Order::Foreground)
            .fixed_pos(pos)
            .interactable(false)
            .show(ctx, |ui| {
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .corner_radius(8)
                    .stroke(Stroke::new(1.0_f32, pal.border))
                    .inner_margin(Margin::symmetric(10, 6))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            let items = [
                                (
                                    PinLegendShape::Circle,
                                    Color32::from_rgb(0x3B, 0x82, 0xF6),
                                    "Sequence",
                                ),
                                (
                                    PinLegendShape::Square,
                                    Color32::from_rgb(0x14, 0xB8, 0xA6),
                                    "Alignment",
                                ),
                                (
                                    PinLegendShape::Triangle,
                                    Color32::from_rgb(0xF5, 0x9E, 0x0B),
                                    "Structure",
                                ),
                                (
                                    PinLegendShape::Circle,
                                    Color32::from_rgb(0x94, 0xA3, 0xB8),
                                    "Table",
                                ),
                            ];
                            for (idx, (shape, color, label)) in items.iter().enumerate() {
                                if idx > 0 {
                                    ui.add_space(8.0);
                                }
                                icons::draw_pin_legend_glyph(ui, *shape, *color);
                                ui.label(
                                    RichText::new(*label)
                                        .size(11.5)
                                        .color(pal.ink_secondary),
                                );
                            }
                        });
                    });
            });
        ctx.data_mut(|d| {
            d.insert_temp(
                egui::Id::new("localbiolab_port_legend_rect"),
                resp.response.rect,
            );
        });
    }

    fn draw_canvas_toolbar(&mut self, ctx: &egui::Context, canvas_rect: egui::Rect, pal: Palette) {
        let can_edit = !self.is_running || self.is_paused();
        let can_undo = can_edit && !self.undo_stack.is_empty();
        let can_redo = can_edit && !self.redo_stack.is_empty();
        let has_nodes = self.snarl.node_ids().next().is_some();

        let resp = egui::Area::new(egui::Id::new("canvas_toolbar"))
            .order(egui::Order::Foreground)
            .pivot(egui::Align2::RIGHT_BOTTOM)
            .fixed_pos(egui::pos2(canvas_rect.right() - 14.0, canvas_rect.bottom() - 12.0))
            .show(ctx, |ui| {
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .corner_radius(8)
                    .stroke(Stroke::new(1.0_f32, pal.border))
                    .inner_margin(Margin::symmetric(8, 4))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.spacing_mut().item_spacing.x = 4.0;
                            if ui
                                .add_enabled(can_undo, egui::Button::new("Undo").small())
                                .on_hover_text("Undo graph change (Ctrl+Z)")
                                .clicked()
                            {
                                self.undo_graph();
                            }
                            if ui
                                .add_enabled(can_redo, egui::Button::new("Redo").small())
                                .on_hover_text("Redo graph change (Ctrl+Y / Ctrl+Shift+Z)")
                                .clicked()
                            {
                                self.redo_graph();
                            }
                            ui.separator();
                            if ui
                                .add_enabled(has_nodes, egui::Button::new("Tidy layout").small())
                                .on_hover_text("Arrange pipeline nodes left-to-right by dataflow order")
                                .clicked()
                            {
                                auto_layout_snarl(&mut self.snarl);
                                self.wire_waypoints.clear();
                            }
                            if ui
                                .add_enabled(can_edit, egui::Button::new("+ Segment").small())
                                .on_hover_text("Add a customizable background segment box to group nodes")
                                .clicked()
                            {
                                let (gx, gy, gw, gh) = if let Some(sel) = self.selected_node {
                                    if let Some(info) = self.snarl.get_node_info(sel) {
                                        (
                                            info.pos.x / CRISP_SCALE - 24.0,
                                            info.pos.y / CRISP_SCALE - 42.0,
                                            280.0,
                                            220.0,
                                        )
                                    } else {
                                        (120.0, 120.0, 300.0, 210.0)
                                    }
                                } else {
                                    let inv = if self.last_snarl_transform.scaling.is_finite()
                                        && self.last_snarl_transform.scaling.abs() > 1e-6
                                    {
                                        self.last_snarl_transform.inverse()
                                    } else {
                                        egui::emath::TSTransform::IDENTITY
                                    };
                                    let c = inv * canvas_rect.center();
                                    (
                                        c.x / CRISP_SCALE - 150.0,
                                        c.y / CRISP_SCALE - 105.0,
                                        300.0,
                                        210.0,
                                    )
                                };
                                add_canvas_group(&mut self.canvas_groups, gx, gy, gw, gh, "");
                            }
                        });
                    });
            });
        ctx.data_mut(|d| {
            d.insert_temp(
                egui::Id::new("localbiolab_canvas_toolbar_rect"),
                resp.response.rect,
            );
        });
    }

    fn draw_banner(&mut self, ui: &mut egui::Ui, pal: Palette) {
        if let Some(upd) = self.available_update.clone() {
            if upd.update_available {
                egui::Frame::new()
                    .fill(pal.accent_dim)
                    .stroke(Stroke::new(1.0_f32, pal.accent))
                    .corner_radius(6)
                    .inner_margin(Margin::symmetric(12, 8))
                    .show(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(
                                RichText::new(format!(
                                    "Update available: LocalBiolab v{} (installed: v{})",
                                    upd.latest_version, upd.current_version
                                ))
                                .size(12.5)
                                .strong()
                                .color(pal.accent_ink),
                            );
                            if !upd.download_url.is_empty()
                                && ui.small_button("Download Update").clicked()
                            {
                                if let Err(err) = dialogs::open_url_in_browser(&upd.download_url) {
                                    self.banner = Some((true, err));
                                }
                            }
                            if !upd.release_url.is_empty()
                                && ui.small_button("Release Notes").clicked()
                            {
                                if let Err(err) = dialogs::open_url_in_browser(&upd.release_url) {
                                    self.banner = Some((true, err));
                                }
                            }
                            if ui.small_button("Dismiss").clicked() {
                                self.available_update = None;
                            }
                        });
                    });
            }
        }
        if let Some((is_err, msg)) = self.banner.clone() {
            let (fill, stroke, text_col) = if is_err {
                (pal.banner_err_bg, pal.error, pal.error)
            } else {
                (pal.accent_dim, pal.accent, pal.accent_ink)
            };
            egui::Frame::new()
                .fill(fill)
                .stroke(Stroke::new(1.0_f32, stroke))
                .corner_radius(6)
                .inner_margin(Margin::symmetric(12, 8))
                .show(ui, |ui| {
                    let text_w = (ui.available_width() - 78.0).max(120.0);
                    ui.horizontal_top(|ui| {
                        ui.allocate_ui_with_layout(
                            vec2(text_w, 0.0),
                            Layout::top_down(Align::Min),
                            |ui| {
                                ui.add(
                                    egui::Label::new(
                                        RichText::new(&msg).size(12.5).color(text_col),
                                    )
                                    .wrap(),
                                );
                            },
                        );
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Min), |ui| {
                            if ui.small_button("Dismiss").clicked() {
                                self.banner = None;
                            }
                        });
                    });
                });
        }
    }

    fn draw_status_bar(&self, ctx: &egui::Context, pal: Palette) {
        egui::TopBottomPanel::bottom("status_bar")
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_shell)
                    .inner_margin(Margin::symmetric(14, 6))
                    .stroke(Stroke::new(1.0_f32, pal.border)),
            )
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    let right_reserve = if self.run_status.is_some() { 205.0 } else { 0.0 };
                    let left_w = (ui.available_width() - right_reserve).max(140.0);

                    ui.allocate_ui_with_layout(
                        vec2(left_w, 18.0),
                        Layout::left_to_right(Align::Center),
                        |ui| {
                            if let Some(st) = &self.run_status {
                                if self.is_running && st.state == "paused" {
                                    egui::Frame::new()
                                        .fill(Color32::from_rgb(0x3A, 0x2B, 0x10))
                                        .stroke(Stroke::new(1.0_f32, pal.warn))
                                        .corner_radius(4)
                                        .inner_margin(Margin::symmetric(6, 1))
                                        .show(ui, |ui| {
                                            ui.label(
                                                RichText::new("PAUSED")
                                                    .font(semibold_font(10.5))
                                                    .color(pal.warn),
                                            );
                                        });
                                    ui.label(
                                        RichText::new(&st.message)
                                            .font(semibold_font(12.0))
                                            .color(pal.warn),
                                    );
                                    if !st.detail.is_empty() {
                                        ui.label(
                                            RichText::new("—").size(12.0).color(pal.ink_secondary),
                                        );
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(&st.detail)
                                                    .size(12.0)
                                                    .color(pal.ink_secondary),
                                            )
                                            .truncate(),
                                        );
                                    }
                                } else if self.is_running {
                                    draw_running_dot(ui, 13.0, pal.accent);
                                    ui.label(
                                        RichText::new(&st.message)
                                            .font(semibold_font(12.0))
                                            .color(pal.ink),
                                    );
                                    if !st.detail.is_empty() {
                                        ui.label(
                                            RichText::new("—").size(12.0).color(pal.ink_secondary),
                                        );
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(&st.detail)
                                                    .size(12.0)
                                                    .color(pal.ink_secondary),
                                            )
                                            .truncate(),
                                        );
                                    }
                                } else {
                                    let status_col = if st.state == "failed" {
                                        pal.error
                                    } else {
                                        pal.accent_ink
                                    };
                                    ui.label(
                                        RichText::new(&st.message)
                                            .font(semibold_font(12.0))
                                            .color(status_col),
                                    );
                                }
                            } else {
                                let count = self.snarl.node_ids().count();
                                ui.label(
                                    RichText::new(format!("Ready — {count} node(s) on canvas"))
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                );
                            }
                        },
                    );

                    if let Some(st) = &self.run_status {
                        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                            let secs_total = st.elapsed_s.max(0.0).round() as u64;
                            let mins = secs_total / 60;
                            let secs = secs_total % 60;
                            ui.label(
                                RichText::new(format!("{mins:02}:{secs:02}"))
                                    .size(11.5)
                                    .color(pal.ink_secondary),
                            );

                            let frac = if st.total_steps == 0 {
                                0.0
                            } else if self.is_running && st.completed_steps == 0 {
                                0.08
                            } else {
                                (st.completed_steps as f32 / st.total_steps as f32).clamp(0.0, 1.0)
                            };
                            let fill = if st.state == "failed" {
                                pal.error
                            } else if st.state == "paused" || st.state == "cancelled" {
                                pal.warn
                            } else {
                                pal.accent
                            };
                            ui.add(
                                egui::ProgressBar::new(frac)
                                    .desired_width(140.0)
                                    .desired_height(12.0)
                                    .animate(false)
                                    .fill(fill),
                            );
                        });
                    }
                });
            });
    }

    fn draw_settings_tab(&mut self, ctx: &egui::Context, ui: &mut egui::Ui, pal: Palette) {
        let mut next_theme = self.theme;
        let mut new_pipeline = false;
        let mut open_dialog = false;
        let mut save_default = false;
        let mut save_as = false;
        let mut export_py = false;
        let mut delete_confirmed = false;
        let mut reload_all = false;
        let mut clear_canvas = false;
        let mut toggle_fs = false;

        egui::ScrollArea::vertical().show(ui, |ui| {
            ui.add_space(20.0);
            let avail_w = ui.available_width();
            let card_w = (avail_w - 40.0).clamp(360.0, 720.0);
            let side_pad = ((avail_w - card_w) * 0.5).max(16.0);

            ui.horizontal(|ui| {
                ui.add_space(side_pad);
                ui.allocate_ui_with_layout(
                    vec2(card_w, 0.0),
                    Layout::top_down(Align::Min),
                    |ui| {
                        ui.label(
                            RichText::new("Settings & Pipelines")
                                .font(semibold_font(18.0))
                                .color(pal.ink),
                        );
                        ui.add_space(4.0);
                        ui.label(
                            RichText::new("Manage pipeline files on your PC, workbench appearance, and runtime defaults.")
                                .size(13.0)
                                .color(pal.ink_secondary),
                        );
                        ui.add_space(16.0);

                        // Section 1: Pipeline & Files
                        egui::Frame::new()
                            .fill(pal.bg_panel)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(16))
                            .show(ui, |ui| {
                                ui.set_min_width(card_w - 32.0);
                                ui.label(
                                    RichText::new("Pipeline & Files")
                                        .font(semibold_font(14.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(10.0);

                                ui.label(
                                    RichText::new("Pipeline name")
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                );
                                ui.add_space(4.0);
                                ui.add(
                                    egui::TextEdit::singleline(&mut self.pipeline_meta.name)
                                        .desired_width(f32::INFINITY),
                                );
                                ui.add_space(10.0);

                                ui.label(
                                    RichText::new("Description")
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                );
                                ui.add_space(4.0);
                                ui.add(
                                    egui::TextEdit::multiline(&mut self.pipeline_meta.description)
                                        .desired_rows(3)
                                        .desired_width(f32::INFINITY),
                                );
                                ui.add_space(12.0);

                                let active_loc = match &self.active_file_path {
                                    Some(p) => format!("Active file: {}", p.display()),
                                    None => "Active file: unsaved or starter preset".to_string(),
                                };
                                ui.label(
                                    RichText::new(active_loc)
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                );
                                if let Some(dir) = dialogs::user_pipelines_dir() {
                                    ui.label(
                                        RichText::new(format!(
                                            "PC pipelines folder: {}",
                                            dir.display()
                                        ))
                                        .size(11.5)
                                        .color(pal.ink_secondary),
                                    );
                                }
                                ui.add_space(12.0);

                                ui.horizontal_wrapped(|ui| {
                                    if ui.button("Create new pipeline").clicked() {
                                        new_pipeline = true;
                                    }
                                    if ui.button("Open existing pipeline...").clicked() {
                                        open_dialog = true;
                                    }
                                    if ui.button("Save pipeline").clicked() {
                                        save_default = true;
                                    }
                                    if ui.button("Save pipeline as...").clicked() {
                                        save_as = true;
                                    }
                                    if ui.button("Export Python script...").clicked() {
                                        export_py = true;
                                    }
                                    if self.active_file_path.is_some() {
                                        if !self.confirm_delete_pipeline
                                            && ui
                                                .button(
                                                    RichText::new("Delete pipeline")
                                                        .color(pal.error),
                                                )
                                                .clicked()
                                        {
                                            self.confirm_delete_pipeline = true;
                                        }
                                    } else {
                                        ui.add_enabled(
                                            false,
                                            egui::Button::new("Delete pipeline"),
                                        )
                                        .on_disabled_hover_text(
                                            "Only saved pipelines on your PC can be deleted (starter presets are built-in).",
                                        );
                                    }
                                });

                                if self.confirm_delete_pipeline {
                                    if let Some(path) = &self.active_file_path {
                                        let fname = path
                                            .file_name()
                                            .and_then(|s| s.to_str())
                                            .unwrap_or("this pipeline");
                                        ui.add_space(10.0);
                                        egui::Frame::new()
                                            .fill(pal.banner_err_bg)
                                            .stroke(Stroke::new(1.0_f32, pal.error))
                                            .corner_radius(6)
                                            .inner_margin(Margin::symmetric(10, 8))
                                            .show(ui, |ui| {
                                                ui.horizontal_wrapped(|ui| {
                                                    ui.label(
                                                        RichText::new(format!(
                                                            "Delete {fname} from your PC?"
                                                        ))
                                                        .size(12.5)
                                                        .color(pal.error),
                                                    );
                                                    if ui
                                                        .button(
                                                            RichText::new("Confirm delete")
                                                                .color(pal.error),
                                                        )
                                                        .clicked()
                                                    {
                                                        delete_confirmed = true;
                                                    }
                                                    if ui.button("Cancel").clicked() {
                                                        self.confirm_delete_pipeline = false;
                                                    }
                                                });
                                            });
                                    }
                                }
                            });

                        ui.add_space(16.0);

                        // Section 2: Output & Storage Folder
                        let mut apply_runs_dir = false;
                        let mut pick_runs_dir = false;
                        let mut open_runs_dir = false;
                        let mut reset_runs_dir = false;
                        egui::Frame::new()
                            .fill(pal.bg_panel)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(16))
                            .show(ui, |ui| {
                                ui.set_min_width(card_w - 32.0);
                                ui.label(
                                    RichText::new("Output & Storage Folder")
                                        .font(semibold_font(14.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(6.0);
                                ui.label(
                                    RichText::new("Where pipeline run outputs (sequences, alignments, tables, structures) are saved.")
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                );
                                ui.add_space(8.0);
                                ui.add(
                                    egui::TextEdit::singleline(&mut self.runs_dir_input)
                                        .hint_text("Default workspace runs folder")
                                        .desired_width(f32::INFINITY),
                                );
                                if !self.default_runs_dir.is_empty() {
                                    ui.add_space(4.0);
                                    ui.label(
                                        RichText::new(format!("Default: {}", self.default_runs_dir))
                                            .size(11.5)
                                            .color(pal.ink_secondary),
                                    );
                                }
                                ui.add_space(10.0);
                                ui.horizontal_wrapped(|ui| {
                                    if ui.button("Open folder").clicked() {
                                        open_runs_dir = true;
                                    }
                                    if ui.button("Change folder...").clicked() {
                                        pick_runs_dir = true;
                                    }
                                    if ui.button("Apply path").clicked() {
                                        apply_runs_dir = true;
                                    }
                                    if !self.default_runs_dir.is_empty()
                                        && self.runs_dir != self.default_runs_dir
                                        && ui.button("Reset default").clicked()
                                    {
                                        reset_runs_dir = true;
                                    }
                                });
                            });
                        if open_runs_dir {
                            let target = if self.runs_dir.is_empty() {
                                &self.default_runs_dir
                            } else {
                                &self.runs_dir
                            };
                            if let Err(err) = dialogs::open_folder_in_explorer(target) {
                                self.banner = Some((true, err));
                            }
                        }
                        if pick_runs_dir {
                            self.spawn_pick_runs_dir(ctx.clone());
                        }
                        if apply_runs_dir {
                            let raw = self.runs_dir_input.trim().to_string();
                            self.spawn_change_runs_dir(ctx.clone(), raw);
                        }
                        if reset_runs_dir {
                            self.spawn_change_runs_dir(ctx.clone(), String::new());
                        }

                        ui.add_space(16.0);

                        // Section 3: Compute & CPU Cores
                        let max_cores = self
                            .hardware
                            .as_ref()
                            .map(|h| h.cpu_cores.max(1))
                            .unwrap_or(16);
                        let mut core_setting_to_save: Option<Option<u32>> = None;
                        let mut apply_cores_to_pipeline = false;
                        egui::Frame::new()
                            .fill(pal.bg_panel)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(16))
                            .show(ui, |ui| {
                                ui.set_min_width(card_w - 32.0);
                                ui.label(
                                    RichText::new("Compute & CPU Cores")
                                        .font(semibold_font(14.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(6.0);
                                ui.label(
                                    RichText::new("Set a predetermined CPU core count for all multi-threaded local tools when adding nodes or loading presets.")
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                );
                                ui.add_space(8.0);
                                let mut use_fixed = self.default_cpu_cores.is_some();
                                if ui
                                    .checkbox(
                                        &mut use_fixed,
                                        "Use a predetermined number of CPU cores for multi-threaded tools",
                                    )
                                    .changed()
                                {
                                    if use_fixed {
                                        let clamped = self.default_cpu_cores_draft.clamp(1, max_cores);
                                        self.default_cpu_cores_draft = clamped;
                                        self.default_cpu_cores = Some(clamped);
                                        core_setting_to_save = Some(Some(clamped));
                                    } else {
                                        self.default_cpu_cores = None;
                                        core_setting_to_save = Some(None);
                                    }
                                }

                                if self.default_cpu_cores.is_some() {
                                    ui.add_space(8.0);
                                    self.default_cpu_cores_draft =
                                        self.default_cpu_cores_draft.clamp(1, max_cores);
                                    ui.horizontal_wrapped(|ui| {
                                        let slider_resp = ui.add(
                                            egui::Slider::new(
                                                &mut self.default_cpu_cores_draft,
                                                1..=max_cores,
                                            )
                                            .show_value(false),
                                        );
                                        if slider_resp.drag_stopped() {
                                            let c = self.default_cpu_cores_draft;
                                            self.default_cpu_cores = Some(c);
                                            core_setting_to_save = Some(Some(c));
                                        }
                                        ui.label(
                                            RichText::new(format!(
                                                "{} of {} cores",
                                                self.default_cpu_cores_draft, max_cores
                                            ))
                                            .size(12.5)
                                            .color(pal.ink),
                                        );
                                        if ui.button("Save default").clicked() {
                                            let c = self.default_cpu_cores_draft;
                                            self.default_cpu_cores = Some(c);
                                            core_setting_to_save = Some(Some(c));
                                        }
                                        if ui
                                            .button("Apply to all nodes in current pipeline")
                                            .clicked()
                                        {
                                            apply_cores_to_pipeline = true;
                                        }
                                    });
                                }
                            });
                        if let Some(target_cores) = core_setting_to_save {
                            self.spawn_set_execution_resources(
                                ctx.clone(),
                                target_cores,
                                self.default_ram_gb,
                            );
                        }
                        if apply_cores_to_pipeline {
                            self.default_cpu_cores = Some(self.default_cpu_cores_draft.clamp(1, max_cores));
                            let updated = self.apply_global_cores_to_snarl();
                            let target = self.default_cpu_cores.unwrap_or(1);
                            self.banner = Some((
                                false,
                                format!(
                                    "Applied {target} CPU cores to {updated} multi-threaded node(s) in current pipeline."
                                ),
                            ));
                        }

                        ui.add_space(16.0);

                        // Section 4: Appearance
                        egui::Frame::new()
                            .fill(pal.bg_panel)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(16))
                            .show(ui, |ui| {
                                ui.set_min_width(card_w - 32.0);
                                ui.label(
                                    RichText::new("Appearance")
                                        .font(semibold_font(14.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(8.0);
                                ui.horizontal(|ui| {
                                    if ui
                                        .selectable_label(
                                            self.theme == ThemeMode::Dark,
                                            "Dark (Obsidian Bio-Bench)",
                                        )
                                        .clicked()
                                    {
                                        next_theme = ThemeMode::Dark;
                                    }
                                    if ui
                                        .selectable_label(
                                            self.theme == ThemeMode::Light,
                                            "Light (Daylight Bio-Bench)",
                                        )
                                        .clicked()
                                    {
                                        next_theme = ThemeMode::Light;
                                    }
                                });
                            });

                        ui.add_space(16.0);

                        // Section 3: Workspace & View
                        egui::Frame::new()
                            .fill(pal.bg_panel)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(16))
                            .show(ui, |ui| {
                                ui.set_min_width(card_w - 32.0);
                                ui.label(
                                    RichText::new("Workspace & View")
                                        .font(semibold_font(14.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(8.0);
                                if ui
                                    .checkbox(
                                        &mut self.show_all_descriptions,
                                        "Show all tool descriptions in left sidebar",
                                    )
                                    .changed()
                                    && !self.show_all_descriptions
                                {
                                    self.expanded_tool_ids.clear();
                                }
                                ui.checkbox(
                                    &mut self.show_bottom_panel,
                                    "Show Script & output drawer in Workbench",
                                );
                                ui.add_space(10.0);
                                ui.horizontal_wrapped(|ui| {
                                    let is_fs =
                                        ctx.input(|i| i.viewport().fullscreen.unwrap_or(false));
                                    let fs_lbl = if is_fs {
                                        "Exit fullscreen (F11)"
                                    } else {
                                        "Toggle fullscreen (F11)"
                                    };
                                    if ui.button(fs_lbl).clicked() {
                                        toggle_fs = true;
                                    }
                                    if ui.button("Clear canvas").clicked() {
                                        clear_canvas = true;
                                    }
                                    if ui.button("Reload tools & PC pipelines").clicked() {
                                        reload_all = true;
                                    }
                                    if ui.button("Bulk Tool Installer...").clicked() {
                                        self.bulk_install_open = true;
                                    }
                                });
                            });

                        ui.add_space(16.0);

                        // Section 4: System & Environment
                        egui::Frame::new()
                            .fill(pal.bg_panel)
                            .stroke(Stroke::new(1.0_f32, pal.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(16))
                            .show(ui, |ui| {
                                ui.set_min_width(card_w - 32.0);
                                ui.label(
                                    RichText::new("System & Environment")
                                        .font(semibold_font(14.5))
                                        .color(pal.ink),
                                );
                                ui.add_space(8.0);
                                if let Some(hw) = &self.hardware {
                                    let ram_kind = if hw.is_wsl2 { "WSL2 RAM" } else { "RAM" };
                                    ui.label(
                                        RichText::new(format!(
                                            "OS: {}  |  CPU: {} cores  |  Memory: {:.1} GB {}",
                                            hw.os_name, hw.cpu_cores, hw.ram_gb, ram_kind
                                        ))
                                        .size(12.5)
                                        .color(pal.ink),
                                    );
                                    if let Some(gpu) = &hw.gpu_name {
                                        ui.label(
                                            RichText::new(format!(
                                                "GPU: {} ({:.1} GB VRAM)",
                                                gpu, hw.gpu_vram_gb
                                            ))
                                            .size(12.5)
                                            .color(pal.ink_secondary),
                                        );
                                    }
                                    let env_info = hw
                                        .env_backend
                                        .as_deref()
                                        .unwrap_or("none detected");
                                    ui.label(
                                        RichText::new(format!(
                                            "Isolated env manager: {}  |  Free disk: {:.1} GB",
                                            env_info, hw.free_disk_gb
                                        ))
                                        .size(12.0)
                                        .color(pal.ink_secondary),
                                    );
                                    if let Some(note) = &hw.ram_note {
                                        ui.add_space(6.0);
                                        ui.label(
                                            RichText::new(note).size(11.5).color(pal.ink_secondary),
                                        );
                                    }
                                } else {
                                    ui.label(
                                        RichText::new("Detecting host hardware...")
                                            .size(12.5)
                                            .color(pal.ink_secondary),
                                    );
                                }
                            });
                        ui.add_space(24.0);
                    },
                );
            });
        });

        self.set_theme(ctx, next_theme);
        if new_pipeline {
            self.create_new_pipeline();
        }
        if open_dialog {
            self.spawn_open_pipeline_dialog(ctx.clone());
        }
        if save_default {
            self.spawn_save_pipeline(ctx.clone(), false);
        }
        if save_as {
            self.spawn_save_pipeline(ctx.clone(), true);
        }
        if export_py {
            self.spawn_export_script(ctx.clone());
        }
        if delete_confirmed {
            self.confirm_delete_pipeline = false;
            if let Some(path) = self.active_file_path.clone() {
                let rm_res = match std::fs::remove_file(&path) {
                    Ok(()) => Ok(()),
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
                    Err(e) => Err(format!("Could not delete {}: {e}", path.display())),
                };
                match rm_res {
                    Ok(()) => {
                        self.pipelines
                            .retain(|p| p.source_path.as_ref() != Some(&path));
                        if !self.pipelines.is_empty() {
                            self.load_pipeline_index(0);
                            self.active_tab = AppTab::Settings;
                        } else {
                            self.create_new_pipeline();
                            self.active_tab = AppTab::Settings;
                        }
                        self.banner = Some((false, format!("Deleted {}.", path.display())));
                    }
                    Err(err) => {
                        self.banner = Some((true, err));
                    }
                }
            }
        }
        if reload_all {
            self.spawn_initial_load(ctx.clone());
            self.banner = Some((false, "Reloading tools and PC pipelines...".to_string()));
        }
        if clear_canvas {
            self.snarl = Snarl::new();
            self.snarl_epoch += 1;
            self.selected_node = None;
            self.last_compiled_sig.clear();
            self.compiled_script.clear();
            self.run_result = None;
            self.run_status = None;
            self.banner = Some((false, "Canvas cleared.".to_string()));
        }
        if toggle_fs {
            let is_fs = ctx.input(|i| i.viewport().fullscreen.unwrap_or(false));
            ctx.send_viewport_cmd(egui::ViewportCommand::Fullscreen(!is_fs));
        }
    }

    fn draw_results_runs_panel(&mut self, ctx: &egui::Context, pal: Palette) {
        let mut load_target: Option<(String, String)> = None;
        let mut refresh_clicked = false;
        let mut open_folder_target: Option<String> = None;

        egui::SidePanel::left("results_explorer_panel")
            .resizable(true)
            .default_width(310.0)
            .width_range(230.0..=520.0)
            .frame(
                egui::Frame::new()
                    .fill(pal.bg_panel)
                    .inner_margin(Margin::same(10))
                    .stroke(Stroke::new(1.0_f32, pal.border)),
            )
            .show(ctx, |ui| {
                let panel_w = if ui.available_width().is_finite() {
                    ui.available_width().clamp(180.0, 520.0)
                } else {
                    280.0
                };
                // Never allow inner widgets to request wider than the current panel width.
                ui.set_max_width(panel_w);

                ui.allocate_ui_with_layout(
                    vec2(panel_w, 24.0),
                    Layout::left_to_right(Align::Center),
                    |ui| {
                        ui.label(
                            RichText::new("Runs & Outputs")
                                .font(semibold_font(13.5))
                                .color(pal.ink),
                        );
                        ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                            ui.spacing_mut().item_spacing.x = 4.0;
                            if ui
                                .small_button("Folder")
                                .on_hover_text("Open selected run folder in system file manager")
                                .clicked()
                            {
                                let active_dir = self
                                    .selected_run_id
                                    .as_deref()
                                    .and_then(|rid| {
                                        self.run_history.iter().find(|r| r.run_id == rid)
                                    })
                                    .map(|r| r.run_dir.clone())
                                    .unwrap_or_else(|| self.runs_dir.clone());
                                open_folder_target = Some(active_dir);
                            }
                            if ui
                                .small_button("Refresh")
                                .on_hover_text("Rescan output directory for pipeline runs")
                                .clicked()
                            {
                                refresh_clicked = true;
                            }
                        });
                    },
                );
                ui.add_space(6.0);
                ui.separator();
                ui.add_space(6.0);

                if self.run_history.is_empty() {
                    ui.add(
                        egui::Label::new(
                            RichText::new(
                                "No saved runs yet. Execute a pipeline in Workbench to browse step folders and output files here.",
                            )
                            .size(12.0)
                            .color(pal.ink_secondary),
                        )
                        .wrap(),
                    );
                    return;
                }

                // Leave 12px clearance for the vertical scrollbar so min_rect never ratchets wider.
                let row_w = (panel_w - 12.0).max(160.0);
                let guide_stroke = Stroke::new(1.0_f32, pal.border_strong);

                egui::ScrollArea::vertical()
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        ui.spacing_mut().item_spacing.y = 0.0;

                        for entry in &self.run_history {
                            let is_selected_run =
                                self.selected_run_id.as_deref() == Some(&entry.run_id);
                            let is_run_expanded = self.expanded_runs.contains(&entry.run_id);

                            let mut grouped: Vec<(&str, Vec<&_>)> = Vec::new();
                            for f in &entry.files {
                                if let Some((_, bucket)) = grouped
                                    .iter_mut()
                                    .find(|(nid, _)| *nid == f.node_id.as_str())
                                {
                                    bucket.push(f);
                                } else {
                                    grouped.push((f.node_id.as_str(), vec![f]));
                                }
                            }

                            // 1. Run Header Row (Tier 1)
                            let (run_rect, run_resp) =
                                ui.allocate_exact_size(vec2(row_w, 42.0), egui::Sense::click());
                            if run_resp.hovered() {
                                ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
                            }
                            let p = ui.painter_at(run_rect);
                            let run_bg = if run_resp.hovered() {
                                pal.bg_hover
                            } else if is_selected_run {
                                pal.bg_surface
                            } else {
                                pal.bg_input
                            };
                            let run_border = if is_selected_run {
                                Stroke::new(1.0_f32, pal.accent.gamma_multiply(0.65))
                            } else {
                                Stroke::new(1.0_f32, pal.border)
                            };
                            p.rect(
                                run_rect,
                                6.0,
                                run_bg,
                                run_border,
                                egui::StrokeKind::Inside,
                            );

                            let chev_rect = egui::Rect::from_min_size(
                                egui::pos2(run_rect.left() + 7.0, run_rect.top() + 7.0),
                                vec2(12.0, 12.0),
                            );
                            icons::draw_chevron_at(&p, chev_rect, is_run_expanded, pal.ink_secondary);

                            let badge_reserve = if entry.dry_run { 54.0 } else { 8.0 };
                            let title_font = semibold_font(12.5);
                            let title_max_w = (run_rect.width() - 26.0 - badge_reserve).max(40.0);
                            let fitted_title =
                                fit_text_to_px(&p, &entry.pipeline, &title_font, title_max_w);
                            p.text(
                                egui::pos2(run_rect.left() + 23.0, run_rect.top() + 6.0),
                                egui::Align2::LEFT_TOP,
                                fitted_title,
                                title_font,
                                pal.ink,
                            );

                            if entry.dry_run {
                                let tag_rect = egui::Rect::from_min_size(
                                    egui::pos2(run_rect.right() - 50.0, run_rect.top() + 6.0),
                                    vec2(43.0, 15.0),
                                );
                                p.rect(
                                    tag_rect,
                                    4.0,
                                    pal.bg_panel,
                                    Stroke::new(1.0_f32, pal.border_strong),
                                    egui::StrokeKind::Inside,
                                );
                                p.text(
                                    tag_rect.center(),
                                    egui::Align2::CENTER_CENTER,
                                    "dry-run",
                                    FontId::proportional(9.5),
                                    pal.ink_secondary,
                                );
                            }

                            let meta_text = format!(
                                "{}  ·  {} folder{} · {} file{}",
                                format_run_timestamp(&entry.run_id),
                                grouped.len(),
                                if grouped.len() == 1 { "" } else { "s" },
                                entry.files.len(),
                                if entry.files.len() == 1 { "" } else { "s" },
                            );
                            let meta_font = FontId::proportional(10.5);
                            let fitted_meta = fit_text_to_px(
                                &p,
                                &meta_text,
                                &meta_font,
                                (run_rect.width() - 28.0).max(40.0),
                            );
                            p.text(
                                egui::pos2(run_rect.left() + 23.0, run_rect.top() + 24.0),
                                egui::Align2::LEFT_TOP,
                                fitted_meta,
                                meta_font,
                                pal.ink_secondary,
                            );

                            if run_resp.clicked() {
                                self.selected_run_id = Some(entry.run_id.clone());
                                if is_run_expanded {
                                    self.expanded_runs.remove(&entry.run_id);
                                } else {
                                    self.expanded_runs.insert(entry.run_id.clone());
                                    for (nid, _) in &grouped {
                                        self.expanded_result_nodes
                                            .insert((entry.run_id.clone(), (*nid).to_string()));
                                    }
                                    if !entry.files.iter().any(|f| {
                                        self.selected_file_rel.as_deref() == Some(&f.rel_path)
                                    }) {
                                        if let Some(first) = entry.files.first() {
                                            load_target = Some((
                                                entry.run_id.clone(),
                                                first.rel_path.clone(),
                                            ));
                                        } else {
                                            self.selected_file_rel = None;
                                            self.file_preview = None;
                                            self.structure_preview = None;
                                            self.alignment_preview = None;
                                            self.viewer_error = None;
                                        }
                                    }
                                }
                            }

                            // 2. Step Folders & Contained Output Files (Tiers 2 & 3)
                            if is_run_expanded && !grouped.is_empty() {
                                ui.add_space(2.0);
                                let num_groups = grouped.len();

                                for (g_idx, (node_id, node_files)) in grouped.into_iter().enumerate()
                                {
                                    let is_last_group = g_idx + 1 == num_groups;
                                    let node_key = (entry.run_id.clone(), node_id.to_string());
                                    let is_node_open =
                                        self.expanded_result_nodes.contains(&node_key);
                                    let has_active_child = is_selected_run
                                        && node_files.iter().any(|f| {
                                            self.selected_file_rel.as_deref() == Some(&f.rel_path)
                                        });

                                    let (f_rect, f_resp) = ui.allocate_exact_size(
                                        vec2(row_w, 26.0),
                                        egui::Sense::click(),
                                    );
                                    if f_resp.hovered() {
                                        ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
                                    }
                                    let fp = ui.painter_at(f_rect);
                                    let trunk_x = f_rect.left() + 11.0;
                                    let mid_y = f_rect.center().y;

                                    // Outer run tree trunk guide
                                    let trunk_bottom = if is_last_group && !is_node_open {
                                        mid_y
                                    } else {
                                        f_rect.bottom()
                                    };
                                    fp.line_segment(
                                        [
                                            egui::pos2(trunk_x, f_rect.top()),
                                            egui::pos2(trunk_x, trunk_bottom),
                                        ],
                                        guide_stroke,
                                    );
                                    fp.line_segment(
                                        [
                                            egui::pos2(trunk_x, mid_y),
                                            egui::pos2(trunk_x + 7.0, mid_y),
                                        ],
                                        guide_stroke,
                                    );

                                    let folder_hit = egui::Rect::from_min_max(
                                        egui::pos2(trunk_x + 8.0, f_rect.top() + 1.0),
                                        egui::pos2(f_rect.right(), f_rect.bottom() - 1.0),
                                    );
                                    if f_resp.hovered() {
                                        fp.rect_filled(folder_hit, 4.0, pal.bg_hover);
                                    }

                                    let n_chev = egui::Rect::from_center_size(
                                        egui::pos2(folder_hit.left() + 7.0, mid_y),
                                        vec2(10.0, 10.0),
                                    );
                                    icons::draw_chevron_at(
                                        &fp,
                                        n_chev,
                                        is_node_open,
                                        pal.ink_secondary,
                                    );

                                    let folder_icon_rect = egui::Rect::from_center_size(
                                        egui::pos2(folder_hit.left() + 21.0, mid_y),
                                        vec2(14.0, 13.0),
                                    );
                                    let folder_col = if has_active_child {
                                        pal.accent_ink
                                    } else if is_node_open {
                                        Color32::from_rgb(0xF5, 0x9E, 0x0B)
                                    } else {
                                        pal.ink_secondary
                                    };
                                    icons::draw_folder(
                                        &fp,
                                        folder_icon_rect,
                                        is_node_open,
                                        folder_col,
                                    );

                                    let count_str = format!("{}", node_files.len());
                                    let count_font = FontId::proportional(10.5);
                                    fp.text(
                                        egui::pos2(folder_hit.right() - 6.0, mid_y),
                                        egui::Align2::RIGHT_CENTER,
                                        &count_str,
                                        count_font,
                                        pal.ink_secondary,
                                    );

                                    let step_title = format!("{}. {}", g_idx + 1, node_id);
                                    let step_font = semibold_font(12.0);
                                    let step_max_w = (folder_hit.width() - 52.0).max(36.0);
                                    let fitted_step =
                                        fit_text_to_px(&fp, &step_title, &step_font, step_max_w);
                                    fp.text(
                                        egui::pos2(folder_hit.left() + 32.0, mid_y),
                                        egui::Align2::LEFT_CENTER,
                                        fitted_step,
                                        step_font,
                                        if has_active_child {
                                            pal.ink
                                        } else {
                                            pal.node_port_ink
                                        },
                                    );

                                    if f_resp.clicked() {
                                        if is_node_open {
                                            self.expanded_result_nodes.remove(&node_key);
                                        } else {
                                            self.expanded_result_nodes.insert(node_key);
                                        }
                                    }

                                    // 3. Contained Output Files under this Step Folder
                                    if is_node_open {
                                        let num_files = node_files.len();
                                        for (f_idx, f) in node_files.into_iter().enumerate() {
                                            let is_last_file = f_idx + 1 == num_files;
                                            let is_active_file = is_selected_run
                                                && self.selected_file_rel.as_deref()
                                                    == Some(&f.rel_path);

                                            let (item_rect, item_resp) = ui.allocate_exact_size(
                                                vec2(row_w, 26.0),
                                                egui::Sense::click(),
                                            );
                                            if item_resp.hovered() {
                                                ui.ctx().set_cursor_icon(CursorIcon::PointingHand);
                                            }
                                            let ip = ui.painter_at(item_rect);
                                            let item_mid_y = item_rect.center().y;
                                            let sub_trunk_x = item_rect.left() + 33.0;

                                            // Keep outer Run trunk alive if more folders follow
                                            if !is_last_group {
                                                ip.line_segment(
                                                    [
                                                        egui::pos2(trunk_x, item_rect.top()),
                                                        egui::pos2(trunk_x, item_rect.bottom()),
                                                    ],
                                                    guide_stroke,
                                                );
                                            }

                                            // Folder vertical sub-rail + └─ / ├─ connector
                                            let sub_bottom = if is_last_file {
                                                item_mid_y
                                            } else {
                                                item_rect.bottom()
                                            };
                                            ip.line_segment(
                                                [
                                                    egui::pos2(sub_trunk_x, item_rect.top()),
                                                    egui::pos2(sub_trunk_x, sub_bottom),
                                                ],
                                                guide_stroke,
                                            );
                                            ip.line_segment(
                                                [
                                                    egui::pos2(sub_trunk_x, item_mid_y),
                                                    egui::pos2(sub_trunk_x + 8.0, item_mid_y),
                                                ],
                                                guide_stroke,
                                            );

                                            let file_box = egui::Rect::from_min_max(
                                                egui::pos2(sub_trunk_x + 10.0, item_rect.top() + 1.0),
                                                egui::pos2(
                                                    item_rect.right(),
                                                    item_rect.bottom() - 1.0,
                                                ),
                                            );
                                            if is_active_file {
                                                ip.rect(
                                                    file_box,
                                                    5.0,
                                                    pal.accent_dim,
                                                    Stroke::new(1.0_f32, pal.accent),
                                                    egui::StrokeKind::Inside,
                                                );
                                            } else if item_resp.hovered() {
                                                ip.rect_filled(file_box, 5.0, pal.bg_hover);
                                            }

                                            let (badge_txt, badge_col) =
                                                file_kind_badge(&f.filename);
                                            let doc_rect = egui::Rect::from_center_size(
                                                egui::pos2(file_box.left() + 10.0, item_mid_y),
                                                vec2(12.0, 14.0),
                                            );
                                            icons::draw_file_doc(&ip, doc_rect, badge_col);

                                            let size_txt = format_bytes(f.size_bytes);
                                            let size_font = FontId::proportional(10.0);
                                            let size_galley = ip.layout_no_wrap(
                                                size_txt.clone(),
                                                size_font.clone(),
                                                pal.ink_secondary,
                                            );
                                            let size_w = size_galley.size().x;
                                            ip.text(
                                                egui::pos2(file_box.right() - 6.0, item_mid_y),
                                                egui::Align2::RIGHT_CENTER,
                                                size_txt,
                                                size_font,
                                                pal.ink_secondary,
                                            );

                                            let fname_font = if is_active_file {
                                                semibold_font(11.5)
                                            } else {
                                                FontId::proportional(11.5)
                                            };
                                            let fname_max_w =
                                                (file_box.width() - 28.0 - size_w - 8.0).max(32.0);
                                            let fitted_fname = fit_text_to_px(
                                                &ip,
                                                &f.filename,
                                                &fname_font,
                                                fname_max_w,
                                            );
                                            ip.text(
                                                egui::pos2(file_box.left() + 20.0, item_mid_y),
                                                egui::Align2::LEFT_CENTER,
                                                fitted_fname,
                                                fname_font,
                                                if is_active_file {
                                                    pal.accent_ink
                                                } else {
                                                    pal.ink
                                                },
                                            );

                                            let clicked = item_resp
                                                .on_hover_text(format!(
                                                    "{} ({badge_txt})\nFolder: {node_id}\nPort: {}\nSize: {}",
                                                    f.filename,
                                                    f.port,
                                                    format_bytes(f.size_bytes),
                                                ))
                                                .clicked();
                                            if clicked {
                                                load_target = Some((
                                                    entry.run_id.clone(),
                                                    f.rel_path.clone(),
                                                ));
                                            }
                                        }
                                    }
                                }
                            }
                            ui.add_space(8.0);
                        }
                    });
            });

        if refresh_clicked {
            self.spawn_refresh_history(ctx.clone());
        }
        if let Some(dir) = open_folder_target {
            if !dir.is_empty() {
                if let Err(err) = dialogs::open_folder_in_explorer(&dir) {
                    self.banner = Some((true, err));
                }
            }
        }
        if let Some((rid, rel)) = load_target {
            self.spawn_load_preview(ctx.clone(), rid, rel);
        }
    }

    fn draw_results_preview(
        &mut self,
        ctx: &egui::Context,
        frame: Option<&eframe::Frame>,
        ui: &mut egui::Ui,
        pal: Palette,
    ) {
        let mut copy_text: Option<String> = None;
        let mut save_req: Option<(String, String, String)> = None;
        let mut export_req: Option<(String, String)> = None;
        let mut open_dir: Option<String> = None;

        let active_run = self
            .selected_run_id
            .as_deref()
            .and_then(|rid| self.run_history.iter().find(|r| r.run_id == rid));
        let active_file_meta = active_run.and_then(|r| {
            self.selected_file_rel
                .as_deref()
                .and_then(|rel| r.files.iter().find(|f| f.rel_path == rel))
        });

        egui::Frame::new()
            .fill(pal.bg_panel)
            .stroke(Stroke::new(1.0_f32, pal.border))
            .corner_radius(8)
            .inner_margin(Margin::same(14))
            .show(ui, |ui| {
                let avail_outer = ui.available_size();
                ui.set_min_size(vec2(
                    if avail_outer.x.is_finite() {
                        avail_outer.x.max(0.0)
                    } else {
                        0.0
                    },
                    if avail_outer.y.is_finite() {
                        avail_outer.y.max(0.0)
                    } else {
                        0.0
                    },
                ));
                if self.loading_preview {
                    ui.horizontal(|ui| {
                        draw_running_dot(ui, 15.0, pal.accent);
                        ui.label(
                            RichText::new("Loading output file...")
                                .size(13.0)
                                .color(pal.ink_secondary),
                        );
                    });
                    return;
                }

                let Some(preview) = &self.file_preview else {
                    ui.label(
                        RichText::new("Select a pipeline run and output file on the left to inspect results.")
                            .size(13.5)
                            .color(pal.ink_secondary),
                    );
                    return;
                };

                let viewer_kind = classify_result_file(&preview.filename);
                let bio_summary = match viewer_kind {
                    ResultViewerKind::Alignment => {
                        if let Some(a) = &self.alignment_preview {
                            Some(format!(
                                "{} sequences · {} cols",
                                a.total_sequences, a.total_columns
                            ))
                        } else {
                            Some("Sequence alignment".to_string())
                        }
                    }
                    ResultViewerKind::Structure => {
                        if let Some(s) = &self.structure_preview {
                            let base = if s.chains.is_empty() {
                                format!(
                                    "{} heavy atoms · {} bonds",
                                    s.ligands.len(),
                                    s.bonds.len()
                                )
                            } else {
                                format!("{} chains · {} residues", s.chains.len(), s.residue_count)
                            };
                            let vol = s
                                .surface_mesh
                                .as_ref()
                                .map(|m| m.volume_a3)
                                .unwrap_or_else(|| self.structure_view.cached_volume());
                            if s.surface_area_a2 > 0.0 && vol > 0.0 {
                                Some(format!(
                                    "{base} · ~{:.0} Å² · ~{:.0} Å³",
                                    s.surface_area_a2, vol
                                ))
                            } else if s.surface_area_a2 > 0.0 {
                                Some(format!("{base} · ~{:.0} Å² surface", s.surface_area_a2))
                            } else {
                                Some(base)
                            }
                        } else {
                            Some("3D structure".to_string())
                        }
                    }
                    ResultViewerKind::Image => self
                        .image_preview
                        .as_ref()
                        .map(|(w, h, _)| format!("{w} × {h} px")),
                    ResultViewerKind::Table => {
                        let row_count = preview
                            .content
                            .lines()
                            .filter(|l| !l.trim().is_empty())
                            .count()
                            .saturating_sub(1);
                        Some(format!("{row_count} row(s)"))
                    }
                    ResultViewerKind::Json => {
                        if let Ok(serde_json::Value::Object(map)) =
                            serde_json::from_str::<serde_json::Value>(&preview.content)
                        {
                            Some(format!("{} field(s)", map.len()))
                        } else {
                            Some("JSON summary".to_string())
                        }
                    }
                    ResultViewerKind::GenBank => Some("GenBank annotated construct".to_string()),
                    ResultViewerKind::Sam => {
                        let reads = preview
                            .content
                            .lines()
                            .filter(|l| !l.trim().is_empty() && !l.starts_with('@'))
                            .count();
                        Some(format!("{reads} alignment(s)"))
                    }
                    ResultViewerKind::Fastq => {
                        let reads = preview.content.lines().count() / 4;
                        Some(format!("{reads} read(s)"))
                    }
                    ResultViewerKind::Html => Some("Interactive HTML report".to_string()),
                    ResultViewerKind::RawOnly => None,
                };

                // Row 1: Filename, folder/port origin, size, and biological summary badge
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = vec2(8.0, 4.0);
                    ui.label(
                        RichText::new(&preview.filename)
                            .font(semibold_font(15.0))
                            .color(pal.ink),
                    );
                    if let Some(meta) = active_file_meta {
                        ui.label(
                            RichText::new(format!("{} / {}", meta.node_id, meta.port))
                                .size(12.0)
                                .color(pal.ink_secondary),
                        );
                    }
                    ui.label(
                        RichText::new(format_bytes(preview.size_bytes))
                            .size(12.0)
                            .color(pal.ink_secondary),
                    );
                    if let Some(sum) = bio_summary {
                        egui::Frame::new()
                            .fill(pal.accent_dim)
                            .corner_radius(6)
                            .inner_margin(Margin::symmetric(6, 2))
                            .show(ui, |ui| {
                                ui.label(RichText::new(sum).size(11.0).color(pal.accent_ink));
                            });
                    }
                });

                ui.add_space(6.0);

                // Row 2: View mode tabs (left) + file actions (right; stacks cleanly below if narrow)
                let ctrl_avail_w = if ui.available_width().is_finite() {
                    ui.available_width().max(120.0)
                } else {
                    520.0
                };
                let has_cons = self.conservation_preview.is_some();
                let has_dca_map = !has_cons
                    && viewer_kind == ResultViewerKind::Table
                    && viewers::is_dca_couplings_tsv(&preview.filename, &preview.content);
                let has_volcano = !has_cons
                    && !has_dca_map
                    && viewer_kind == ResultViewerKind::Table
                    && viewers::is_differential_expression_tsv(&preview.filename, &preview.content);
                let has_hist = !has_cons
                    && !has_dca_map
                    && !has_volcano
                    && viewer_kind == ResultViewerKind::Table
                    && viewers::is_length_distribution_tsv(&preview.filename, &preview.content);
                let has_plot_script = viewer_kind == ResultViewerKind::Image
                    && self.companion_plot_script.is_some();
                let draw_mode_tabs = |ui: &mut egui::Ui,
                                      mode: &mut ResultViewMode,
                                      has_plot: bool,
                                      is_dca: bool,
                                      is_volcano: bool,
                                      is_hist: bool,
                                      has_script: bool| match viewer_kind {
                    ResultViewerKind::Structure => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "3D Viewer");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::Alignment => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "Alignment");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::GenBank => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "GenBank Map");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::Sam => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "Read Alignments");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::Fastq => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "FASTQ QC");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::Html => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "HTML Report");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw HTML");
                    }
                    ResultViewerKind::Image => {
                        if has_script {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Figure");
                            ui.selectable_value(mode, ResultViewMode::Raw, "Python Script (.py)");
                        } else {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Image");
                        }
                    }
                    ResultViewerKind::Table => {
                        if has_plot {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Plot");
                            ui.selectable_value(mode, ResultViewMode::Table, "Table");
                        } else if is_dca {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Contact Map");
                            ui.selectable_value(mode, ResultViewMode::Table, "Table");
                        } else if is_volcano {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Volcano Plot");
                            ui.selectable_value(mode, ResultViewMode::Table, "Table");
                        } else if is_hist {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Histogram");
                            ui.selectable_value(mode, ResultViewMode::Table, "Table");
                        } else {
                            ui.selectable_value(mode, ResultViewMode::Formatted, "Table");
                        }
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::Json => {
                        ui.selectable_value(mode, ResultViewMode::Formatted, "Summary");
                        ui.selectable_value(mode, ResultViewMode::Raw, "Raw text");
                    }
                    ResultViewerKind::RawOnly => {}
                };

                if ctrl_avail_w >= 490.0 {
                    ui.allocate_ui_with_layout(
                        vec2(ctrl_avail_w, 24.0),
                        Layout::left_to_right(Align::Center),
                        |ui| {
                            draw_mode_tabs(
                                ui,
                                &mut self.result_view_mode,
                                has_cons,
                                has_dca_map,
                                has_volcano,
                                has_hist,
                                has_plot_script,
                            );
                            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                                if let Some(run) = active_run {
                                    if ui.small_button("Open run folder").clicked() {
                                        open_dir = Some(run.run_dir.clone());
                                    }
                                }
                                if ui.small_button("Save copy...").clicked() {
                                    if let (Some(rid), Some(rel)) =
                                        (&self.selected_run_id, &self.selected_file_rel)
                                    {
                                        save_req = Some((
                                            rid.clone(),
                                            rel.clone(),
                                            preview.filename.clone(),
                                        ));
                                    }
                                }
                                if viewer_kind == ResultViewerKind::Image {
                                    if let Some(svg_rel) = &self.companion_svg_rel {
                                        if ui.small_button("Save SVG...").clicked() {
                                            if let Some(rid) = &self.selected_run_id {
                                                let svg_name = std::path::Path::new(svg_rel)
                                                    .file_name()
                                                    .and_then(|s| s.to_str())
                                                    .unwrap_or("figure.svg")
                                                    .to_string();
                                                save_req = Some((
                                                    rid.clone(),
                                                    svg_rel.clone(),
                                                    svg_name,
                                                ));
                                            }
                                        }
                                    }
                                    if let Some((s_name, s_code)) = &self.companion_plot_script {
                                        if ui.small_button("Save Script (.py)...").clicked() {
                                            export_req = Some((s_name.clone(), s_code.clone()));
                                        }
                                    }
                                }
                                if ui.small_button("Copy").clicked() {
                                    if viewer_kind == ResultViewerKind::Image {
                                        if let Some((_, s_code)) = &self.companion_plot_script {
                                            copy_text = Some(s_code.clone());
                                        }
                                    } else {
                                        copy_text = Some(preview.content.clone());
                                    }
                                }
                            });
                        },
                    );
                } else {
                    ui.horizontal_wrapped(|ui| {
                        draw_mode_tabs(
                            ui,
                            &mut self.result_view_mode,
                            has_cons,
                            has_dca_map,
                            has_volcano,
                            has_hist,
                            has_plot_script,
                        );
                    });
                    ui.add_space(4.0);
                    ui.horizontal_wrapped(|ui| {
                        if ui.small_button("Copy").clicked() {
                            if viewer_kind == ResultViewerKind::Image {
                                if let Some((_, s_code)) = &self.companion_plot_script {
                                    copy_text = Some(s_code.clone());
                                }
                            } else {
                                copy_text = Some(preview.content.clone());
                            }
                        }
                        if ui.small_button("Save copy...").clicked() {
                            if let (Some(rid), Some(rel)) =
                                (&self.selected_run_id, &self.selected_file_rel)
                            {
                                save_req =
                                    Some((rid.clone(), rel.clone(), preview.filename.clone()));
                            }
                        }
                        if viewer_kind == ResultViewerKind::Image {
                            if let Some(svg_rel) = &self.companion_svg_rel {
                                if ui.small_button("Save SVG...").clicked() {
                                    if let Some(rid) = &self.selected_run_id {
                                        let svg_name = std::path::Path::new(svg_rel)
                                            .file_name()
                                            .and_then(|s| s.to_str())
                                            .unwrap_or("figure.svg")
                                            .to_string();
                                        save_req =
                                            Some((rid.clone(), svg_rel.clone(), svg_name));
                                    }
                                }
                            }
                            if let Some((s_name, s_code)) = &self.companion_plot_script {
                                if ui.small_button("Save Script (.py)...").clicked() {
                                    export_req = Some((s_name.clone(), s_code.clone()));
                                }
                            }
                        }
                        if let Some(run) = active_run {
                            if ui.small_button("Open run folder").clicked() {
                                open_dir = Some(run.run_dir.clone());
                            }
                        }
                    });
                }

                let show_raw = self.result_view_mode == ResultViewMode::Raw
                    || viewer_kind == ResultViewerKind::RawOnly;
                let has_formatted_widget = !show_raw
                    && ((viewer_kind == ResultViewerKind::Structure
                        && (self.result_view_mode == ResultViewMode::Formatted
                            || self.structure_preview.is_some()))
                        || (viewer_kind == ResultViewerKind::Alignment
                            && self.alignment_preview.is_some())
                        || (viewer_kind == ResultViewerKind::Image
                            && self.image_preview.is_some())
                        || (viewer_kind == ResultViewerKind::Html
                            && self.result_view_mode == ResultViewMode::Formatted));

                if preview.truncated && (!has_formatted_widget) {
                    ui.add_space(6.0);
                    ui.label(
                        RichText::new(format!(
                            "Showing preview of {} — use 'Save copy...' or 'Open run folder' for the complete file.",
                            format_bytes(preview.size_bytes)
                        ))
                        .size(11.5)
                        .color(pal.warn),
                    );
                }
                if !show_raw {
                    if let Some(err) = &self.viewer_error {
                        ui.add_space(4.0);
                        ui.label(
                            RichText::new(format!("Viewer fallback to raw text: {err}"))
                                .size(11.5)
                                .color(pal.warn),
                        );
                    }
                }

                ui.add_space(8.0);
                ui.separator();
                ui.add_space(8.0);

                if !show_raw
                    && viewer_kind == ResultViewerKind::Structure
                    && (self.result_view_mode == ResultViewMode::Formatted
                        || self.structure_preview.is_some())
                {
                    let mut embedded_shown = false;
                    if self.result_view_mode == ResultViewMode::Formatted {
                        if let (Some(rid), Some(rel)) = (
                            self.selected_run_id.as_deref(),
                            self.selected_file_rel.as_deref(),
                        ) {
                            let avail = ui.available_size();
                            let vw = if avail.x.is_finite() {
                                avail.x.max(80.0)
                            } else {
                                640.0
                            };
                            let vh = if avail.y.is_finite() {
                                avail.y.max(80.0)
                            } else {
                                420.0
                            };
                            let next_rect =
                                egui::Rect::from_min_size(ui.cursor().min, vec2(vw, vh));
                            let viewport_rect = ctx.input(|i| i.content_rect());
                            let popup_open = egui::Popup::is_any_open(ctx) || self.bulk_install_open;
                            if self.structure_webview.show(
                                ctx,
                                frame,
                                next_rect,
                                viewport_rect,
                                ctx.pixels_per_point(),
                                rid,
                                rel,
                                pal.is_dark,
                                popup_open,
                            ) == WebViewSlot::Active
                            {
                                let (alloc_rect, _) =
                                    ui.allocate_exact_size(vec2(vw, vh), egui::Sense::hover());
                                ui.painter().rect(
                                    alloc_rect,
                                    6.0,
                                    pal.bg_input,
                                    Stroke::new(1.0_f32, pal.border),
                                    egui::StrokeKind::Inside,
                                );
                                embedded_shown = true;
                            }
                        }
                    }
                    if !embedded_shown {
                        if let Some(struct_data) = &self.structure_preview {
                            viewers::draw_structure_viewer(
                                ui,
                                pal,
                                struct_data,
                                &mut self.structure_view,
                            );
                        }
                    }
                } else if !show_raw
                    && viewer_kind == ResultViewerKind::Alignment
                    && self.alignment_preview.is_some()
                {
                    if let Some(align_data) = &self.alignment_preview {
                        if viewers::draw_alignment_viewer(
                            ui,
                            pal,
                            align_data,
                            &mut self.alignment_view,
                        ) {
                            self.result_view_mode = ResultViewMode::Raw;
                        }
                    }
                } else if viewer_kind == ResultViewerKind::Image {
                    if self.result_view_mode == ResultViewMode::Raw {
                        if let Some((s_name, s_code)) = &self.companion_plot_script {
                            ui.horizontal_wrapped(|ui| {
                                ui.spacing_mut().item_spacing = vec2(8.0, 4.0);
                                ui.label(
                                    RichText::new(format!(
                                        "Standalone Python script ({s_name}) — run inside this node output folder with: python {s_name}"
                                    ))
                                    .size(11.5)
                                    .color(pal.ink_secondary),
                                );
                                if ui.small_button("Copy Script").clicked() {
                                    copy_text = Some(s_code.clone());
                                }
                                if ui.small_button("Save Script (.py)...").clicked() {
                                    export_req = Some((s_name.clone(), s_code.clone()));
                                }
                            });
                            ui.add_space(6.0);
                            egui::Frame::new()
                                .fill(pal.bg_input)
                                .corner_radius(6)
                                .inner_margin(Margin::same(10))
                                .show(ui, |ui| {
                                    egui::ScrollArea::both()
                                        .auto_shrink([false, false])
                                        .show(ui, |ui| {
                                            ui.add(
                                                egui::Label::new(
                                                    RichText::new(s_code)
                                                        .monospace()
                                                        .size(12.0)
                                                        .color(pal.ink),
                                                )
                                                .selectable(true),
                                            );
                                        });
                                });
                        } else {
                            ui.label(
                                RichText::new("No companion plot reproduction script found for this image.")
                                    .size(12.0)
                                    .color(pal.ink_secondary),
                            );
                        }
                    } else if let Some((iw, ih, tex)) = &self.image_preview {
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = vec2(6.0, 4.0);
                            ui.label(RichText::new("Zoom:").size(11.5).color(pal.ink_secondary));
                            for &(lbl, z) in &[
                                ("Fit", 0.0_f32),
                                ("100%", 1.0_f32),
                                ("150%", 1.5_f32),
                                ("200%", 2.0_f32),
                            ] {
                                let active = (self.image_zoom - z).abs() < 1e-3;
                                if ui.selectable_label(active, lbl).clicked() {
                                    self.image_zoom = z;
                                }
                            }
                        });
                        ui.add_space(6.0);
                        egui::Frame::new()
                            .fill(pal.bg_input)
                            .corner_radius(6)
                            .inner_margin(Margin::same(10))
                            .show(ui, |ui| {
                                let avail = ui.available_size();
                                let max_w = if avail.x.is_finite() { avail.x.max(120.0) } else { 640.0 };
                                let max_h = if avail.y.is_finite() { avail.y.max(120.0) } else { 420.0 };
                                if self.image_zoom <= 0.0 {
                                    let scale = (max_w / (*iw as f32).max(1.0))
                                        .min(max_h / (*ih as f32).max(1.0))
                                        .min(1.5);
                                    let draw_size = vec2((*iw as f32) * scale, (*ih as f32) * scale);
                                    ui.centered_and_justified(|ui| {
                                        ui.add(egui::Image::new(egui::load::SizedTexture::new(
                                            tex.id(),
                                            draw_size,
                                        )));
                                    });
                                } else {
                                    let draw_size = vec2(
                                        (*iw as f32) * self.image_zoom,
                                        (*ih as f32) * self.image_zoom,
                                    );
                                    egui::ScrollArea::both()
                                        .auto_shrink([false, false])
                                        .max_height(max_h)
                                        .show(ui, |ui| {
                                            ui.add(egui::Image::new(egui::load::SizedTexture::new(
                                                tex.id(),
                                                draw_size,
                                            )));
                                        });
                                }
                            });
                    } else {
                        ui.label(
                            RichText::new("Unable to render PNG preview — use 'Save copy...' or 'Open run folder'.")
                                .size(12.5)
                                .color(pal.ink_secondary),
                        );
                    }
                } else if !show_raw && viewer_kind == ResultViewerKind::Html {
                    let mut html_shown = false;
                    if let (Some(rid), Some(rel)) = (
                        self.selected_run_id.as_deref(),
                        self.selected_file_rel.as_deref(),
                    ) {
                        let avail = ui.available_size();
                        let vw = if avail.x.is_finite() { avail.x.max(80.0) } else { 640.0 };
                        let vh = if avail.y.is_finite() { avail.y.max(80.0) } else { 420.0 };
                        let next_rect = egui::Rect::from_min_size(ui.cursor().min, vec2(vw, vh));
                        let viewport_rect = ctx.input(|i| i.content_rect());
                        let popup_open = egui::Popup::is_any_open(ctx) || self.bulk_install_open;
                        if self.structure_webview.show_html_report(
                            ctx,
                            frame,
                            next_rect,
                            viewport_rect,
                            ctx.pixels_per_point(),
                            rid,
                            rel,
                            pal.is_dark,
                            popup_open,
                        ) == WebViewSlot::Active
                        {
                            let (alloc_rect, _) =
                                ui.allocate_exact_size(vec2(vw, vh), egui::Sense::hover());
                            ui.painter().rect(
                                alloc_rect,
                                6.0,
                                pal.bg_input,
                                Stroke::new(1.0_f32, pal.border),
                                egui::StrokeKind::Inside,
                            );
                            html_shown = true;
                        }
                    }
                    if !html_shown {
                        ui.label(
                            RichText::new("Embedded HTML WebView unavailable here — use 'Open run folder' or switch to 'Raw HTML'.")
                                .size(12.5)
                                .color(pal.ink_secondary),
                        );
                    }
                } else if !show_raw
                    && viewer_kind == ResultViewerKind::Json
                    && self.result_view_mode == ResultViewMode::Formatted
                {
                    viewers::draw_json_summary_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw
                    && viewer_kind == ResultViewerKind::Table
                    && self.result_view_mode == ResultViewMode::Formatted
                    && self.conservation_preview.is_some()
                {
                    if let Some(rows) = &self.conservation_preview {
                        export_req = viewers::draw_conservation_viewer(
                            ui,
                            pal,
                            rows,
                            &mut self.conservation_view,
                        );
                    }
                } else if !show_raw
                    && viewer_kind == ResultViewerKind::Table
                    && self.result_view_mode == ResultViewMode::Formatted
                    && has_dca_map
                {
                    export_req = viewers::draw_dca_contact_map(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw
                    && viewer_kind == ResultViewerKind::Table
                    && self.result_view_mode == ResultViewMode::Formatted
                    && has_volcano
                {
                    export_req = viewers::draw_volcano_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw
                    && viewer_kind == ResultViewerKind::Table
                    && self.result_view_mode == ResultViewMode::Formatted
                    && has_hist
                {
                    export_req = viewers::draw_length_histogram_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw && viewer_kind == ResultViewerKind::Table {
                    export_req = viewers::draw_table_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw && viewer_kind == ResultViewerKind::GenBank {
                    viewers::draw_genbank_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw && viewer_kind == ResultViewerKind::Sam {
                    viewers::draw_sam_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else if !show_raw && viewer_kind == ResultViewerKind::Fastq {
                    viewers::draw_fastq_viewer(
                        ui,
                        pal,
                        &preview.filename,
                        &preview.content,
                        &mut self.table_view,
                    );
                } else {
                    egui::Frame::new()
                        .fill(pal.bg_input)
                        .corner_radius(6)
                        .inner_margin(Margin::same(10))
                        .show(ui, |ui| {
                            let avail_inner = ui.available_size();
                            ui.set_min_size(vec2(
                                if avail_inner.x.is_finite() {
                                    avail_inner.x.max(0.0)
                                } else {
                                    0.0
                                },
                                if avail_inner.y.is_finite() {
                                    avail_inner.y.max(0.0)
                                } else {
                                    0.0
                                },
                            ));
                            egui::ScrollArea::both()
                                .auto_shrink([false, false])
                                .show(ui, |ui| {
                                    ui.add(
                                        egui::Label::new(
                                            RichText::new(&preview.content)
                                                .monospace()
                                                .size(12.0)
                                                .color(pal.ink),
                                        )
                                        .selectable(true),
                                    );
                                });
                        });
                }
            });

        if let Some(txt) = copy_text {
            ctx.copy_text(txt);
            self.banner = Some((false, "Copied output preview to clipboard.".to_string()));
        }
        if let Some(dir) = open_dir {
            if let Err(err) = dialogs::open_folder_in_explorer(&dir) {
                self.banner = Some((true, err));
            }
        }
        if let Some((rid, rel, fname)) = save_req {
            self.spawn_save_output_copy(ctx.clone(), rid, rel, fname);
        }
        if let Some((fname, content)) = export_req {
            self.spawn_save_text_file(ctx.clone(), fname, content);
        }
    }
}

impl eframe::App for LocalBiolabApp {
    fn clear_color(&self, _visuals: &egui::Visuals) -> [f32; 4] {
        let pal = Palette::for_mode(self.theme);
        egui::Rgba::from(pal.bg_canvas).to_array()
    }

    fn update(&mut self, ctx: &egui::Context, frame: &mut eframe::Frame) {
        self.structure_webview.begin_frame();
        self.poll_events(ctx);

        // Flush all double/triple swapchain backbuffers whenever switching tabs or resizing the OS window
        // so an older Workbench frame never flashes from a stale backbuffer.
        if self.active_tab != self.last_rendered_tab {
            self.last_rendered_tab = self.active_tab;
            self.swapchain_flush_frames = 4;
        }
        let cur_screen = ctx.input(|i| i.content_rect().size());
        if cur_screen.x.is_finite()
            && cur_screen.y.is_finite()
            && (cur_screen - self.last_screen_size).length_sq() > 0.25
        {
            self.last_screen_size = cur_screen;
            self.swapchain_flush_frames = self.swapchain_flush_frames.max(2);
        }

        if ctx.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::F11)) {
            let is_fs = ctx.input(|i| i.viewport().fullscreen.unwrap_or(false));
            ctx.send_viewport_cmd(egui::ViewportCommand::Fullscreen(!is_fs));
        }

        let pal = Palette::for_mode(self.theme);
        if !self.initial_loaded {
            self.draw_startup_screen(ctx, pal);
            self.structure_webview.end_frame();
            if self.swapchain_flush_frames > 0 {
                self.swapchain_flush_frames -= 1;
                ctx.request_repaint();
            }
            return;
        }
        self.draw_topbar(ctx, pal);
        self.draw_status_bar(ctx, pal);

        match self.active_tab {
            AppTab::Workbench => {
                self.draw_tools_panel(ctx, pal);
                self.draw_inspector_panel(ctx, pal);
                self.draw_bottom_panel(ctx, pal);
            }
            AppTab::Results => {
                self.draw_results_runs_panel(ctx, pal);
            }
            AppTab::Settings => {}
        }

        let mut canvas_rect = egui::Rect::NOTHING;
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(pal.bg_canvas))
            .show(ctx, |ui| {
                canvas_rect = ui.max_rect();
                self.draw_banner(ui, pal);

                match self.active_tab {
                    AppTab::Workbench => {
                        let canvas_modal_open = self.bulk_install_open
                            || self.docking_popup.open
                            || self.run_resources_open
                            || egui::Popup::is_any_open(ctx);
                        ctx.data_mut(|d| {
                            d.insert_temp(
                                egui::Id::new("localbiolab_canvas_modal_open"),
                                canvas_modal_open,
                            );
                        });
                        let snarl_id = egui::Id::new(("localbiolab_snarl", self.snarl_epoch));
                        let mut viewer = BioViewer::new(
                            snarl_id,
                            pal,
                            &self.tools,
                            self.hardware.as_ref(),
                            self.default_cpu_cores,
                            &mut self.selected_node,
                            &mut self.banner,
                            &mut self.next_node_counter,
                            &mut self.wire_waypoints,
                            &mut self.canvas_groups,
                        );
                        SnarlWidget::new()
                            .id(snarl_id)
                            .style(self.snarl_style.clone())
                            .show(&mut self.snarl, &mut viewer, ui);
                        self.last_snarl_transform = viewer.finish_routed_wires(ctx, &mut self.snarl);
                    }
                    AppTab::Results => {
                        self.draw_results_preview(ctx, Some(frame), ui, pal);
                    }
                    AppTab::Settings => {
                        self.draw_settings_tab(ctx, ui, pal);
                    }
                }
            });

        if self.active_tab == AppTab::Workbench && !ctx.wants_keyboard_input() {
            let mut do_undo = false;
            let mut do_redo = false;
            let mut do_save = false;
            let mut do_dup = false;
            let mut do_del = false;
            ctx.input_mut(|i| {
                let shift_cmd = egui::Modifiers {
                    shift: true,
                    ..egui::Modifiers::COMMAND
                };
                if i.consume_key(shift_cmd, egui::Key::Z)
                    || i.consume_key(egui::Modifiers::COMMAND, egui::Key::Y)
                {
                    do_redo = true;
                } else if i.consume_key(egui::Modifiers::COMMAND, egui::Key::Z) {
                    do_undo = true;
                } else if i.consume_key(egui::Modifiers::COMMAND, egui::Key::S) {
                    do_save = true;
                } else if i.consume_key(egui::Modifiers::COMMAND, egui::Key::D) {
                    do_dup = true;
                } else if i.consume_key(egui::Modifiers::NONE, egui::Key::Delete)
                    || i.consume_key(egui::Modifiers::NONE, egui::Key::Backspace)
                {
                    do_del = true;
                }
            });
            if do_undo {
                self.undo_graph();
            }
            if do_redo {
                self.redo_graph();
            }
            if do_save {
                self.spawn_save_pipeline(ctx.clone(), self.active_file_path.is_none());
            }
            if do_dup {
                self.duplicate_selected_node();
            }
            if do_del {
                self.delete_selected_node();
            }
        }

        if self.active_tab == AppTab::Workbench && canvas_rect.height() > 80.0 {
            self.draw_port_legend(ctx, canvas_rect, pal);
            self.draw_canvas_toolbar(ctx, canvas_rect, pal);
        }
        self.handle_palette_tool_drag_and_drop(ctx, canvas_rect, pal);
        self.record_undo_checkpoint(ctx);
        self.draw_run_resources_popover(ctx, pal);
        self.draw_docking_box_popup(ctx, pal);
        self.draw_bulk_install_modal(ctx, pal);
        self.structure_webview.end_frame();
        if !self.structure_webview.is_visible()
            && ctx.wants_keyboard_input()
            && ctx.input(|i| i.pointer.any_pressed())
        {
            self.structure_webview.restore_host_focus();
        }
        if self.swapchain_flush_frames > 0 {
            self.swapchain_flush_frames -= 1;
            ctx.request_repaint();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::models::{RunOutputFile, StructureLigand};

    fn test_app_with_results(pal: Palette) -> LocalBiolabApp {
        let (tx, rx) = mpsc::channel();
        let mut expanded_runs = BTreeSet::new();
        expanded_runs.insert("20261125-trine".to_string());
        let mut expanded_result_nodes = BTreeSet::new();
        expanded_result_nodes.insert((
            "20261125-trine".to_string(),
            "autodock-gpu-1".to_string(),
        ));
        let ligands: Vec<StructureLigand> = (0..17)
            .map(|i| StructureLigand {
                chain: "L".to_string(),
                res_name: "LIG".to_string(),
                atom: format!("C{}", i + 1),
                element: if i % 4 == 0 { "N" } else { "C" }.to_string(),
                x: (i as f32) * 1.1,
                y: ((i % 3) as f32) * 0.9,
                z: ((i % 2) as f32) * 0.7,
            })
            .collect();
        let bonds: Vec<[usize; 2]> = (0..18).map(|i| [i % 16, (i + 1) % 17]).collect();

        LocalBiolabApp {
            _sidecar: SharedSidecar::noop(),
            client: ApiClient::default(),
            tx,
            rx,
            theme: ThemeMode::Dark,
            active_tab: AppTab::Results,
            hardware: None,
            tools: Vec::new(),
            pipelines: Vec::new(),
            active_pipeline_idx: None,
            active_file_path: None,
            pipeline_meta: PresetMetadata {
                name: "Trine SOP".to_string(),
                description: "Test".to_string(),
                author: None,
            },
            snarl: Snarl::new(),
            snarl_style: build_snarl_style(pal),
            snarl_epoch: 1,
            last_snarl_transform: egui::emath::TSTransform::IDENTITY,
            selected_node: None,
            next_node_counter: 1,
            dragging_palette_tool: None,
            wire_waypoints: HashMap::new(),
            canvas_groups: Vec::new(),
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
            last_undo_snapshot: None,
            show_all_descriptions: false,
            show_inspector_help: false,
            expanded_tool_ids: HashSet::new(),
            tool_search: String::new(),
            collapsed_categories: HashSet::new(),
            busy_tool_id: None,
            install_queue: VecDeque::new(),
            bulk_install_open: false,
            bulk_install_selected: BTreeSet::new(),
            bulk_install_search: String::new(),
            bulk_install_progress: None,
            is_running: false,
            stop_requested: false,
            stop_sent_job_id: None,
            confirm_delete_pipeline: false,
            show_bottom_panel: false,
            bottom_tab: BottomTab::Script,
            compiled_script: String::new(),
            last_compiled_sig: String::new(),
            run_result: None,
            run_status: None,
            runs_dir: String::new(),
            default_runs_dir: String::new(),
            runs_dir_input: String::new(),
            default_cpu_cores: None,
            default_cpu_cores_draft: 4,
            default_ram_gb: None,
            default_ram_gb_draft: 8.0,
            run_resources_open: false,
            run_split_rect: None,
            run_history: vec![RunHistoryEntry {
                run_id: "20261125-trine".to_string(),
                pipeline: "Trine SOP with a Very Long Pipeline Title".to_string(),
                dry_run: true,
                run_dir: "/tmp/trine".to_string(),
                files: vec![
                    RunOutputFile {
                        node_id: "autodock-gpu-1".to_string(),
                        port: "top_ligand_pose".to_string(),
                        filename: "top_pose.sdf".to_string(),
                        rel_path: "autodock-gpu-1/top_pose.sdf".to_string(),
                        size_bytes: 2048,
                    },
                    RunOutputFile {
                        node_id: "cyscore-1".to_string(),
                        port: "affinity_tsv".to_string(),
                        filename: "scores.tsv".to_string(),
                        rel_path: "cyscore-1/scores.tsv".to_string(),
                        size_bytes: 512,
                    },
                ],
            }],
            expanded_runs,
            expanded_result_nodes,
            selected_run_id: Some("20261125-trine".to_string()),
            selected_file_rel: Some("autodock-gpu-1/top_pose.sdf".to_string()),
            file_preview: Some(RunFilePreview {
                run_id: "20261125-trine".to_string(),
                rel_path: "autodock-gpu-1/top_pose.sdf".to_string(),
                filename: "top_pose.sdf".to_string(),
                size_bytes: 2048,
                truncated: false,
                content: "ligand\n".to_string(),
            }),
            structure_preview: Some(StructureData {
                title: "Ligand Pose".to_string(),
                atom_count: 17,
                residue_count: 0,
                radius: 8.5,
                centroid: [0.0, 0.0, 0.0],
                protein_bounds_min: [-4.0, -4.0, -4.0],
                protein_bounds_max: [4.0, 4.0, 4.0],
                ligand_centroid: Some([0.0, 0.0, 0.0]),
                min_b: 0.0,
                max_b: 0.0,
                ligand_names: vec!["LIG".to_string()],
                chains: Vec::new(),
                ligands,
                bonds,
                surface_atoms: Vec::new(),
                surface_area_a2: 0.0,
                surface_mesh: None,
            }),
            alignment_preview: None,
            image_preview: None,
            image_zoom: 0.0,
            conservation_preview: None,
            companion_plot_script: None,
            companion_svg_rel: None,
            viewer_error: None,
            result_view_mode: ResultViewMode::Formatted,
            structure_view: StructureViewState::default(),
            structure_webview: StructureWebView::default(),
            alignment_view: AlignmentViewState::default(),
            conservation_view: viewers::ConservationPlotState::default(),
            table_view: viewers::TableViewState::default(),
            loading_preview: false,
            preview_request_id: 0,
            docking_popup: DockingBoxPopupState::default(),
            last_rendered_tab: AppTab::Workbench,
            last_screen_size: Vec2::ZERO,
            swapchain_flush_frames: 3,
            banner: None,
            available_update: None,
            initial_loaded: true,
            startup_error: None,
        }
    }

    #[test]
    fn results_tab_tessellates_with_finite_coordinates() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);

        let mut last_clipped = Vec::new();
        for _ in 0..2 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1360.0, 860.0),
                )),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                app.draw_results_runs_panel(ctx, pal);
                egui::CentralPanel::default()
                    .frame(egui::Frame::new().fill(pal.bg_canvas))
                    .show(ctx, |ui| {
                        app.draw_results_preview(ctx, None, ui, pal);
                    });
            });
            last_clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        }

        assert!(!last_clipped.is_empty());
        for clipped in &last_clipped {
            assert!(clipped.clip_rect.min.x.is_finite());
            assert!(clipped.clip_rect.min.y.is_finite());
            assert!(clipped.clip_rect.max.x.is_finite() && clipped.clip_rect.max.x < 5000.0);
            assert!(clipped.clip_rect.max.y.is_finite() && clipped.clip_rect.max.y < 5000.0);
            if let egui::epaint::Primitive::Mesh(mesh) = &clipped.primitive {
                for v in &mesh.vertices {
                    assert!(
                        v.pos.x.is_finite()
                            && v.pos.y.is_finite()
                            && v.pos.x < 5000.0
                            && v.pos.y < 5000.0,
                        "non-finite or exploded vertex coordinate: {:?}",
                        v.pos
                    );
                }
            }
        }
    }

    #[test]
    fn topbar_and_two_column_inspector_tessellate_finitely() {
        use std::collections::BTreeMap;
        use crate::graph::BioNode;
        use crate::models::{
            Backends, ParameterSpec, ToolDescription, ToolManifest, ToolPorts, ToolSummary,
        };

        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        app.active_tab = AppTab::Workbench;

        let params: Vec<ParameterSpec> = (0..8)
            .map(|i| ParameterSpec {
                name: format!("p_{i}"),
                label: format!("Parameter {i}"),
                param_type: if i == 6 {
                    "string".to_string()
                } else if i % 3 == 0 {
                    "enum".to_string()
                } else if i % 3 == 1 {
                    "number".to_string()
                } else {
                    "boolean".to_string()
                },
                default: if i == 6 {
                    serde_json::json!("swissprot")
                } else if i % 3 == 0 {
                    serde_json::json!("fast")
                } else if i % 3 == 1 {
                    serde_json::json!(0.001)
                } else {
                    serde_json::json!(true)
                },
                help: format!("Help note for parameter {i}"),
                required: Some(false),
                min: Some(0.0),
                max: Some(100.0),
                options: if i % 3 == 0 {
                    Some(vec!["fast".to_string(), "best".to_string()])
                } else {
                    None
                },
                pattern: None,
            })
            .collect();

        let summary = ToolSummary {
            manifest: ToolManifest {
                schema_version: "1.0".to_string(),
                id: "dense-tool".to_string(),
                name: "Dense Tool".to_string(),
                version: "1.0.0".to_string(),
                category: "docking".to_string(),
                description: ToolDescription {
                    summary: "Tool with many parameters".to_string(),
                    when_to_use: "Testing 2-column inspector grid".to_string(),
                    citation: "Test 2026".to_string(),
                    docs_url: "https://example.org".to_string(),
                },
                ports: ToolPorts {
                    inputs: Vec::new(),
                    outputs: Vec::new(),
                },
                parameters: params,
                backends: Backends::default(),
                license: "MIT".to_string(),
                upstream_constraints: None,
            },
            installed: true,
            active_mode: "online".to_string(),
            warnings: BTreeMap::new(),
        };

        let nid = app.snarl.insert_node(
            egui::pos2(100.0, 100.0),
            BioNode {
                id: "dense-1".to_string(),
                tool: summary,
                mode: "online".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        let compact_summary = ToolSummary {
            manifest: ToolManifest {
                schema_version: "1.0".to_string(),
                id: "compact-tool".to_string(),
                name: "Compact Tool".to_string(),
                version: "1.0.0".to_string(),
                category: "alignment".to_string(),
                description: ToolDescription {
                    summary: "Simple 2-param tool".to_string(),
                    when_to_use: "Testing compact inspector reset".to_string(),
                    citation: "Test 2026".to_string(),
                    docs_url: "https://example.org".to_string(),
                },
                ports: ToolPorts {
                    inputs: Vec::new(),
                    outputs: Vec::new(),
                },
                parameters: vec![ParameterSpec {
                    name: "mode".to_string(),
                    label: "Mode".to_string(),
                    param_type: "enum".to_string(),
                    default: serde_json::json!("auto"),
                    help: "Select mode".to_string(),
                    required: Some(false),
                    min: None,
                    max: None,
                    options: Some(vec!["auto".to_string(), "fast".to_string()]),
                    pattern: None,
                }],
                backends: Backends::default(),
                license: "MIT".to_string(),
                upstream_constraints: None,
            },
            installed: true,
            active_mode: "online".to_string(),
            warnings: BTreeMap::new(),
        };
        let compact_nid = app.snarl.insert_node(
            egui::pos2(300.0, 100.0),
            BioNode {
                id: "compact-1".to_string(),
                tool: compact_summary,
                mode: "online".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        app.selected_node = Some(nid);

        let mut last_clipped = Vec::new();
        let mut dense_panel_w = 0.0_f32;
        for _ in 0..8 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1360.0, 860.0),
                )),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                app.draw_topbar(ctx, pal);
                app.draw_inspector_panel(ctx, pal);
                egui::CentralPanel::default().show(ctx, |ui| {
                    dense_panel_w = (1360.0 - ui.max_rect().width()).max(0.0);
                });
            });
            last_clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        }
        assert!(
            dense_panel_w <= 405.0,
            "dense inspector ratcheted too wide: {dense_panel_w}"
        );

        // Switching to a 1-column compact tool must snap back narrower automatically
        app.selected_node = Some(compact_nid);
        let mut compact_panel_w = 0.0_f32;
        for _ in 0..3 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1360.0, 860.0),
                )),
                ..Default::default()
            };
            let _ = ctx.run(input, |ctx| {
                app.draw_topbar(ctx, pal);
                app.draw_inspector_panel(ctx, pal);
                egui::CentralPanel::default().show(ctx, |ui| {
                    compact_panel_w = (1360.0 - ui.max_rect().width()).max(0.0);
                });
            });
        }
        assert!(
            compact_panel_w <= 340.0,
            "compact inspector stayed wide after switching from dense tool: {compact_panel_w}"
        );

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
                            && v.pos.y < 5000.0,
                        "non-finite or exploded vertex coordinate: {:?}",
                        v.pos
                    );
                }
            }
        }
    }

    #[test]
    fn topbar_split_run_button_is_compact_and_never_overlaps_on_resize() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        app.active_tab = AppTab::Workbench;
        app.pipeline_meta.name =
            "Very Long Benchmark Pipeline Name For Truncation Check".to_string();
        app.hardware = Some(crate::models::HostHardware {
            os_name: "Linux".to_string(),
            is_wsl2: false,
            cpu_cores: 16,
            ram_gb: 32.0,
            free_disk_gb: 200.0,
            gpu_name: Some("RTX 4080".to_string()),
            gpu_vram_gb: 16.0,
            env_backend: Some("pixi".to_string()),
            env_binary: Some("pixi".to_string()),
            ram_note: None,
        });

        for viewport_w in [1360.0_f32, 900.0_f32] {
            app.run_split_rect = None;
            let mut validate_h = 0.0_f32;
            for _ in 0..3 {
                let input = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        vec2(viewport_w, 860.0),
                    )),
                    ..Default::default()
                };
                let _ = ctx.run(input, |ctx| {
                    app.draw_topbar(ctx, pal);
                    egui::CentralPanel::default().show(ctx, |ui| {
                        ui.spacing_mut().button_padding.y = 4.0;
                        validate_h = ui
                            .add(egui::Button::new("Validate").min_size(vec2(0.0, 28.0)))
                            .rect
                            .height();
                    });
                });
            }
            let r = app
                .run_split_rect
                .expect("run_split_rect should be captured in draw_topbar");
            assert!(
                r.width() > 90.0 && r.width() < 175.0,
                "split Run pipeline button width out of compact range at {viewport_w}px: {}",
                r.width()
            );
            assert!(
                (r.height() - 28.0).abs() <= 0.5 && (validate_h - r.height()).abs() <= 0.5,
                "split Run pipeline button height ({}) should match Validate/Dry run/Script & output ({validate_h}) at {viewport_w}px",
                r.height()
            );
            assert!(
                r.left() >= 0.0 && r.right() <= viewport_w,
                "split Run pipeline button out of viewport bounds at {viewport_w}px: {:?}",
                r
            );
        }
    }

    #[test]
    fn results_explorer_panel_never_ratchets_width() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        app.expanded_result_nodes
            .insert(("20261125-trine".to_string(), "cyscore-1".to_string()));

        let mut first_w = 0.0_f32;
        let mut final_w = 0.0_f32;
        for frame_i in 0..20 {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1360.0, 860.0),
                )),
                ..Default::default()
            };
            let _ = ctx.run(input, |ctx| {
                app.draw_results_runs_panel(ctx, pal);
                egui::CentralPanel::default().show(ctx, |ui| {
                    let w = (1360.0 - ui.max_rect().width()).max(0.0);
                    if frame_i == 1 {
                        first_w = w;
                    }
                    final_w = w;
                });
            });
        }

        assert!(
            final_w <= 335.0 && (final_w - first_w).abs() < 1.0,
            "Results explorer panel ratcheted wider over frames: first={first_w}, final={final_w}"
        );
    }

    #[test]
    fn narrow_results_resize_tessellates_cleanly_without_overlap() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);

        // Simulate shrinking from wide (1360 px) down to thin (640 px)
        for w in [1360.0_f32, 960.0, 760.0, 640.0] {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(w, 620.0))),
                ..Default::default()
            };
            let output = ctx.run(input, |ctx| {
                app.draw_results_runs_panel(ctx, pal);
                egui::CentralPanel::default()
                    .frame(egui::Frame::new().fill(pal.bg_canvas))
                    .show(ctx, |ui| {
                        app.draw_results_preview(ctx, None, ui, pal);
                    });
            });
            let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
            assert!(!clipped.is_empty());
            for prim in &clipped {
                assert!(prim.clip_rect.max.x.is_finite() && prim.clip_rect.max.x <= w + 2.0);
            }
        }
    }

    #[test]
    fn docking_box_popup_stays_within_screen_bounds() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        app.docking_popup.open = true;
        app.docking_popup.node_name = "AutoDock Prep".to_string();
        app.docking_popup.structure = app.structure_preview.clone();

        let win_id = egui::Id::new("docking_box_preview_win");
        for &(w, h) in &[(1280.0_f32, 760.0_f32), (760.0, 500.0)] {
            for _ in 0..8 {
                let input = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(w, h))),
                    ..Default::default()
                };
                let _ = ctx.run(input, |ctx| {
                    app.draw_docking_box_popup(ctx, pal);
                });
            }
            let r = ctx
                .memory(|m| m.area_rect(win_id))
                .expect("docking popup area rect should exist");
            assert!(
                r.left() >= 0.0 && r.top() >= 0.0 && r.right() <= w + 2.0 && r.bottom() <= h + 2.0,
                "popup escaped screen ({w}x{h}): {:?}",
                r
            );
        }
    }

    #[test]
    fn stale_file_preview_event_is_ignored() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        let mut app = test_app_with_results(pal);
        app.preview_request_id = 2;

        // First deliver the current request_id = 2 (TSV table)
        app.tx
            .send(WorkerEvent::FilePreviewLoaded {
                request_id: 2,
                preview: RunFilePreview {
                    run_id: "r1".to_string(),
                    rel_path: "shannon/shannon_conservation.tsv".to_string(),
                    filename: "shannon_conservation.tsv".to_string(),
                    size_bytes: 120,
                    truncated: false,
                    content: "pos\tshannon_entropy_bits\tconservation_score\n1\t0.1\t0.98\n"
                        .to_string(),
                },
                structure: None,
                alignment: None,
                image_rgba: None,
                conservation: None,
                companion_plot_script: None,
                companion_svg_rel: None,
                viewer_error: None,
            })
            .unwrap();
        // Then deliver an older, slower PNG request_id = 1
        app.tx
            .send(WorkerEvent::FilePreviewLoaded {
                request_id: 1,
                preview: RunFilePreview {
                    run_id: "r1".to_string(),
                    rel_path: "shannon/shannon_entropy.png".to_string(),
                    filename: "shannon_entropy.png".to_string(),
                    size_bytes: 50_000,
                    truncated: false,
                    content: String::new(),
                },
                structure: None,
                alignment: None,
                image_rgba: Some((1, 1, vec![255, 0, 0, 255])),
                conservation: None,
                companion_plot_script: None,
                companion_svg_rel: None,
                viewer_error: None,
            })
            .unwrap();

        app.poll_events(&ctx);
        assert_eq!(
            app.file_preview.as_ref().map(|p| p.filename.as_str()),
            Some("shannon_conservation.tsv")
        );
        assert!(app.image_preview.is_none());
    }

    #[test]
    fn workbench_routed_wires_and_palette_drag_ghost_tessellate_finitely() {
        let ctx = egui::Context::default();
        configure_fonts(&ctx);
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        let tool_a: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "src-tool",
                "name": "Source Tool",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [],
                    "outputs": [{ "name": "out", "label": "Out", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }]
                },
                "parameters": [],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        let tool_b: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "dst-tool",
                "name": "Dest Tool",
                "version": "1.0",
                "category": "alignment",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [{ "name": "inp", "label": "In", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }],
                    "outputs": []
                },
                "parameters": [],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();

        let n1 = app.snarl.insert_node(
            egui::pos2(80.0, 140.0),
            BioNode {
                id: "n1".to_string(),
                tool: tool_a.clone(),
                mode: "local".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        let _n_mid = app.snarl.insert_node(
            egui::pos2(360.0, 140.0),
            BioNode {
                id: "mid".to_string(),
                tool: tool_a.clone(),
                mode: "local".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        let n2 = app.snarl.insert_node(
            egui::pos2(680.0, 140.0),
            BioNode {
                id: "n2".to_string(),
                tool: tool_b,
                mode: "local".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        app.snarl.connect(
            egui_snarl::OutPinId { node: n1, output: 0 },
            egui_snarl::InPinId { node: n2, input: 0 },
        );

        app.active_tab = AppTab::Workbench;
        app.dragging_palette_tool = Some(tool_a);

        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, vec2(1280.0, 820.0))),
            events: vec![
                egui::Event::PointerMoved(egui::pos2(640.0, 320.0)),
                egui::Event::PointerButton {
                    pos: egui::pos2(640.0, 320.0),
                    button: egui::PointerButton::Primary,
                    pressed: true,
                    modifiers: egui::Modifiers::NONE,
                },
            ],
            ..Default::default()
        };
        let out = ctx.run(raw, |ctx| {
            let canvas_rect = egui::Rect::from_min_max(egui::pos2(280.0, 50.0), egui::pos2(1260.0, 800.0));
            egui::CentralPanel::default().show(ctx, |ui| {
                let mut viewer = BioViewer::new(
                    egui::Id::new("wb_test"),
                    pal,
                    &app.tools,
                    None,
                    app.default_cpu_cores,
                    &mut app.selected_node,
                    &mut app.banner,
                    &mut app.next_node_counter,
                    &mut app.wire_waypoints,
                    &mut app.canvas_groups,
                );
                SnarlWidget::new()
                    .id(egui::Id::new("wb_test"))
                    .style(app.snarl_style.clone())
                    .show(&mut app.snarl, &mut viewer, ui);
                app.last_snarl_transform = viewer.finish_routed_wires(ctx, &mut app.snarl);
            });
            app.handle_palette_tool_drag_and_drop(ctx, canvas_rect, pal);
        });
        assert!(!out.shapes.is_empty());
        assert!(app.dragging_palette_tool.is_some());
    }

    #[test]
    fn pause_breakpoint_round_trips_and_job_status_deserializes() {
        let mut preset = Preset {
            schema_version: "1.0".to_string(),
            metadata: PresetMetadata {
                name: "Pause Test".to_string(),
                description: "Test".to_string(),
                author: None,
            },
            nodes: vec![crate::models::PresetNode {
                id: "step1".to_string(),
                tool_id: "t1".to_string(),
                tool_version: Some("1.0".to_string()),
                mode: Some("local".to_string()),
                cpu_cores: Some(2),
                pause_after: true,
                parameters: serde_json::Map::new(),
                extra_args: "--quiet --seed 7".to_string(),
                inputs: BTreeMap::new(),
            }],
            edges: Vec::new(),
            layout: None,
            groups: Vec::new(),
        };
        let mut tools = Vec::new();
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "t1",
                "name": "T1",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": { "inputs": [], "outputs": [] },
                "parameters": [],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        tools.push(tool);
        let empty_wp = HashMap::new();
        let snarl = crate::graph::load_preset_into_snarl(&preset, &tools, None, None);
        let back = snarl_to_preset(&snarl, preset.metadata.clone(), &empty_wp, &[]);
        assert_eq!(back.nodes.len(), 1);
        assert!(back.nodes[0].pause_after);
        assert_eq!(back.nodes[0].extra_args, "--quiet --seed 7");

        preset.nodes[0].pause_after = false;
        preset.nodes[0].extra_args.clear();
        let snarl2 = crate::graph::load_preset_into_snarl(&preset, &tools, None, None);
        let back2 = snarl_to_preset(&snarl2, preset.metadata, &empty_wp, &[]);
        assert!(!back2.nodes[0].pause_after);
        assert!(back2.nodes[0].extra_args.is_empty());
        let back2_json = serde_json::to_string(&back2.nodes[0]).unwrap();
        assert!(!back2_json.contains("extra_args"));

        let status: RunJobStatus = serde_json::from_value(serde_json::json!({
            "job_id": "abc123",
            "run_id": "20261212T220000Z_abc123",
            "state": "paused",
            "pause_requested": false,
            "dry_run": false,
            "execution_order": ["step1", "step2"],
            "total_steps": 2,
            "completed_steps": 1,
            "current_step": 1,
            "current_node": "step1",
            "current_tool": "T1",
            "message": "Paused at breakpoint after T1",
            "detail": "",
            "elapsed_s": 1.2,
            "node_states": {"step1": "done", "step2": "queued"},
            "result": null,
            "error": null
        }))
        .unwrap();
        assert_eq!(status.state, "paused");
        assert_eq!(status.run_id.as_deref(), Some("20261212T220000Z_abc123"));
        assert!(!status.pause_requested);
    }

    #[test]
    fn undo_redo_and_duplicate_selected_node_work() {
        let mut app = test_app_with_results(Palette::for_mode(ThemeMode::Dark));
        app.active_tab = AppTab::Workbench;
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "demo-tool",
                "name": "Demo",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": { "inputs": [], "outputs": [] },
                "parameters": [],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        app.tools.push(tool.clone());
        let n1 = app.snarl.insert_node(
            egui::pos2(100.0, 100.0),
            BioNode {
                id: "demo_1".to_string(),
                tool,
                mode: "local".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        app.reset_undo_history();
        app.selected_node = Some(n1);
        app.duplicate_selected_node();
        assert_eq!(app.snarl.node_ids().count(), 2);

        let ctx = egui::Context::default();
        app.record_undo_checkpoint(&ctx);
        assert_eq!(app.undo_stack.len(), 1);

        app.undo_graph();
        assert_eq!(app.snarl.node_ids().count(), 1);
        app.redo_graph();
        assert_eq!(app.snarl.node_ids().count(), 2);
    }

    #[test]
    fn idle_workbench_and_results_stop_repainting_after_settle() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);

        let tool_src: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "demo-src",
                "name": "Demo Source",
                "version": "1.0",
                "category": "data-input",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [],
                    "outputs": [{ "name": "out", "label": "Seq", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }]
                },
                "parameters": [{ "name": "tag", "label": "Tag", "type": "string", "default": "A", "help": "h" }],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        let tool_dst: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "demo-dst",
                "name": "Demo Sink",
                "version": "1.0",
                "category": "analysis",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [{ "name": "inp", "label": "Seq", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }],
                    "outputs": []
                },
                "parameters": [],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        app.tools.push(tool_src.clone());
        app.tools.push(tool_dst.clone());

        let n1 = app.snarl.insert_node(
            egui::pos2(100.0, 120.0),
            BioNode {
                id: "n1".to_string(),
                tool: tool_src,
                mode: "local".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        let n2 = app.snarl.insert_node(
            egui::pos2(440.0, 140.0),
            BioNode {
                id: "n2".to_string(),
                tool: tool_dst,
                mode: "local".to_string(),
                cpu_cores: 1,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        app.snarl.connect(
            egui_snarl::OutPinId { node: n1, output: 0 },
            egui_snarl::InPinId { node: n2, input: 0 },
        );

        let run_tab = |app: &mut LocalBiolabApp, tab: AppTab| {
            app.active_tab = tab;
            for frame_idx in 0..12 {
                let input = egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        vec2(1360.0, 860.0),
                    )),
                    time: Some(1.0 + frame_idx as f64 * 0.016),
                    ..Default::default()
                };
                let output = ctx.run(input, |ctx| {
                    if app.active_tab != app.last_rendered_tab {
                        app.last_rendered_tab = app.active_tab;
                        app.swapchain_flush_frames = 4;
                    }
                    app.draw_topbar(ctx, pal);
                    app.draw_status_bar(ctx, pal);
                    match app.active_tab {
                        AppTab::Workbench => {
                            app.draw_tools_panel(ctx, pal);
                            app.draw_inspector_panel(ctx, pal);
                            app.draw_bottom_panel(ctx, pal);
                        }
                        AppTab::Results => {
                            app.draw_results_runs_panel(ctx, pal);
                        }
                        AppTab::Settings => {}
                    }
                    let mut canvas_rect = egui::Rect::NOTHING;
                    egui::CentralPanel::default()
                        .frame(egui::Frame::new().fill(pal.bg_canvas))
                        .show(ctx, |ui| {
                            canvas_rect = ui.max_rect();
                            app.draw_banner(ui, pal);
                            match app.active_tab {
                                AppTab::Workbench => {
                                    let snarl_id = egui::Id::new(("localbiolab_snarl", app.snarl_epoch));
                                    let mut viewer = BioViewer::new(
                                        snarl_id,
                                        pal,
                                        &app.tools,
                                        app.hardware.as_ref(),
                                        app.default_cpu_cores,
                                        &mut app.selected_node,
                                        &mut app.banner,
                                        &mut app.next_node_counter,
                                        &mut app.wire_waypoints,
                                        &mut app.canvas_groups,
                                    );
                                    SnarlWidget::new()
                                        .id(snarl_id)
                                        .style(app.snarl_style.clone())
                                        .show(&mut app.snarl, &mut viewer, ui);
                                    app.last_snarl_transform = viewer.finish_routed_wires(ctx, &mut app.snarl);
                                }
                                AppTab::Results => {
                                    app.draw_results_preview(ctx, None, ui, pal);
                                }
                                AppTab::Settings => {
                                    app.draw_settings_tab(ctx, ui, pal);
                                }
                            }
                        });
                    if app.active_tab == AppTab::Workbench && canvas_rect.height() > 80.0 {
                        app.draw_port_legend(ctx, canvas_rect, pal);
                        app.draw_canvas_toolbar(ctx, canvas_rect, pal);
                    }
                    if app.swapchain_flush_frames > 0 {
                        app.swapchain_flush_frames -= 1;
                        ctx.request_repaint();
                    }
                });
                let _ = output;
            }
            if ctx.has_requested_repaint() {
                let causes = ctx.repaint_causes();
                panic!("Tab {tab:?} still requesting repaint while idle after 12 frames: {causes:?}");
            }
        };

        run_tab(&mut app, AppTab::Workbench);
        run_tab(&mut app, AppTab::Results);
        run_tab(&mut app, AppTab::Settings);

        // Active pipeline state must also request zero continuous per-frame repaints.
        app.is_running = true;
        if let Some(node) = app.snarl.get_node_mut(n1) {
            node.run_status = Some("Running...".to_string());
        }
        run_tab(&mut app, AppTab::Workbench);
    }

    #[test]
    fn inspector_install_strip_tessellates_when_node_uninstalled() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "demo-uninstalled",
                "name": "Demo Tool",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": { "inputs": [], "outputs": [] },
                "parameters": [],
                "backends": {
                    "local": {
                        "requirements": {
                            "cpu_cores": { "min": 1, "recommended": 2, "supports_multithreading": true },
                            "ram_gb": { "min": 1.0, "recommended": 2.0 },
                            "gpu": { "mode": "none", "vram_gb": 0.0 },
                            "env_size_mb": 420.0,
                            "db_size_gb": 0.0
                        }
                    }
                },
                "license": "MIT"
            },
            "installed": false,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        let nid = app.snarl.insert_node(
            egui::pos2(100.0, 100.0),
            BioNode {
                id: "node_uninstalled".to_string(),
                tool,
                mode: "local".to_string(),
                cpu_cores: 2,
                pause_after: false,
                parameters: serde_json::Map::new(),
                extra_args: String::new(),
                static_inputs: BTreeMap::new(),
                run_status: None,
            },
        );
        app.selected_node = Some(nid);

        let output = ctx.run(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1360.0, 860.0),
                )),
                ..Default::default()
            },
            |ctx| {
                app.draw_inspector_panel(ctx, pal);
            },
        );
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for prim in clipped {
            if let egui::epaint::Primitive::Mesh(mesh) = prim.primitive {
                for v in mesh.vertices {
                    assert!(v.pos.x.is_finite() && v.pos.y.is_finite());
                }
            }
        }
    }

    #[test]
    fn install_queue_queues_without_duplicates_while_busy_and_skips_installed_on_drain() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        let mut app = test_app_with_results(pal);
        let mk_tool = |id: &str, installed: bool| -> ToolSummary {
            serde_json::from_value(serde_json::json!({
                "manifest": {
                    "schema_version": "1.0",
                    "id": id,
                    "name": id,
                    "version": "1.0",
                    "category": "sequence-qc",
                    "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                    "ports": { "inputs": [], "outputs": [] },
                    "parameters": [],
                    "backends": {},
                    "license": "MIT"
                },
                "installed": installed,
                "active_mode": "local",
                "warnings": {}
            }))
            .unwrap()
        };
        app.tools.push(mk_tool("tool-a", false));
        app.tools.push(mk_tool("tool-b", true));
        app.tools.push(mk_tool("tool-c", false));

        app.busy_tool_id = Some("tool-a".to_string());
        app.spawn_install_tool(&ctx, "tool-a".to_string());
        app.spawn_install_tool(&ctx, "tool-b".to_string());
        app.spawn_install_tool(&ctx, "tool-c".to_string());
        app.spawn_install_tool(&ctx, "tool-c".to_string());

        assert_eq!(app.install_queue.len(), 2);
        assert_eq!(app.install_queue[0], "tool-b");
        assert_eq!(app.install_queue[1], "tool-c");

        app.busy_tool_id = None;
        app.install_queue.pop_back();
        app.drain_install_queue(&ctx);
        assert!(app.install_queue.is_empty());
        assert!(app.busy_tool_id.is_none());
    }

    #[test]
    fn startup_loading_screen_gates_ui_until_loaded() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        app.initial_loaded = false;
        app.startup_error = None;

        let output = ctx.run(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    vec2(1360.0, 860.0),
                )),
                ..Default::default()
            },
            |ctx| {
                app.draw_startup_screen(ctx, pal);
            },
        );
        let clipped = ctx.tessellate(output.shapes, output.pixels_per_point);
        assert!(!clipped.is_empty());
        for prim in clipped {
            if let egui::epaint::Primitive::Mesh(mesh) = prim.primitive {
                for v in mesh.vertices {
                    assert!(v.pos.x.is_finite() && v.pos.y.is_finite());
                }
            }
        }

        let hw = HostHardware {
            os_name: "Linux".to_string(),
            is_wsl2: true,
            cpu_cores: 8,
            ram_gb: 16.0,
            free_disk_gb: 100.0,
            gpu_name: None,
            gpu_vram_gb: 0.0,
            env_backend: Some("pixi".to_string()),
            env_binary: Some("/usr/local/bin/pixi".to_string()),
            ram_note: None,
        };
        let _ = app.tx.send(WorkerEvent::Loaded {
            hardware: hw,
            tools: Vec::new(),
            pipelines: Vec::new(),
            settings: None,
            history: Vec::new(),
        });
        app.poll_events(&ctx);
        assert!(app.initial_loaded);
        assert!(app.startup_error.is_none());
    }

    #[test]
    fn tools_panel_search_does_not_expand_or_leave_gap() {
        let ctx = egui::Context::default();
        let pal = Palette::for_mode(ThemeMode::Dark);
        configure_fonts(&ctx);
        configure_visuals(&ctx, pal);
        let mut app = test_app_with_results(pal);
        let blast_tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "blast-search",
                "name": "BLAST Search",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "Sequence similarity search", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": { "inputs": [], "outputs": [] },
                "parameters": [],
                "backends": {},
                "license": "MIT"
            },
            "installed": false,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        app.tools.push(blast_tool);

        let step = |app: &mut LocalBiolabApp, frame: usize| -> (f32, f32) {
            let mut canvas_left = 0.0_f32;
            let _ = ctx.run(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        vec2(1360.0, 860.0),
                    )),
                    time: Some(1.0 + frame as f64 * 0.016),
                    ..Default::default()
                },
                |ctx| {
                    app.draw_tools_panel(ctx, pal);
                    egui::CentralPanel::default()
                        .frame(egui::Frame::new().fill(pal.bg_canvas))
                        .show(ctx, |ui| {
                            canvas_left = ui.max_rect().left();
                        });
                },
            );
            let panel = egui::containers::panel::PanelState::load(
                &ctx,
                egui::Id::new("tools_panel"),
            )
            .expect("tools_panel state should exist");
            (panel.rect.width(), (canvas_left - panel.rect.right()).abs())
        };

        let mut frame = 0;
        let mut baseline_w = 0.0_f32;
        for _ in 0..4 {
            let (w, gap) = step(&mut app, frame);
            baseline_w = w;
            assert!(
                (w - 272.0).abs() <= 0.5,
                "empty search frame {frame}: expected panel width ~272.0, got {w}"
            );
            assert!(
                gap <= 0.5,
                "empty search frame {frame}: unexpected gap {gap} between tools_panel and canvas"
            );
            frame += 1;
        }

        for query in [
            "blast",
            "very_long_tool_search_query_exceeding_panel_width_1234567890",
        ] {
            app.tool_search = query.to_string();
            for i in 0..8 {
                let (w, gap) = step(&mut app, frame);
                assert!(
                    (w - baseline_w).abs() <= 0.5,
                    "query {query:?} iter {i}: panel expanded from {baseline_w} to {w}"
                );
                assert!(
                    gap <= 0.5,
                    "query {query:?} iter {i}: unexpected gap {gap} between tools_panel and canvas"
                );
                frame += 1;
            }
        }

        // Focus must stay on the search bar across empty <-> non-empty transitions (clear button appearing/disappearing).
        let search_id = egui::Id::new("tools_panel_search_input");
        app.tool_search.clear();
        let _ = step(&mut app, frame);
        frame += 1;
        ctx.memory_mut(|m| m.request_focus(search_id));

        let step_with_events = |app: &mut LocalBiolabApp, frame: usize, events: Vec<egui::Event>| {
            let _ = ctx.run(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        vec2(1360.0, 860.0),
                    )),
                    time: Some(1.0 + frame as f64 * 0.016),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    app.draw_tools_panel(ctx, pal);
                    egui::CentralPanel::default()
                        .frame(egui::Frame::new().fill(pal.bg_canvas))
                        .show(ctx, |_ui| {});
                },
            );
        };

        // Run a frame to apply focus request while empty.
        step_with_events(&mut app, frame, vec![]);
        frame += 1;
        assert!(
            ctx.memory(|m| m.has_focus(search_id)),
            "search input should have focus before typing"
        );

        step_with_events(&mut app, frame, vec![egui::Event::Text("b".to_string())]);
        frame += 1;
        // Run an extra frame after the clear button appears.
        step_with_events(&mut app, frame, vec![]);
        frame += 1;
        assert_eq!(app.tool_search, "b");
        assert!(
            ctx.memory(|m| m.has_focus(search_id)),
            "search input lost focus after first character caused clear button to appear"
        );

        step_with_events(&mut app, frame, vec![egui::Event::Text("last".to_string())]);
        frame += 1;
        assert_eq!(app.tool_search, "blast");
        assert!(
            ctx.memory(|m| m.has_focus(search_id)),
            "search input lost focus while typing"
        );

        // Backspace all 5 characters back to empty and verify focus is kept after clear button disappears.
        let bs = |pressed: bool| egui::Event::Key {
            key: egui::Key::Backspace,
            physical_key: None,
            pressed,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        };
        for _ in 0..5 {
            step_with_events(&mut app, frame, vec![bs(true), bs(false)]);
            frame += 1;
        }
        step_with_events(&mut app, frame, vec![]);
        assert_eq!(app.tool_search, "");
        assert!(
            ctx.memory(|m| m.has_focus(search_id)),
            "search input lost focus after backspacing back to empty"
        );
    }
}
