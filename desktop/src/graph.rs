use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::rc::Rc;

use eframe::egui::{
    self, emath::TSTransform, epaint::PathShape, layers::ShapeIdx, pos2, vec2, Align,
    Color32, CornerRadius, FontFamily, FontId, Id, LayerId, Layout, Margin, Order, Painter,
    PointerButton, Pos2, Rect, RichText, Shape, Stroke, Style, TextStyle, Ui, Vec2,
};
use egui_snarl::{
    ui::{AnyPins, BackgroundPattern, PinInfo, PinWireInfo, SnarlPin, SnarlStyle, SnarlViewer},
    InPin, InPinId, NodeId, OutPin, OutPinId, Snarl,
};
use serde_json::{Map, Value};

use crate::models::{
    category_display_name, category_sort_rank, draw_license_corner_triangle, format_io_badge,
    group_accent_color, is_commercial_license, is_port_compatible, port_color, port_pin_shape,
    resolve_output_port_type, HostHardware, Preset, PresetEdge, PresetGroup, PresetMetadata,
    PresetNode, ToolSummary, GROUP_COLOR_NAMES,
};
use crate::theme::Palette;

pub const CRISP_SCALE: f32 = 2.0;
pub const NODE_CONTENT_WIDTH: f32 = 186.0;

fn semibold_font(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name("semibold".into()))
}

fn ui_scale(ui: &Ui) -> f32 {
    ui.style()
        .text_styles
        .get(&TextStyle::Body)
        .map(|f| (f.size / 13.5).max(1.0))
        .unwrap_or(1.0)
}

fn scaled_radius(radius: f32, scale: f32) -> CornerRadius {
    CornerRadius::same((radius * scale).round().clamp(1.0, 255.0) as u8)
}

fn scaled_margin(x: f32, y: f32, scale: f32) -> Margin {
    Margin::symmetric(
        (x * scale).round().clamp(1.0, 127.0) as i8,
        (y * scale).round().clamp(1.0, 127.0) as i8,
    )
}

#[derive(Debug, Clone)]
pub struct BioNode {
    pub id: String,
    pub tool: ToolSummary,
    pub mode: String,
    pub cpu_cores: u32,
    pub pause_after: bool,
    pub parameters: Map<String, Value>,
    pub extra_args: String,
    pub static_inputs: BTreeMap<String, String>,
    pub run_status: Option<String>,
}

pub fn default_parameters(tool: &ToolSummary) -> Map<String, Value> {
    let mut map = Map::new();
    for p in &tool.manifest.parameters {
        map.insert(p.name.clone(), p.default.clone());
    }
    map
}

pub fn blank_new_node_parameters(tool: &ToolSummary) -> Map<String, Value> {
    let mut map = Map::new();
    for p in &tool.manifest.parameters {
        if p.param_type == "string" {
            let keep_auto = p
                .default
                .as_str()
                .map_or(false, |s| s.eq_ignore_ascii_case("auto"));
            if keep_auto {
                map.insert(p.name.clone(), p.default.clone());
            } else {
                map.insert(p.name.clone(), Value::String(String::new()));
            }
        } else {
            map.insert(p.name.clone(), p.default.clone());
        }
    }
    map
}

pub fn recommended_cores(
    tool: &ToolSummary,
    mode: &str,
    hw: Option<&HostHardware>,
    default_override: Option<u32>,
) -> u32 {
    let host_max = hw.map(|h| h.cpu_cores.max(1)).unwrap_or(4);
    let local_req = tool.manifest.backends.local.as_ref().map(|b| &b.requirements.cpu_cores);
    if mode == "local" {
        if let (Some(req), Some(override_cores)) = (local_req, default_override) {
            if req.supports_multithreading {
                return override_cores.clamp(1, host_max);
            }
        }
    }
    let rec = if mode == "local" {
        local_req.map(|c| c.recommended).unwrap_or(1)
    } else {
        tool.manifest
            .backends
            .online
            .as_ref()
            .map(|b| b.requirements.cpu_cores.recommended)
            .unwrap_or(1)
    };
    rec.min(host_max).max(1)
}

pub fn max_node_id_suffix(snarl: &Snarl<BioNode>) -> usize {
    snarl
        .node_ids()
        .filter_map(|(_, node)| {
            node.id
                .rsplit('_')
                .next()
                .and_then(|s| s.parse::<usize>().ok())
        })
        .max()
        .unwrap_or(0)
}

pub fn next_unique_node_id(snarl: &Snarl<BioNode>, tool_id: &str, counter: &mut usize) -> String {
    let prefix = tool_id.replace('-', "_");
    loop {
        let seq = (*counter).max(1);
        *counter = seq + 1;
        let candidate = format!("{prefix}_{seq}");
        if !snarl.node_ids().any(|(_, node)| node.id == candidate) {
            return candidate;
        }
    }
}

#[cfg_attr(not(test), allow(dead_code))]
pub fn load_preset_into_snarl(
    preset: &Preset,
    catalog: &[ToolSummary],
    hw: Option<&HostHardware>,
    default_cpu_cores: Option<u32>,
) -> Snarl<BioNode> {
    load_preset_into_snarl_with_waypoints(preset, catalog, hw, default_cpu_cores).0
}

pub fn load_preset_into_snarl_with_waypoints(
    preset: &Preset,
    catalog: &[ToolSummary],
    hw: Option<&HostHardware>,
    default_cpu_cores: Option<u32>,
) -> (Snarl<BioNode>, HashMap<(OutPinId, InPinId), Vec<Pos2>>) {
    let mut snarl = Snarl::new();
    let mut wire_waypoints: HashMap<(OutPinId, InPinId), Vec<Pos2>> = HashMap::new();
    let by_id: HashMap<&str, &ToolSummary> = catalog
        .iter()
        .map(|t| (t.manifest.id.as_str(), t))
        .collect();
    let mut snarl_ids: HashMap<String, NodeId> = HashMap::new();

    for (idx, pnode) in preset.nodes.iter().enumerate() {
        let Some(tool) = by_id.get(pnode.tool_id.as_str()).copied() else {
            continue;
        };
        let mode = pnode
            .mode
            .clone()
            .unwrap_or_else(|| tool.active_mode.clone());
        let cpu_cores = pnode
            .cpu_cores
            .unwrap_or_else(|| recommended_cores(tool, &mode, hw, default_cpu_cores));
        let mut params = default_parameters(tool);
        for (k, v) in &pnode.parameters {
            params.insert(k.clone(), v.clone());
        }

        let pos = preset
            .layout
            .as_ref()
            .and_then(|l| l.get(&pnode.id))
            .map(|p| egui::pos2(p.x * CRISP_SCALE, p.y * CRISP_SCALE))
            .unwrap_or_else(|| {
                egui::pos2(
                    (80.0 + (idx as f32) * 245.0) * CRISP_SCALE,
                    120.0 * CRISP_SCALE,
                )
            });

        let nid = snarl.insert_node(
            pos,
            BioNode {
                id: pnode.id.clone(),
                tool: tool.clone(),
                mode,
                cpu_cores,
                pause_after: pnode.pause_after,
                parameters: params,
                extra_args: pnode.extra_args.clone(),
                static_inputs: pnode.inputs.clone(),
                run_status: None,
            },
        );
        snarl_ids.insert(pnode.id.clone(), nid);
    }

    for edge in &preset.edges {
        let (Some(&src_nid), Some(&dst_nid)) =
            (snarl_ids.get(&edge.from_node), snarl_ids.get(&edge.to_node))
        else {
            continue;
        };
        let src_out_idx = snarl[src_nid]
            .tool
            .manifest
            .ports
            .outputs
            .iter()
            .position(|p| p.name == edge.from_port);
        let dst_in_idx = snarl[dst_nid]
            .tool
            .manifest
            .ports
            .inputs
            .iter()
            .position(|p| p.name == edge.to_port);
        if let (Some(out_idx), Some(in_idx)) = (src_out_idx, dst_in_idx) {
            let out_pin = egui_snarl::OutPinId {
                node: src_nid,
                output: out_idx,
            };
            let in_pin = egui_snarl::InPinId {
                node: dst_nid,
                input: in_idx,
            };
            snarl.connect(out_pin, in_pin);
            if !edge.waypoints.is_empty() {
                let wps: Vec<Pos2> = edge
                    .waypoints
                    .iter()
                    .filter(|p| p.x.is_finite() && p.y.is_finite())
                    .map(|p| pos2(p.x * CRISP_SCALE, p.y * CRISP_SCALE))
                    .collect();
                if !wps.is_empty() {
                    wire_waypoints.insert((out_pin, in_pin), wps);
                }
            }
        }
    }

    (snarl, wire_waypoints)
}

pub fn snarl_to_preset(
    snarl: &Snarl<BioNode>,
    metadata: PresetMetadata,
    wire_waypoints: &HashMap<(OutPinId, InPinId), Vec<Pos2>>,
    groups: &[PresetGroup],
) -> Preset {
    let mut nodes = Vec::new();
    let mut layout = BTreeMap::new();

    for info in snarl.nodes_info() {
        let data = &info.value;
        layout.insert(
            data.id.clone(),
            crate::models::NodePos {
                x: (info.pos.x / CRISP_SCALE).round(),
                y: (info.pos.y / CRISP_SCALE).round(),
            },
        );
        nodes.push(PresetNode {
            id: data.id.clone(),
            tool_id: data.tool.manifest.id.clone(),
            tool_version: Some(data.tool.manifest.version.clone()),
            mode: Some(data.mode.clone()),
            cpu_cores: Some(data.cpu_cores),
            pause_after: data.pause_after,
            parameters: data.parameters.clone(),
            extra_args: data.extra_args.trim().to_string(),
            inputs: data.static_inputs.clone(),
        });
    }

    let mut edges = Vec::new();
    for (out_pin, in_pin) in snarl.wires() {
        let from_node = &snarl[out_pin.node];
        let to_node = &snarl[in_pin.node];
        if let (Some(out_port), Some(in_port)) = (
            from_node.tool.manifest.ports.outputs.get(out_pin.output),
            to_node.tool.manifest.ports.inputs.get(in_pin.input),
        ) {
            let waypoints = wire_waypoints
                .get(&(out_pin, in_pin))
                .map(|wps| {
                    wps.iter()
                        .filter(|p| p.x.is_finite() && p.y.is_finite())
                        .map(|p| crate::models::NodePos {
                            x: (p.x / CRISP_SCALE).round(),
                            y: (p.y / CRISP_SCALE).round(),
                        })
                        .collect()
                })
                .unwrap_or_default();
            edges.push(PresetEdge {
                from_node: from_node.id.clone(),
                from_port: out_port.name.clone(),
                to_node: to_node.id.clone(),
                to_port: in_port.name.clone(),
                waypoints,
            });
        }
    }

    let serialized_groups: Vec<PresetGroup> = groups
        .iter()
        .map(|g| PresetGroup {
            id: g.id.clone(),
            title: g.title.clone(),
            color: g.color.clone(),
            x: g.x.round(),
            y: g.y.round(),
            width: g.width.max(60.0).round(),
            height: g.height.max(60.0).round(),
        })
        .collect();

    Preset {
        schema_version: "1.0".to_string(),
        metadata,
        nodes,
        edges,
        layout: Some(layout),
        groups: serialized_groups,
    }
}

pub fn add_canvas_group(
    groups: &mut Vec<PresetGroup>,
    x: f32,
    y: f32,
    width: f32,
    height: f32,
    title: &str,
) -> usize {
    let mut seq = groups.len() + 1;
    let id = loop {
        let cand = format!("segment_{seq}");
        if !groups.iter().any(|g| g.id == cand) {
            break cand;
        }
        seq += 1;
    };
    let color = GROUP_COLOR_NAMES[groups.len() % GROUP_COLOR_NAMES.len()].to_string();
    let final_title = if title.trim().is_empty() {
        format!("Stage {}", groups.len() + 1)
    } else {
        title.trim().to_string()
    };
    groups.push(PresetGroup {
        id,
        title: final_title,
        color,
        x: x.round(),
        y: y.round(),
        width: width.max(160.0).round(),
        height: height.max(100.0).round(),
    });
    groups.len() - 1
}

/// Clone `source` into a fresh node with a unique ID offset slightly from the original.
pub fn duplicate_node(
    snarl: &mut Snarl<BioNode>,
    source: NodeId,
    counter: &mut usize,
) -> Option<NodeId> {
    let info = snarl.get_node_info(source)?;
    let src_pos = info.pos;
    let src = info.value.clone();
    let id = next_unique_node_id(snarl, &src.tool.manifest.id, counter);
    let new_nid = snarl.insert_node(
        src_pos + vec2(36.0, 36.0) * CRISP_SCALE,
        BioNode {
            id,
            tool: src.tool,
            mode: src.mode,
            cpu_cores: src.cpu_cores,
            pause_after: src.pause_after,
            parameters: src.parameters,
            extra_args: src.extra_args,
            static_inputs: src.static_inputs,
            run_status: None,
        },
    );
    Some(new_nid)
}

/// Conservative unscaled bounding box for a `BioNode` under `NodeLayout::sandwich()`.
pub fn estimated_node_size(node: &BioNode) -> Vec2 {
    let name_chars = node.tool.manifest.name.chars().count() as f32;
    let header_lines = (name_chars / 20.0).ceil().max(1.0);
    let badge_count = 1
        + usize::from(format_io_badge(&node.parameters).is_some())
        + usize::from(
            node.mode == "local"
                && node
                    .tool
                    .manifest
                    .backends
                    .local
                    .as_ref()
                    .map(|b| b.requirements.gpu.mode == "required")
                    .unwrap_or(false),
        )
        + usize::from(node.pause_after);
    let badge_rows = if badge_count > 3 { 2.0 } else { 1.0 };
    let mut height = 64.0 + header_lines * 18.0 + badge_rows * 24.0;

    for port in node
        .tool
        .manifest
        .ports
        .inputs
        .iter()
        .chain(node.tool.manifest.ports.outputs.iter())
    {
        let label_chars = port.label.chars().count() as f32;
        let wrapped_lines = (label_chars / 20.0).ceil().max(1.0);
        height += (wrapped_lines * 16.5 + 8.0).max(26.0) + 4.0;
    }

    if node.mode == "local" && !node.tool.installed {
        height += 24.0;
    }
    if node.run_status.is_some() {
        height += 24.0;
    }

    vec2(NODE_CONTENT_WIDTH + 48.0, height + 28.0)
}

/// Arrange nodes left-to-right by topological depth while sizing each row to prevent overlaps.
pub fn auto_layout_snarl(snarl: &mut Snarl<BioNode>) {
    let node_entries: Vec<(NodeId, f32, String, Vec2)> = snarl
        .nodes_ids_data()
        .map(|(nid, info)| {
            (
                nid,
                info.pos.y,
                info.value.id.clone(),
                estimated_node_size(&info.value),
            )
        })
        .collect();
    if node_entries.is_empty() {
        return;
    }

    let mut adj: HashMap<NodeId, Vec<NodeId>> = HashMap::new();
    let mut indeg: HashMap<NodeId, usize> = HashMap::new();
    for &(nid, _, _, _) in &node_entries {
        adj.entry(nid).or_default();
        indeg.entry(nid).or_insert(0);
    }

    let mut seen_edges: std::collections::HashSet<(NodeId, NodeId)> =
        std::collections::HashSet::new();
    for (out_pin, in_pin) in snarl.wires() {
        if out_pin.node == in_pin.node {
            continue;
        }
        if seen_edges.insert((out_pin.node, in_pin.node)) {
            adj.entry(out_pin.node).or_default().push(in_pin.node);
            *indeg.entry(in_pin.node).or_insert(0) += 1;
        }
    }

    let mut layer: HashMap<NodeId, usize> = HashMap::new();
    let mut queue: VecDeque<NodeId> = VecDeque::new();
    let mut sorted_roots: Vec<(NodeId, f32, String, Vec2)> = node_entries
        .iter()
        .filter(|(nid, _, _, _)| indeg.get(nid).copied().unwrap_or(0) == 0)
        .cloned()
        .collect();
    sorted_roots.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.2.cmp(&b.2)));
    for (nid, _, _, _) in sorted_roots {
        layer.insert(nid, 0);
        queue.push_back(nid);
    }

    while let Some(u) = queue.pop_front() {
        let u_layer = layer.get(&u).copied().unwrap_or(0);
        if let Some(neighbors) = adj.get(&u) {
            for &v in neighbors {
                let entry = layer.entry(v).or_insert(0);
                if u_layer + 1 > *entry {
                    *entry = u_layer + 1;
                }
                if let Some(d) = indeg.get_mut(&v) {
                    *d = d.saturating_sub(1);
                    if *d == 0 {
                        queue.push_back(v);
                    }
                }
            }
        }
    }

    let max_assigned = layer.values().copied().max().unwrap_or(0);
    let mut fallback_layer = if layer.is_empty() { 0 } else { max_assigned + 1 };
    let mut by_layer: BTreeMap<usize, Vec<(NodeId, f32, String, Vec2)>> = BTreeMap::new();
    for (nid, y, id, size) in node_entries {
        let l = match layer.get(&nid).copied() {
            Some(l) => l,
            None => {
                let l = fallback_layer;
                fallback_layer += 1;
                l
            }
        };
        by_layer.entry(l).or_default().push((nid, y, id, size));
    }

    let mut cur_x = 80.0_f32;
    const COL_GAP: f32 = 120.0;
    const ROW_GAP: f32 = 44.0;
    for (_l, mut group) in by_layer {
        group.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.2.cmp(&b.2)));
        let col_w = group
            .iter()
            .map(|(_, _, _, sz)| sz.x)
            .fold(NODE_CONTENT_WIDTH + 48.0, f32::max);
        let mut cur_y = 80.0_f32;
        for (nid, _, _, sz) in group {
            if let Some(info) = snarl.get_node_info_mut(nid) {
                info.pos = pos2(cur_x * CRISP_SCALE, cur_y * CRISP_SCALE);
            }
            cur_y += sz.y + ROW_GAP;
        }
        cur_x += col_w + COL_GAP;
    }
}

pub fn graph_signature(snarl: &Snarl<BioNode>) -> String {
    let mut nodes: Vec<Value> = snarl
        .nodes_ids_data()
        .map(|(_, node_info)| {
            let data = &node_info.value;
            serde_json::json!({
                "id": data.id,
                "tool": data.tool.manifest.id,
                "mode": data.mode,
                "cpu_cores": data.cpu_cores,
                "parameters": data.parameters,
                "extra_args": data.extra_args,
                "inputs": data.static_inputs,
            })
        })
        .collect();
    nodes.sort_by(|a, b| a["id"].as_str().cmp(&b["id"].as_str()));

    let mut wires: Vec<(String, usize, String, usize)> = snarl
        .wires()
        .map(|(o, i)| {
            (
                snarl[o.node].id.clone(),
                o.output,
                snarl[i.node].id.clone(),
                i.input,
            )
        })
        .collect();
    wires.sort();
    serde_json::json!({ "nodes": nodes, "wires": wires }).to_string()
}

#[derive(Clone, Copy)]
struct CapturedPin {
    pos: Pos2,
    color: Color32,
    dragging: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DragOrigin {
    Out(OutPinId),
    In(InPinId),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DragSnapTarget {
    In(InPinId),
    Out(OutPinId),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DragPinState {
    Normal,
    Origin,
    CompatibleTarget,
    SnappedTarget,
    Incompatible,
}

#[derive(Clone, Copy)]
enum PinRef {
    In(InPinId),
    Out(OutPinId),
}

/// Return true if adding edge `from -> to` would form a self-loop or directed cycle.
pub fn would_create_cycle(snarl: &Snarl<BioNode>, from: NodeId, to: NodeId) -> bool {
    if from == to {
        return true;
    }
    let mut visited: HashSet<NodeId> = HashSet::new();
    let mut queue: VecDeque<NodeId> = VecDeque::new();
    visited.insert(to);
    queue.push_back(to);
    while let Some(cur) = queue.pop_front() {
        for (out_pin, in_pin) in snarl.wires() {
            if out_pin.node == cur {
                if in_pin.node == from {
                    return true;
                }
                if visited.insert(in_pin.node) {
                    queue.push_back(in_pin.node);
                }
            }
        }
    }
    false
}

/// Validate directed wire compatibility (cycle-free + semantic biological port type/cardinality).
pub fn check_pin_compatibility(
    snarl: &Snarl<BioNode>,
    out_pin: OutPinId,
    in_pin: InPinId,
) -> Result<(), String> {
    if out_pin.node == in_pin.node {
        return Err("A node cannot connect to itself.".to_string());
    }
    if would_create_cycle(snarl, out_pin.node, in_pin.node) {
        return Err("Connection would create a cycle in the pipeline.".to_string());
    }
    let Some(src_node) = snarl.get_node(out_pin.node) else {
        return Err("Source node not found.".to_string());
    };
    let Some(dst_node) = snarl.get_node(in_pin.node) else {
        return Err("Target node not found.".to_string());
    };
    let Some(out_port) = src_node.tool.manifest.ports.outputs.get(out_pin.output) else {
        return Err("Invalid source output port.".to_string());
    };
    let Some(in_port) = dst_node.tool.manifest.ports.inputs.get(in_pin.input) else {
        return Err("Invalid target input port.".to_string());
    };
    let src_type = resolve_output_port_type(out_port, &src_node.parameters);
    is_port_compatible(
        &src_type,
        &in_port.port_type,
        &out_port.cardinality,
        &in_port.cardinality,
    )
}

fn find_magnetic_snap_target(
    snarl: &Snarl<BioNode>,
    origin: DragOrigin,
    pointer_graph: Pos2,
    in_pins: &HashMap<InPinId, CapturedPin>,
    out_pins: &HashMap<OutPinId, CapturedPin>,
    max_dist: f32,
) -> (Option<(DragSnapTarget, Pos2)>, Option<(Pos2, String)>) {
    let mut best_compat: Option<(f32, DragSnapTarget, Pos2)> = None;
    let mut best_incompat: Option<(f32, Pos2, String)> = None;

    match origin {
        DragOrigin::Out(out_id) => {
            let mut candidates: Vec<(InPinId, CapturedPin)> =
                in_pins.iter().map(|(&id, &p)| (id, p)).collect();
            candidates.sort_by_key(|(id, _)| (id.node, id.input));
            for (in_id, pin) in candidates {
                let d = pointer_graph.distance(pin.pos);
                if d > max_dist {
                    continue;
                }
                match check_pin_compatibility(snarl, out_id, in_id) {
                    Ok(()) => {
                        if best_compat.map_or(true, |(bd, _, _)| d < bd) {
                            best_compat = Some((d, DragSnapTarget::In(in_id), pin.pos));
                        }
                    }
                    Err(reason) if d <= max_dist * 0.85 => {
                        if best_incompat.as_ref().map_or(true, |(bd, _, _)| d < *bd) {
                            best_incompat = Some((d, pin.pos, reason));
                        }
                    }
                    Err(_) => {}
                }
            }
        }
        DragOrigin::In(in_id) => {
            let mut candidates: Vec<(OutPinId, CapturedPin)> =
                out_pins.iter().map(|(&id, &p)| (id, p)).collect();
            candidates.sort_by_key(|(id, _)| (id.node, id.output));
            for (out_id, pin) in candidates {
                let d = pointer_graph.distance(pin.pos);
                if d > max_dist {
                    continue;
                }
                match check_pin_compatibility(snarl, out_id, in_id) {
                    Ok(()) => {
                        if best_compat.map_or(true, |(bd, _, _)| d < bd) {
                            best_compat = Some((d, DragSnapTarget::Out(out_id), pin.pos));
                        }
                    }
                    Err(reason) if d <= max_dist * 0.85 => {
                        if best_incompat.as_ref().map_or(true, |(bd, _, _)| d < *bd) {
                            best_incompat = Some((d, pin.pos, reason));
                        }
                    }
                    Err(_) => {}
                }
            }
        }
    }

    if let Some((_, target, pos)) = best_compat {
        (Some((target, pos)), None)
    } else if let Some((_, pos, reason)) = best_incompat {
        (None, Some((pos, reason)))
    } else {
        (None, None)
    }
}

struct GraphFrameCapture {
    to_global: TSTransform,
    canvas_clip: Option<Rect>,
    painter: Option<Painter>,
    wire_slot: Option<ShapeIdx>,
    node_rects: HashMap<NodeId, Rect>,
    in_pins: HashMap<InPinId, CapturedPin>,
    out_pins: HashMap<OutPinId, CapturedPin>,
    side_hints: HashMap<(OutPinId, InPinId), bool>,
    routed_wires: Vec<(OutPinId, InPinId, Color32, Vec<Pos2>)>,
    prev_drag: Option<DragOrigin>,
    prev_snap: Option<(DragOrigin, DragSnapTarget)>,
}

impl Default for GraphFrameCapture {
    fn default() -> Self {
        Self {
            to_global: TSTransform::IDENTITY,
            canvas_clip: None,
            painter: None,
            wire_slot: None,
            node_rects: HashMap::new(),
            in_pins: HashMap::new(),
            out_pins: HashMap::new(),
            side_hints: HashMap::new(),
            routed_wires: Vec::new(),
            prev_drag: None,
            prev_snap: None,
        }
    }
}

struct BioPin {
    info: PinInfo,
    pin_ref: PinRef,
    drag_id: Id,
    connected: bool,
    drag_state: DragPinState,
    bg_surface: Color32,
    capture: Rc<RefCell<GraphFrameCapture>>,
}

impl SnarlPin for BioPin {
    fn pin_rect(&self, x: f32, y0: f32, y1: f32, size: f32) -> Rect {
        let y = (y0 + y1) * 0.5;
        Rect::from_center_size(pos2(x, y), vec2(size * 2.1, size * 2.1))
    }

    fn draw(
        mut self,
        snarl_style: &SnarlStyle,
        style: &Style,
        rect: Rect,
        painter: &Painter,
    ) -> PinWireInfo {
        let base_color = self
            .info
            .wire_color
            .unwrap_or_else(|| self.info.get_fill(snarl_style, style));
        let dragging = painter.ctx().is_being_dragged(self.drag_id);
        let entry = CapturedPin {
            pos: rect.center(),
            color: base_color,
            dragging,
        };
        {
            let mut cap = self.capture.borrow_mut();
            match self.pin_ref {
                PinRef::In(id) => {
                    cap.in_pins.insert(id, entry);
                }
                PinRef::Out(id) => {
                    cap.out_pins.insert(id, entry);
                }
            }
        }

        let visual_rect = Rect::from_center_size(rect.center(), rect.size() * 0.48);
        let r_base = visual_rect.width().min(visual_rect.height()) * 0.5;
        let effective_color = if self.drag_state == DragPinState::Incompatible {
            with_alpha(base_color, 72)
        } else {
            base_color
        };

        match self.drag_state {
            DragPinState::Origin => {
                painter.circle_stroke(
                    visual_rect.center(),
                    r_base + 3.2 * CRISP_SCALE,
                    Stroke::new(1.5 * CRISP_SCALE, with_alpha(base_color, 190)),
                );
            }
            DragPinState::CompatibleTarget => {
                painter.circle_filled(
                    visual_rect.center(),
                    r_base + 4.2 * CRISP_SCALE,
                    with_alpha(base_color, 58),
                );
                painter.circle_stroke(
                    visual_rect.center(),
                    r_base + 2.6 * CRISP_SCALE,
                    Stroke::new(1.25 * CRISP_SCALE, with_alpha(base_color, 210)),
                );
            }
            DragPinState::SnappedTarget => {
                painter.circle_filled(
                    visual_rect.center(),
                    r_base + 5.6 * CRISP_SCALE,
                    with_alpha(base_color, 90),
                );
                painter.circle_stroke(
                    visual_rect.center(),
                    r_base + 3.4 * CRISP_SCALE,
                    Stroke::new(2.0 * CRISP_SCALE, Color32::WHITE),
                );
            }
            DragPinState::Normal | DragPinState::Incompatible => {}
        }

        self.info = if self.connected {
            self.info
                .with_fill(effective_color)
                .with_stroke(Stroke::new(
                    1.5 * CRISP_SCALE,
                    if self.drag_state == DragPinState::Incompatible {
                        with_alpha(self.bg_surface, 140)
                    } else {
                        self.bg_surface
                    },
                ))
                .with_wire_color(base_color)
        } else {
            self.info
                .with_fill(self.bg_surface)
                .with_stroke(Stroke::new(2.0 * CRISP_SCALE, effective_color))
                .with_wire_color(base_color)
        };

        self.info.draw(snarl_style, style, visual_rect, painter)
    }
}

fn with_alpha(c: Color32, alpha: u8) -> Color32 {
    Color32::from_rgba_unmultiplied(c.r(), c.g(), c.b(), alpha)
}

fn segment_intersects_rect(a: Pos2, b: Pos2, r: Rect) -> bool {
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let mut t0 = 0.0_f32;
    let mut t1 = 1.0_f32;
    let checks = [
        (-dx, a.x - r.min.x),
        (dx, r.max.x - a.x),
        (-dy, a.y - r.min.y),
        (dy, r.max.y - a.y),
    ];
    for (p, q) in checks {
        if p.abs() <= 1e-6 {
            if q < 0.0 {
                return false;
            }
        } else {
            let t = q / p;
            if p < 0.0 {
                if t > t1 {
                    return false;
                }
                if t > t0 {
                    t0 = t;
                }
            } else {
                if t < t0 {
                    return false;
                }
                if t < t1 {
                    t1 = t;
                }
            }
        }
    }
    t0 <= t1
}

fn sample_cubic_span(out: &mut Vec<Pos2>, p0: Pos2, p1: Pos2, p2: Pos2, p3: Pos2, steps: usize) {
    if out.is_empty() || out.last().map_or(false, |prev| prev.distance(p0) > 0.25) {
        out.push(p0);
    }
    for i in 1..=steps {
        let t = (i as f32) / (steps as f32);
        let u = 1.0 - t;
        let p = (p0.to_vec2() * (u * u * u)
            + p1.to_vec2() * (3.0 * u * u * t)
            + p2.to_vec2() * (3.0 * u * t * t)
            + p3.to_vec2() * (t * t * t))
            .to_pos2();
        out.push(p);
    }
}

fn safe_clamp(val: f32, a: f32, b: f32) -> f32 {
    if !val.is_finite() || !a.is_finite() || !b.is_finite() {
        return val;
    }
    let lo = a.min(b);
    let hi = a.max(b);
    val.clamp(lo, hi)
}

fn direct_wire_points(from: Pos2, to: Pos2) -> Vec<Pos2> {
    if !from.x.is_finite() || !from.y.is_finite() || !to.x.is_finite() || !to.y.is_finite() {
        return Vec::new();
    }
    let dy = to.y - from.y;
    let abs_dy = dy.abs();
    let (c1, c2, total_dx) = if to.x >= from.x {
        let dx = to.x - from.x;
        let handle = safe_clamp(
            dx * 0.50 + (abs_dy * 0.12).min(48.0 * CRISP_SCALE),
            32.0 * CRISP_SCALE,
            180.0 * CRISP_SCALE,
        );
        (pos2(from.x + handle, from.y), pos2(to.x - handle, to.y), dx)
    } else {
        let dx = from.x - to.x;
        let h_ext = safe_clamp(
            dx * 0.35 + 48.0 * CRISP_SCALE,
            48.0 * CRISP_SCALE,
            160.0 * CRISP_SCALE,
        );
        let v_lift = if abs_dy < 80.0 * CRISP_SCALE {
            72.0 * CRISP_SCALE * if dy >= 0.0 { 1.0 } else { -1.0 }
        } else {
            0.0
        };
        (
            pos2(from.x + h_ext, from.y + v_lift * 0.35),
            pos2(to.x - h_ext, to.y - v_lift * 0.35),
            dx,
        )
    };
    let steps = ((total_dx + abs_dy) / (10.0 * CRISP_SCALE))
        .round()
        .clamp(20.0, 44.0) as usize;
    let mut pts = Vec::with_capacity(steps + 1);
    sample_cubic_span(&mut pts, from, c1, c2, to, steps);
    pts
}

fn cmp_rect(a: &Rect, b: &Rect) -> std::cmp::Ordering {
    a.min
        .x
        .total_cmp(&b.min.x)
        .then_with(|| a.min.y.total_cmp(&b.min.y))
        .then_with(|| a.max.x.total_cmp(&b.max.x))
        .then_with(|| a.max.y.total_cmp(&b.max.y))
}

fn build_obstacle_islands(
    node_rects: &HashMap<NodeId, Rect>,
    exclude_a: NodeId,
    exclude_b: NodeId,
    from: Pos2,
    to: Pos2,
    pad: f32,
) -> Vec<Rect> {
    let mut islands: Vec<Rect> = node_rects
        .iter()
        .filter(|(nid, _)| **nid != exclude_a && **nid != exclude_b)
        .filter_map(|(_, rect)| {
            if rect.contains(from) || rect.contains(to) {
                return None;
            }
            let candidates = [rect.expand(pad), rect.expand(4.0 * CRISP_SCALE), *rect];
            candidates
                .into_iter()
                .find(|cand| !cand.contains(from) && !cand.contains(to))
        })
        .collect();
    islands.sort_by(cmp_rect);

    loop {
        let mut merged = false;
        'outer: for i in 0..islands.len() {
            for j in (i + 1)..islands.len() {
                if islands[i].intersects(islands[j]) {
                    let u = islands[i].union(islands[j]);
                    if !u.contains(from) && !u.contains(to) {
                        islands[i] = u;
                        islands.swap_remove(j);
                        merged = true;
                        break 'outer;
                    }
                }
            }
        }
        if !merged {
            break;
        }
    }
    islands.sort_by(cmp_rect);
    islands
}

fn first_hit_obstacle(pts: &[Pos2], obstacles: &[Rect]) -> Option<Rect> {
    let mut best: Option<Rect> = None;
    for win in pts.windows(2) {
        for &obs in obstacles {
            if segment_intersects_rect(win[0], win[1], obs) {
                let replace = match best {
                    None => true,
                    Some(prev) => {
                        obs.min.x.total_cmp(&prev.min.x).is_lt()
                            || (obs.min.x == prev.min.x && obs.min.y.total_cmp(&prev.min.y).is_lt())
                    }
                };
                if replace {
                    best = Some(obs);
                }
            }
        }
    }
    best
}

#[allow(dead_code)]
pub fn route_wire_points(
    from: Pos2,
    to: Pos2,
    src_node: NodeId,
    dst_node: NodeId,
    lane_idx: usize,
    node_rects: &HashMap<NodeId, Rect>,
) -> Vec<Pos2> {
    route_wire_points_with_hint(from, to, src_node, dst_node, lane_idx, node_rects, None).0
}

pub fn route_custom_wire_points(from: Pos2, to: Pos2, waypoints: &[Pos2]) -> Vec<Pos2> {
    if !from.x.is_finite() || !from.y.is_finite() || !to.x.is_finite() || !to.y.is_finite() {
        return Vec::new();
    }
    let clean_mids: Vec<Pos2> = waypoints
        .iter()
        .copied()
        .filter(|wp| wp.x.is_finite() && wp.y.is_finite())
        .collect();
    sample_smooth_spline(from, &clean_mids, to)
}

fn sample_smooth_spline(from: Pos2, mids: &[Pos2], to: Pos2) -> Vec<Pos2> {
    if !from.x.is_finite() || !from.y.is_finite() || !to.x.is_finite() || !to.y.is_finite() {
        return Vec::new();
    }
    let mut pts: Vec<Pos2> = Vec::with_capacity(mids.len() + 2);
    pts.push(from);
    for &p in mids {
        if p.x.is_finite()
            && p.y.is_finite()
            && pts.last().map_or(true, |prev| prev.distance(p) >= 2.0 * CRISP_SCALE)
        {
            pts.push(p);
        }
    }
    if pts.last().map_or(true, |prev| prev.distance(to) >= 1.0 * CRISP_SCALE) {
        pts.push(to);
    } else if pts.len() >= 2 {
        *pts.last_mut().unwrap() = to;
    }

    if pts.len() <= 2 {
        return direct_wire_points(from, to);
    }

    let n = pts.len();
    let mut dirs: Vec<Vec2> = Vec::with_capacity(n);
    for i in 0..n {
        if i == 0 || i + 1 == n {
            dirs.push(vec2(1.0, 0.0));
        } else {
            let v = pts[i + 1] - pts[i - 1];
            let dir = if v.length_sq() > 1e-4 {
                v.normalized()
            } else {
                let d = pts[i] - pts[i - 1];
                if d.length_sq() > 1e-4 {
                    d.normalized()
                } else {
                    vec2(1.0, 0.0)
                }
            };
            dirs.push(dir);
        }
    }

    let mut out = Vec::with_capacity(n * 24);
    for i in 0..(n - 1) {
        let p0 = pts[i];
        let p3 = pts[i + 1];
        let seg_len = p0.distance(p3);
        if seg_len <= 1e-3 {
            continue;
        }
        let handle = (seg_len * 0.36).min(140.0 * CRISP_SCALE);
        let c1 = p0 + dirs[i] * handle;
        let c2 = p3 - dirs[i + 1] * handle;
        let steps = (seg_len / (8.0 * CRISP_SCALE)).round().clamp(14.0, 36.0) as usize;
        sample_cubic_span(&mut out, p0, c1, c2, p3, steps);
    }
    out
}

fn sample_horizontal_arch(from: Pos2, mids: &[Pos2], to: Pos2) -> Vec<Pos2> {
    if !from.x.is_finite() || !from.y.is_finite() || !to.x.is_finite() || !to.y.is_finite() {
        return Vec::new();
    }
    let mut pts: Vec<Pos2> = Vec::with_capacity(mids.len() + 2);
    pts.push(from);
    for &p in mids {
        if p.x.is_finite()
            && p.y.is_finite()
            && pts.last().map_or(true, |prev| prev.distance(p) >= 2.0 * CRISP_SCALE)
        {
            pts.push(p);
        }
    }
    if pts.last().map_or(true, |prev| prev.distance(to) >= 1.0 * CRISP_SCALE) {
        pts.push(to);
    } else if pts.len() >= 2 {
        *pts.last_mut().unwrap() = to;
    }
    if pts.len() <= 2 {
        return direct_wire_points(from, to);
    }
    let mut out = Vec::with_capacity(pts.len() * 24);
    for i in 0..(pts.len() - 1) {
        let p0 = pts[i];
        let p3 = pts[i + 1];
        let seg_len = p0.distance(p3);
        if seg_len <= 1e-3 {
            continue;
        }
        let dx = (p3.x - p0.x).abs();
        let h = (dx * 0.44)
            .max(seg_len * 0.25)
            .min(seg_len * 0.48)
            .min(130.0 * CRISP_SCALE);
        let dir = if p3.x >= p0.x { 1.0 } else { -1.0 };
        let c1 = pos2(p0.x + dir * h, p0.y);
        let c2 = pos2(p3.x - dir * h, p3.y);
        let steps = (seg_len / (8.0 * CRISP_SCALE)).round().clamp(14.0, 36.0) as usize;
        sample_cubic_span(&mut out, p0, c1, c2, p3, steps);
    }
    out
}

pub fn insert_waypoint_at_nearest_segment(
    from: Pos2,
    to: Pos2,
    waypoints: &mut Vec<Pos2>,
    pt: Pos2,
) -> usize {
    if waypoints.is_empty() {
        waypoints.push(pt);
        return 0;
    }
    let mut best_idx = waypoints.len();
    let mut best_dist = f32::INFINITY;
    for i in 0..=waypoints.len() {
        let a = if i == 0 { from } else { waypoints[i - 1] };
        let b = if i == waypoints.len() { to } else { waypoints[i] };
        let d = dist_sq_point_segment(pt, a, b);
        if d < best_dist {
            best_dist = d;
            best_idx = i;
        }
    }
    waypoints.insert(best_idx, pt);
    best_idx
}

pub fn route_wire_points_with_hint(
    from: Pos2,
    to: Pos2,
    src_node: NodeId,
    dst_node: NodeId,
    lane_idx: usize,
    node_rects: &HashMap<NodeId, Rect>,
    preferred_above: Option<bool>,
) -> (Vec<Pos2>, Option<bool>) {
    if !from.x.is_finite() || !from.y.is_finite() || !to.x.is_finite() || !to.y.is_finite() {
        return (Vec::new(), None);
    }
    let detect_islands =
        build_obstacle_islands(node_rects, src_node, dst_node, from, to, 6.0 * CRISP_SCALE);
    let pad = (8.0 + (lane_idx % 4) as f32 * 3.5) * CRISP_SCALE;
    let islands = build_obstacle_islands(node_rects, src_node, dst_node, from, to, pad);

    if to.x >= from.x + 12.0 * CRISP_SCALE {
        let direct = direct_wire_points(from, to);
        let Some(initial_obs) = first_hit_obstacle(&direct, &detect_islands) else {
            return (direct, None);
        };
        let initial_expanded = first_hit_obstacle(&direct, &islands).unwrap_or(initial_obs);

        let mid_span_x = (from.x + to.x) * 0.5;
        let x_lo = (from.x + 6.0 * CRISP_SCALE).min(mid_span_x);
        let x_hi = (to.x - 6.0 * CRISP_SCALE).max(mid_span_x);
        let clearance = 4.0 * CRISP_SCALE;

        let build_clump_candidate = |go_above: bool| -> (Vec<Pos2>, f32) {
            let raw_lx = safe_clamp(initial_expanded.min.x - 6.0 * CRISP_SCALE, x_lo, x_hi);
            let raw_rx = safe_clamp(initial_expanded.max.x + 6.0 * CRISP_SCALE, x_lo, x_hi);
            let mut clump_lx = raw_lx.min(raw_rx);
            let mut clump_rx = raw_lx.max(raw_rx);
            let mut clump_y = if go_above {
                initial_expanded.min.y - clearance
            } else {
                initial_expanded.max.y + clearance
            };

            let mut pts = Vec::new();
            for _ in 0..10 {
                let arch_pts = if (clump_rx - clump_lx) <= 85.0 * CRISP_SCALE {
                    vec![pos2((clump_lx + clump_rx) * 0.5, clump_y)]
                } else {
                    vec![pos2(clump_lx, clump_y), pos2(clump_rx, clump_y)]
                };
                pts = sample_horizontal_arch(from, &arch_pts, to);
                let Some(hit) = first_hit_obstacle(&pts, &islands) else {
                    break;
                };
                let h_lx = safe_clamp(hit.min.x - 6.0 * CRISP_SCALE, x_lo, x_hi);
                let h_rx = safe_clamp(hit.max.x + 6.0 * CRISP_SCALE, x_lo, x_hi);
                let next_lx = clump_lx.min(h_lx.min(h_rx));
                let next_rx = clump_rx.max(h_lx.max(h_rx));
                let step_y = if go_above {
                    hit.min.y - clearance
                } else {
                    hit.max.y + clearance
                };
                let next_y = if go_above {
                    clump_y.min(step_y) - 8.0 * CRISP_SCALE
                } else {
                    clump_y.max(step_y) + 8.0 * CRISP_SCALE
                };
                clump_lx = next_lx;
                clump_rx = next_rx;
                clump_y = next_y;
            }
            let blocked_penalty = if first_hit_obstacle(&pts, &detect_islands).is_some() {
                10_000.0
            } else if first_hit_obstacle(&pts, &islands).is_some() {
                500.0
            } else {
                0.0
            };
            let cost = (from.y - clump_y).abs() + (to.y - clump_y).abs() + blocked_penalty;
            (pts, cost)
        };

        let (above_pts, above_cost) = build_clump_candidate(true);
        let (below_pts, below_cost) = build_clump_candidate(false);

        let hysteresis = 24.0 * CRISP_SCALE;
        let choose_above = match preferred_above {
            Some(true) => above_cost <= below_cost + hysteresis,
            Some(false) => below_cost > above_cost + hysteresis,
            None => above_cost <= below_cost + 8.0 * CRISP_SCALE,
        };
        if choose_above {
            return (above_pts, Some(true));
        } else {
            return (below_pts, Some(false));
        }
    }

    // Backward or vertical connection: smooth C1-continuous Cubic Bézier wrap loop around nodes.
    let bulge = (24.0 + (lane_idx % 4) as f32 * 6.0) * CRISP_SCALE;
    let h_loop = bulge / 0.75;
    let corridor_min_x = to.x.min(from.x) - bulge - pad;
    let corridor_max_x = from.x.max(to.x) + bulge + pad;
    let mut relevant: Vec<Rect> = node_rects
        .values()
        .copied()
        .filter(|r| r.max.x + pad >= corridor_min_x && r.min.x - pad <= corridor_max_x)
        .collect();
    relevant.sort_by(cmp_rect);
    if relevant.is_empty() {
        relevant.push(Rect::from_two_pos(from, to));
    }

    let min_y = relevant.iter().map(|r| r.min.y).fold(f32::INFINITY, f32::min) - pad;
    let max_y = relevant
        .iter()
        .map(|r| r.max.y)
        .fold(f32::NEG_INFINITY, f32::max)
        + pad;

    let mut route_y_cands = vec![min_y, max_y];
    if let (Some(src_r), Some(dst_r)) = (node_rects.get(&src_node), node_rects.get(&dst_node)) {
        let gap_top = src_r.max.y.min(dst_r.max.y);
        let gap_bot = src_r.min.y.max(dst_r.min.y);
        if gap_bot - gap_top >= 2.0 * pad {
            let mid_y = (gap_top + gap_bot) * 0.5;
            let mid_rect = Rect::from_min_max(
                pos2(corridor_min_x, mid_y - 6.0 * CRISP_SCALE),
                pos2(corridor_max_x, mid_y + 6.0 * CRISP_SCALE),
            );
            if !relevant
                .iter()
                .any(|r| r.expand(pad * 0.65).intersects(mid_rect))
            {
                route_y_cands.push(mid_y);
            }
        }
    }

    let mut route_y = route_y_cands
        .into_iter()
        .min_by(|&a, &b| {
            let ca = (from.y - a).abs() + (to.y - a).abs();
            let cb = (from.y - b).abs() + (to.y - b).abs();
            ca.total_cmp(&cb)
        })
        .unwrap_or(min_y);

    let go_above_wrap = route_y < (from.y + to.y) * 0.5;
    let bow_sign = if go_above_wrap { -1.0 } else { 1.0 };

    let build_wrap_curve = |ry: f32| -> Vec<Pos2> {
        let span_y_1 = (ry - from.y).abs();
        let steps_1 = (span_y_1 / (8.0 * CRISP_SCALE)).round().clamp(14.0, 28.0) as usize;
        let span_y_3 = (ry - to.y).abs();
        let steps_3 = (span_y_3 / (8.0 * CRISP_SCALE)).round().clamp(14.0, 28.0) as usize;

        let p_out = pos2(from.x, ry);
        let p_in = pos2(to.x, ry);
        let dx_mid = (from.x - to.x).abs();
        let mut pts = Vec::with_capacity(steps_1 + steps_3 + 36);

        sample_cubic_span(
            &mut pts,
            from,
            pos2(from.x + h_loop, from.y),
            pos2(from.x + h_loop, ry),
            p_out,
            steps_1,
        );

        if dx_mid > 60.0 * CRISP_SCALE {
            let bow = (dx_mid * 0.045).clamp(6.0 * CRISP_SCALE, 16.0 * CRISP_SCALE) * bow_sign;
            let mid_ret = pos2((from.x + to.x) * 0.5, ry + bow);
            let h_half = (dx_mid * 0.22).clamp(16.0 * CRISP_SCALE, 120.0 * CRISP_SCALE);
            let steps_2 = (dx_mid / (14.0 * CRISP_SCALE)).round().clamp(12.0, 24.0) as usize;
            sample_cubic_span(
                &mut pts,
                p_out,
                pos2(p_out.x - h_half, p_out.y),
                pos2(mid_ret.x + h_half, mid_ret.y),
                mid_ret,
                steps_2,
            );
            sample_cubic_span(
                &mut pts,
                mid_ret,
                pos2(mid_ret.x - h_half, mid_ret.y),
                pos2(p_in.x + h_half, p_in.y),
                p_in,
                steps_2,
            );
        } else {
            let h_mid = (dx_mid * 0.35).clamp(12.0 * CRISP_SCALE, 40.0 * CRISP_SCALE);
            let steps_2 = 12_usize;
            sample_cubic_span(
                &mut pts,
                p_out,
                pos2(p_out.x - h_mid, p_out.y),
                pos2(p_in.x + h_mid, p_in.y),
                p_in,
                steps_2,
            );
        }

        sample_cubic_span(
            &mut pts,
            p_in,
            pos2(to.x - h_loop, ry),
            pos2(to.x - h_loop, to.y),
            to,
            steps_3,
        );
        pts
    };

    let mut pts = build_wrap_curve(route_y);
    let mut wrap_obs = islands.clone();
    if let Some(src_r) = node_rects.get(&src_node) {
        wrap_obs.push(src_r.shrink(2.0 * CRISP_SCALE));
    }
    if let Some(dst_r) = node_rects.get(&dst_node) {
        wrap_obs.push(dst_r.shrink(2.0 * CRISP_SCALE));
    }
    for _ in 0..6 {
        let mid_slice = if pts.len() > 6 {
            &pts[3..pts.len() - 3]
        } else {
            &pts[..]
        };
        let Some(hit) = first_hit_obstacle(mid_slice, &wrap_obs) else {
            break;
        };
        route_y = if go_above_wrap {
            route_y.min(hit.min.y - 8.0 * CRISP_SCALE) - 4.0 * CRISP_SCALE
        } else {
            route_y.max(hit.max.y + 8.0 * CRISP_SCALE) + 4.0 * CRISP_SCALE
        };
        pts = build_wrap_curve(route_y);
    }
    (pts, None)
}

#[cfg(test)]
fn sample_rounded_corridor(corners: &[Pos2], max_radius: f32) -> Vec<Pos2> {
    let mut dedup: Vec<Pos2> = Vec::with_capacity(corners.len());
    for &p in corners {
        if !p.x.is_finite() || !p.y.is_finite() {
            return Vec::new();
        }
        if dedup
            .last()
            .map_or(true, |prev| prev.distance(p) >= 1.0 * CRISP_SCALE)
        {
            dedup.push(p);
        }
    }
    if let (Some(&last_in), Some(last_kept)) = (corners.last(), dedup.last_mut()) {
        if last_kept.distance(last_in) > 1e-3 && last_kept.distance(last_in) < 1.0 * CRISP_SCALE {
            *last_kept = last_in;
        }
    }

    let mut clean: Vec<Pos2> = Vec::with_capacity(dedup.len());
    for (idx, &p) in dedup.iter().enumerate() {
        if idx == 0 || idx + 1 == dedup.len() {
            clean.push(p);
            continue;
        }
        let prev = *clean.last().unwrap();
        let next = dedup[idx + 1];
        let d_in = prev.distance(p);
        let d_out = p.distance(next);
        if d_in <= 1e-3 || d_out <= 1e-3 {
            continue;
        }
        let u_in = (p - prev) / d_in;
        let u_out = (next - p) / d_out;
        if u_in.dot(u_out) > 0.999 {
            continue;
        }
        clean.push(p);
    }

    if clean.len() <= 2 {
        return clean;
    }

    let mut out = Vec::with_capacity(clean.len() * 14);
    out.push(clean[0]);
    let kappa = 0.58_f32;

    for i in 1..clean.len() - 1 {
        let prev = clean[i - 1];
        let curr = clean[i];
        let next = clean[i + 1];
        let d_in = prev.distance(curr);
        let d_out = curr.distance(next);
        if d_in <= 1e-3 || d_out <= 1e-3 {
            continue;
        }
        let r = max_radius.min(0.48 * d_in).min(0.48 * d_out).max(0.0);
        if r <= 0.5 * CRISP_SCALE {
            out.push(curr);
            continue;
        }
        let u_in = (prev - curr) / d_in;
        let u_out = (next - curr) / d_out;
        let q_in = curr + u_in * r;
        let q_out = curr + u_out * r;
        let c1 = q_in + (curr - q_in) * kappa;
        let c2 = q_out + (curr - q_out) * kappa;
        let steps = (r / (2.5 * CRISP_SCALE)).round().clamp(10.0, 16.0) as usize;
        sample_cubic_span(&mut out, q_in, c1, c2, q_out, steps);
    }

    let final_pt = *clean.last().unwrap();
    if out
        .last()
        .map_or(true, |p| p.distance(final_pt) > 0.25 * CRISP_SCALE)
    {
        out.push(final_pt);
    }
    out
}

fn polyline_point_and_tangent_at(pts: &[Pos2], fraction: f32) -> Option<(Pos2, egui::Vec2, f32)> {
    if pts.len() < 2 {
        return None;
    }
    let mut total_len = 0.0_f32;
    for win in pts.windows(2) {
        let d = win[0].distance(win[1]);
        if !d.is_finite() {
            return None;
        }
        total_len += d;
    }
    if total_len <= 1e-3 {
        return None;
    }
    let target = safe_clamp(fraction, 0.0, 1.0) * total_len;
    let mut acc = 0.0_f32;
    let mut last_valid: Option<(Pos2, egui::Vec2)> = None;
    for win in pts.windows(2) {
        let delta = win[1] - win[0];
        let seg_len = delta.length();
        if seg_len <= 1e-6 {
            continue;
        }
        let tangent = delta / seg_len;
        last_valid = Some((win[1], tangent));
        if acc + seg_len >= target {
            let t = safe_clamp((target - acc) / seg_len, 0.0, 1.0);
            return Some((win[0] + delta * t, tangent, total_len));
        }
        acc += seg_len;
    }
    last_valid.map(|(p, tan)| (p, tan, total_len))
}

fn chevron_shape(pos: Pos2, tangent: egui::Vec2, size: f32, stroke: Stroke) -> Shape {
    let dir = if tangent.length_sq() > 1e-6 {
        tangent.normalized()
    } else {
        vec2(1.0, 0.0)
    };
    let perp = vec2(-dir.y, dir.x);
    let tip = pos + dir * (size * 0.42);
    let back = dir * (size * 0.85);
    let wing = perp * (size * 0.58);
    Shape::Path(PathShape::line(vec![tip - back + wing, tip, tip - back - wing], stroke))
}

fn append_dashed_polyline(
    shapes: &mut Vec<Shape>,
    pts: &[Pos2],
    dash: f32,
    gap: f32,
    stroke: Stroke,
) {
    if pts.len() < 2 || dash <= 0.0 || gap < 0.0 {
        return;
    }
    let mut drawing = true;
    let mut rem = dash;
    let mut cur_dash: Vec<Pos2> = vec![pts[0]];

    for win in pts.windows(2) {
        let mut a = win[0];
        let b = win[1];
        let mut seg_rem = a.distance(b);
        if !seg_rem.is_finite() || seg_rem <= 1e-4 {
            continue;
        }
        let dir = (b - a) / seg_rem;

        while seg_rem > 1e-4 {
            if seg_rem < rem {
                if drawing {
                    cur_dash.push(b);
                }
                rem -= seg_rem;
                seg_rem = 0.0;
            } else {
                let split = a + dir * rem;
                if drawing {
                    cur_dash.push(split);
                    if cur_dash.len() >= 2 {
                        shapes.push(Shape::Path(PathShape::line(cur_dash.clone(), stroke)));
                    }
                    cur_dash.clear();
                    drawing = false;
                    rem = gap;
                } else {
                    drawing = true;
                    rem = dash;
                    cur_dash.push(split);
                }
                a = split;
                seg_rem = a.distance(b);
            }
        }
    }

    if drawing && cur_dash.len() >= 2 {
        shapes.push(Shape::Path(PathShape::line(cur_dash, stroke)));
    }
}

fn dist_sq_point_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let len2 = ab.length_sq();
    if len2 <= 1e-6 {
        return p.distance_sq(a);
    }
    let t = safe_clamp((p - a).dot(ab) / len2, 0.0, 1.0);
    p.distance_sq(a + ab * t)
}

fn polyline_distance(p: Pos2, pts: &[Pos2]) -> f32 {
    if pts.len() < 2 {
        return f32::INFINITY;
    }
    pts.windows(2)
        .map(|w| dist_sq_point_segment(p, w[0], w[1]))
        .fold(f32::INFINITY, f32::min)
        .sqrt()
}

fn closest_point_on_polyline(p: Pos2, pts: &[Pos2]) -> Option<Pos2> {
    if pts.len() < 2 || !p.x.is_finite() || !p.y.is_finite() {
        return None;
    }
    let mut best_d2 = f32::INFINITY;
    let mut best_pt = None;
    for w in pts.windows(2) {
        let a = w[0];
        let b = w[1];
        let ab = b - a;
        let len2 = ab.length_sq();
        let cand = if len2 <= 1e-6 {
            a
        } else {
            let t = safe_clamp((p - a).dot(ab) / len2, 0.0, 1.0);
            a + ab * t
        };
        let d2 = p.distance_sq(cand);
        if d2 < best_d2 {
            best_d2 = d2;
            best_pt = Some(cand);
        }
    }
    best_pt
}

#[derive(Clone, Copy)]
struct ActiveWireBendDrag {
    out_pin: OutPinId,
    in_pin: InPinId,
    wp_idx: usize,
}

#[derive(Clone, Copy)]
struct WireContextMenuState {
    out_pin: OutPinId,
    in_pin: InPinId,
    graph_pos: Pos2,
    screen_pos: Pos2,
    just_opened: bool,
}

#[derive(Clone, Copy)]
struct GroupEditorState {
    group_idx: usize,
    screen_pos: Pos2,
    just_opened: bool,
}

pub struct BioViewer<'a> {
    pub snarl_id: egui::Id,
    pub palette: Palette,
    pub catalog: &'a [ToolSummary],
    pub hardware: Option<&'a HostHardware>,
    pub default_cpu_cores: Option<u32>,
    pub selected_node: &'a mut Option<NodeId>,
    pub banner: &'a mut Option<(bool, String)>,
    pub next_counter: &'a mut usize,
    pub wire_waypoints: &'a mut HashMap<(OutPinId, InPinId), Vec<Pos2>>,
    pub groups: &'a mut Vec<PresetGroup>,
    capture: Rc<RefCell<GraphFrameCapture>>,
}

impl<'a> BioViewer<'a> {
    pub fn new(
        snarl_id: egui::Id,
        palette: Palette,
        catalog: &'a [ToolSummary],
        hardware: Option<&'a HostHardware>,
        default_cpu_cores: Option<u32>,
        selected_node: &'a mut Option<NodeId>,
        banner: &'a mut Option<(bool, String)>,
        next_counter: &'a mut usize,
        wire_waypoints: &'a mut HashMap<(OutPinId, InPinId), Vec<Pos2>>,
        groups: &'a mut Vec<PresetGroup>,
    ) -> Self {
        Self {
            snarl_id,
            palette,
            catalog,
            hardware,
            default_cpu_cores,
            selected_node,
            banner,
            next_counter,
            wire_waypoints,
            groups,
            capture: Rc::new(RefCell::new(GraphFrameCapture::default())),
        }
    }

    fn ensure_routed_wires(
        snarl: &Snarl<BioNode>,
        cap: &mut GraphFrameCapture,
        wire_waypoints: &HashMap<(OutPinId, InPinId), Vec<Pos2>>,
    ) {
        if !cap.routed_wires.is_empty() {
            return;
        }
        let mut wires: Vec<(OutPinId, InPinId)> = snarl.wires().collect();
        wires.sort_by_key(|&(o, i)| (o.node, o.output, i.node, i.input));
        let active_set: HashSet<(OutPinId, InPinId)> = wires.iter().copied().collect();
        cap.side_hints.retain(|k, _| active_set.contains(k));

        for (lane_idx, &(out_pin, in_pin)) in wires.iter().enumerate() {
            let (Some(&from_pin), Some(&to_pin)) =
                (cap.out_pins.get(&out_pin), cap.in_pins.get(&in_pin))
            else {
                continue;
            };
            let pts = if let Some(wps) = wire_waypoints
                .get(&(out_pin, in_pin))
                .filter(|v| !v.is_empty())
            {
                cap.side_hints.remove(&(out_pin, in_pin));
                route_custom_wire_points(from_pin.pos, to_pin.pos, wps)
            } else {
                let prev_hint = cap.side_hints.get(&(out_pin, in_pin)).copied();
                let (routed, next_hint) = route_wire_points_with_hint(
                    from_pin.pos,
                    to_pin.pos,
                    out_pin.node,
                    in_pin.node,
                    lane_idx,
                    &cap.node_rects,
                    prev_hint,
                );
                if let Some(h) = next_hint {
                    cap.side_hints.insert((out_pin, in_pin), h);
                } else {
                    cap.side_hints.remove(&(out_pin, in_pin));
                }
                routed
            };
            cap.routed_wires.push((out_pin, in_pin, from_pin.color, pts));
        }
    }

    fn hovered_wire_at(ptr: Pos2, cap: &GraphFrameCapture) -> Option<(OutPinId, InPinId)> {
        if cap
            .node_rects
            .values()
            .any(|r| r.expand(6.0 * CRISP_SCALE).contains(ptr))
        {
            return None;
        }
        cap.routed_wires
            .iter()
            .find(|(_, _, _, pts)| polyline_distance(ptr, pts) <= 7.0 * CRISP_SCALE)
            .map(|(out_pin, in_pin, _, _)| (*out_pin, *in_pin))
    }

    pub fn finish_routed_wires(
        &mut self,
        ctx: &egui::Context,
        snarl: &mut Snarl<BioNode>,
    ) -> TSTransform {
        let active_wires: HashSet<(OutPinId, InPinId)> = snarl.wires().collect();
        self.wire_waypoints
            .retain(|k, wps| active_wires.contains(k) && !wps.is_empty());

        let mut cap = self.capture.borrow_mut();
        Self::ensure_routed_wires(snarl, &mut cap, self.wire_waypoints);
        let to_global = cap.to_global;
        let has_valid_inv = to_global.scaling.is_finite() && to_global.scaling.abs() > 1e-6;
        let pointer_screen = ctx.input(|i| i.pointer.latest_pos());
        let pointer_graph = if has_valid_inv {
            pointer_screen
                .map(|p| to_global.inverse() * p)
                .filter(|p| p.x.is_finite() && p.y.is_finite())
        } else {
            None
        };

        let mut active_drag: Option<(DragOrigin, Pos2, Color32)> = None;
        for (&out_id, pin) in &cap.out_pins {
            if pin.dragging {
                active_drag = Some((DragOrigin::Out(out_id), pin.pos, pin.color));
                break;
            }
        }
        if active_drag.is_none() {
            for (&in_id, pin) in &cap.in_pins {
                if pin.dragging {
                    active_drag = Some((DragOrigin::In(in_id), pin.pos, pin.color));
                    break;
                }
            }
        }

        let grp_menu_key = self.snarl_id.with("grp_editor");
        let grp_rect_key = self.snarl_id.with("grp_editor_rect");
        let mut grp_editor = ctx.data(|d| d.get_temp::<GroupEditorState>(grp_menu_key));
        let grp_editor_rect = if grp_editor.is_some() {
            ctx.data(|d| d.get_temp::<Rect>(grp_rect_key))
        } else {
            None
        };
        let pointer_blocked_by_grp_popup = grp_editor.is_some()
            && grp_editor_rect.map_or(true, |r| {
                pointer_screen.map_or(false, |p| r.expand(4.0).contains(p))
            });

        let canvas_screen = cap
            .canvas_clip
            .map(|r| Rect::from_min_max(to_global * r.min, to_global * r.max))
            .unwrap_or_else(|| ctx.content_rect());
        let port_legend_rect =
            ctx.data(|d| d.get_temp::<Rect>(egui::Id::new("localbiolab_port_legend_rect")));
        let canvas_toolbar_rect =
            ctx.data(|d| d.get_temp::<Rect>(egui::Id::new("localbiolab_canvas_toolbar_rect")));
        let hud_rects: [Option<Rect>; 2] = [port_legend_rect, canvas_toolbar_rect];
        let in_hud = |pt: Pos2| hud_rects.iter().flatten().any(|r| r.expand(2.0).contains(pt));
        let canvas_modal_open = ctx.data(|d| {
            d.get_temp::<bool>(egui::Id::new("localbiolab_canvas_modal_open"))
                .unwrap_or(false)
        });
        let pointer_in_hud = canvas_modal_open
            || pointer_screen.map_or(false, |p| !canvas_screen.contains(p) || in_hud(p));

        // Interactive draggable waypoint handles for user-segmented wires.
        let drag_key = self.snarl_id.with("active_wp_drag");
        let mut next_wp_drag = if has_valid_inv && ctx.input(|i| i.pointer.primary_down()) {
            ctx.data(|d| d.get_temp::<ActiveWireBendDrag>(drag_key))
        } else {
            None
        };
        let mut wp_hovered_or_dragged = false;
        if let Some(drag) = next_wp_drag {
            if let (Some(wps), Some(ptr_s)) = (
                self.wire_waypoints.get_mut(&(drag.out_pin, drag.in_pin)),
                pointer_screen,
            ) {
                if drag.wp_idx < wps.len() {
                    let next_g = to_global.inverse() * ptr_s;
                    if next_g.x.is_finite() && next_g.y.is_finite() {
                        wps[drag.wp_idx] = next_g;
                        wp_hovered_or_dragged = true;
                        ctx.set_cursor_icon(egui::CursorIcon::Grabbing);
                        ctx.request_repaint();
                    }
                } else {
                    next_wp_drag = None;
                }
            } else {
                next_wp_drag = None;
            }
        }
        let mut wp_to_remove: Option<((OutPinId, InPinId), usize)> = None;
        if !self.wire_waypoints.is_empty() && has_valid_inv && !canvas_modal_open {
            let mut keys: Vec<(OutPinId, InPinId)> = self.wire_waypoints.keys().copied().collect();
            keys.sort_by_key(|&(o, i)| (o.node, o.output, i.node, i.input));
            let hit_r = 10.0_f32;
            let inv = to_global.inverse();

            for key in keys {
                let wire_color = cap
                    .out_pins
                    .get(&key.0)
                    .map(|p| p.color)
                    .unwrap_or(self.palette.accent);
                let Some(wps) = self.wire_waypoints.get_mut(&key) else {
                    continue;
                };
                for (wp_idx, wp) in wps.iter_mut().enumerate() {
                    let scr = to_global * *wp;
                    if !scr.x.is_finite() || !scr.y.is_finite() {
                        continue;
                    }
                    let is_active_this = next_wp_drag
                        .map_or(false, |d| d.out_pin == key.0 && d.in_pin == key.1 && d.wp_idx == wp_idx);
                    if !canvas_screen.contains(scr)
                        || in_hud(scr)
                        || grp_editor_rect.map_or(false, |r| r.expand(4.0).contains(scr))
                        || (!is_active_this
                            && cap
                                .node_rects
                                .values()
                                .any(|nr| nr.expand(4.0 * CRISP_SCALE).contains(*wp)))
                    {
                        continue;
                    }
                    let area_id = self.snarl_id.with(("wire_wp", key.0, key.1, wp_idx));
                    egui::Area::new(area_id)
                        .order(Order::Middle)
                        .fixed_pos(scr - vec2(hit_r, hit_r))
                        .show(ctx, |ui| {
                            let (hrect, resp) = ui.allocate_exact_size(
                                vec2(hit_r * 2.0, hit_r * 2.0),
                                egui::Sense::click_and_drag(),
                            );
                            if resp.is_pointer_button_down_on()
                                && ctx.input(|i| i.pointer.primary_pressed())
                            {
                                next_wp_drag = Some(ActiveWireBendDrag {
                                    out_pin: key.0,
                                    in_pin: key.1,
                                    wp_idx,
                                });
                            }
                            if resp.dragged() {
                                wp_hovered_or_dragged = true;
                                ctx.set_cursor_icon(egui::CursorIcon::Grabbing);
                                if let Some(ptr_s) = ctx.input(|i| i.pointer.latest_pos()) {
                                    let next_g = inv * ptr_s;
                                    if next_g.x.is_finite() && next_g.y.is_finite() {
                                        *wp = next_g;
                                        ctx.request_repaint();
                                    }
                                }
                            } else if resp.hovered() || is_active_this {
                                wp_hovered_or_dragged = true;
                                ctx.set_cursor_icon(if is_active_this {
                                    egui::CursorIcon::Grabbing
                                } else {
                                    egui::CursorIcon::Grab
                                });
                            }

                            if resp.double_clicked() || resp.secondary_clicked() {
                                wp_to_remove = Some((key, wp_idx));
                            }

                            let highlighted = resp.hovered() || resp.dragged() || is_active_this;
                            let p = ui.painter();
                            if highlighted {
                                let vis_r = 5.0;
                                p.circle_filled(
                                    hrect.center(),
                                    vis_r + 1.4,
                                    with_alpha(self.palette.bg_canvas, 210),
                                );
                                p.circle_filled(hrect.center(), vis_r, with_alpha(wire_color, 235));
                                p.circle_stroke(
                                    hrect.center(),
                                    vis_r,
                                    Stroke::new(1.2_f32, with_alpha(self.palette.ink, 175)),
                                );
                            } else {
                                let vis_r = 2.8;
                                p.circle_filled(
                                    hrect.center(),
                                    vis_r + 1.0,
                                    with_alpha(self.palette.bg_canvas, 180),
                                );
                                p.circle_filled(hrect.center(), vis_r, with_alpha(wire_color, 130));
                            }
                            resp.on_hover_text(
                                "Drag to move bend  •  Double-click or right-click to remove",
                            );
                        });
                }
            }
        }
        if let Some((key, idx)) = wp_to_remove {
            if let Some(wps) = self.wire_waypoints.get_mut(&key) {
                if idx < wps.len() {
                    wps.remove(idx);
                }
                if wps.is_empty() {
                    self.wire_waypoints.remove(&key);
                }
            }
            ctx.request_repaint();
        }

        let any_pin_dragging = active_drag.is_some();
        let hovered_wire = if !any_pin_dragging
            && !wp_hovered_or_dragged
            && !pointer_blocked_by_grp_popup
            && !pointer_in_hud
            && grp_editor.is_none()
        {
            pointer_graph.and_then(|ptr| Self::hovered_wire_at(ptr, &cap))
        } else {
            None
        };
        if hovered_wire.is_some() && !wp_hovered_or_dragged {
            ctx.set_cursor_icon(egui::CursorIcon::PointingHand);
        }

        let dark = self.palette.is_dark;
        let bg = self.palette.bg_canvas;
        let casing_color = with_alpha(bg, 225);
        let has_selection = self.selected_node.is_some();
        let selected_node = *self.selected_node;

        let mut tiered_wires: Vec<(u8, usize, bool, bool, bool)> =
            Vec::with_capacity(cap.routed_wires.len());
        for (idx, (out_pin, in_pin, _, pts)) in cap.routed_wires.iter().enumerate() {
            if pts.len() < 2 {
                continue;
            }
            let is_hovered = hovered_wire == Some((*out_pin, *in_pin));
            let is_selected = selected_node.map_or(false, |sel| {
                out_pin.node == sel || in_pin.node == sel
            });
            let is_running = snarl
                .get_node(out_pin.node)
                .and_then(|n| n.run_status.as_deref())
                == Some("Running...")
                || snarl
                    .get_node(in_pin.node)
                    .and_then(|n| n.run_status.as_deref())
                    == Some("Running...");
            let tier = if is_hovered {
                2
            } else if is_selected || is_running {
                1
            } else {
                0
            };
            tiered_wires.push((tier, idx, is_hovered, is_selected, is_running));
        }
        tiered_wires.sort_by_key(|&(tier, idx, _, _, _)| (tier, idx));

        let mut shapes = Vec::with_capacity(tiered_wires.len() * 4 + 8);
        for &(_tier, idx, is_hovered, is_selected, is_running) in &tiered_wires {
            let (_out_pin, _in_pin, color, pts) = &cap.routed_wires[idx];
            let (alpha, width, halo): (u8, f32, Option<(f32, u8)>) = if is_hovered {
                (
                    255,
                    2.8 * CRISP_SCALE,
                    Some((2.8 * CRISP_SCALE + 5.0 * CRISP_SCALE, if dark { 52 } else { 44 })),
                )
            } else if is_selected || is_running {
                let h = if is_selected {
                    Some((2.3 * CRISP_SCALE + 3.2 * CRISP_SCALE, if dark { 34 } else { 28 }))
                } else {
                    None
                };
                (245, 2.3 * CRISP_SCALE, h)
            } else if has_selection {
                (if dark { 105 } else { 115 }, 1.8 * CRISP_SCALE, None)
            } else {
                (if dark { 205 } else { 215 }, 2.0 * CRISP_SCALE, None)
            };

            shapes.push(Shape::Path(PathShape::line(
                pts.clone(),
                Stroke::new(width + 2.6 * CRISP_SCALE, casing_color),
            )));
            if let Some((halo_w, halo_a)) = halo {
                shapes.push(Shape::Path(PathShape::line(
                    pts.clone(),
                    Stroke::new(halo_w, with_alpha(*color, halo_a)),
                )));
            }
            let core_color = with_alpha(*color, alpha);
            shapes.push(Shape::Path(PathShape::line(
                pts.clone(),
                Stroke::new(width, core_color),
            )));

            if let Some((mid_pos, tangent, total_len)) = polyline_point_and_tangent_at(pts, 0.52) {
                if total_len >= 64.0 * CRISP_SCALE {
                    let chev_size = 4.5 * CRISP_SCALE;
                    let chev_w = 1.6 * CRISP_SCALE;
                    shapes.push(chevron_shape(
                        mid_pos,
                        tangent,
                        chev_size,
                        Stroke::new(chev_w + 2.0 * CRISP_SCALE, casing_color),
                    ));
                    shapes.push(chevron_shape(
                        mid_pos,
                        tangent,
                        chev_size,
                        Stroke::new(chev_w, core_color),
                    ));
                }
            }
        }

        if let (Some(painter), Some(slot)) = (&cap.painter, cap.wire_slot) {
            painter.set(slot, Shape::Vec(shapes));
        }

        let fg_painter = ctx.layer_painter(LayerId::new(Order::Foreground, self.snarl_id.with("wire_fg")));

        let menu_key = self.snarl_id.with("wire_ctx_menu");
        let mut wire_menu = ctx.data(|d| d.get_temp::<WireContextMenuState>(menu_key));

        // Hovered wire actions: direct drag-to-bend (+) handle, double-click to segment, right-click menu, tooltip
        if let Some((out_pin, in_pin)) = hovered_wire {
            if wire_menu.is_none() && next_wp_drag.is_none() && has_valid_inv {
                if let (Some(ptr_g), Some(from_pin), Some(to_pin)) =
                    (pointer_graph, cap.out_pins.get(&out_pin), cap.in_pins.get(&in_pin))
                {
                    let wire_entry = cap
                        .routed_wires
                        .iter()
                        .find(|(o, i, _, _)| *o == out_pin && *i == in_pin);
                    if let Some((_, _, wire_col, pts)) = wire_entry {
                        if let Some(snap_g) = closest_point_on_polyline(ptr_g, pts) {
                            let scr_pt = to_global * snap_g;
                            let near_end = scr_pt.distance(to_global * from_pin.pos) < 18.0
                                || scr_pt.distance(to_global * to_pin.pos) < 18.0;
                            let near_wp = self
                                .wire_waypoints
                                .get(&(out_pin, in_pin))
                                .map_or(false, |wps| {
                                    wps.iter().any(|wp| scr_pt.distance(to_global * *wp) < 18.0)
                                });
                            if !near_end
                                && !near_wp
                                && scr_pt.x.is_finite()
                                && scr_pt.y.is_finite()
                                && canvas_screen.contains(scr_pt)
                                && !in_hud(scr_pt)
                                && !cap
                                    .node_rects
                                    .values()
                                    .any(|nr| nr.expand(4.0 * CRISP_SCALE).contains(snap_g))
                            {
                                let handle_r = 11.0_f32;
                                egui::Area::new(self.snarl_id.with("wire_add_bend_handle"))
                                    .order(Order::Middle)
                                    .fixed_pos(scr_pt - vec2(handle_r, handle_r))
                                    .show(ctx, |ui| {
                                        let (hrect, resp) = ui.allocate_exact_size(
                                            vec2(handle_r * 2.0, handle_r * 2.0),
                                            egui::Sense::click_and_drag(),
                                        );
                                        if resp.hovered() {
                                            wp_hovered_or_dragged = true;
                                            ctx.set_cursor_icon(egui::CursorIcon::Grab);
                                        }
                                        let p = ui.painter();
                                        let c = hrect.center();
                                        let r = if resp.hovered() { 6.5 } else { 5.5 };
                                        p.circle_filled(
                                            c,
                                            r,
                                            with_alpha(self.palette.bg_surface, 225),
                                        );
                                        p.circle_stroke(
                                            c,
                                            r,
                                            Stroke::new(1.2_f32, with_alpha(*wire_col, 190)),
                                        );
                                        let arm = 2.8;
                                        let cross_col = with_alpha(*wire_col, 210);
                                        p.line_segment(
                                            [c - vec2(arm, 0.0), c + vec2(arm, 0.0)],
                                            Stroke::new(1.3_f32, cross_col),
                                        );
                                        p.line_segment(
                                            [c - vec2(0.0, arm), c + vec2(0.0, arm)],
                                            Stroke::new(1.3_f32, cross_col),
                                        );
                                        if resp.is_pointer_button_down_on()
                                            && ctx.input(|i| i.pointer.primary_pressed())
                                        {
                                            let wps = self
                                                .wire_waypoints
                                                .entry((out_pin, in_pin))
                                                .or_default();
                                            let mut insert_pt = snap_g;
                                            if let Some(ptr_s) = pointer_screen {
                                                let cur_g = to_global.inverse() * ptr_s;
                                                if cur_g.x.is_finite() && cur_g.y.is_finite() {
                                                    insert_pt = cur_g;
                                                }
                                            }
                                            let wp_idx = insert_waypoint_at_nearest_segment(
                                                from_pin.pos,
                                                to_pin.pos,
                                                wps,
                                                insert_pt,
                                            );
                                            next_wp_drag = Some(ActiveWireBendDrag {
                                                out_pin,
                                                in_pin,
                                                wp_idx,
                                            });
                                            wp_hovered_or_dragged = true;
                                            ctx.set_cursor_icon(egui::CursorIcon::Grabbing);
                                            ctx.request_repaint();
                                        }
                                    });
                            }
                        }
                    }
                }
            }

            if ctx.input(|i| i.pointer.button_double_clicked(PointerButton::Primary)) {
                if let (Some(ptr_g), Some(from_pin), Some(to_pin)) =
                    (pointer_graph, cap.out_pins.get(&out_pin), cap.in_pins.get(&in_pin))
                {
                    let wps = self.wire_waypoints.entry((out_pin, in_pin)).or_default();
                    insert_waypoint_at_nearest_segment(from_pin.pos, to_pin.pos, wps, ptr_g);
                    wire_menu = None;
                    ctx.request_repaint();
                }
            } else if ctx.input(|i| i.pointer.secondary_clicked()) {
                if let (Some(ptr_g), Some(ptr_s)) = (pointer_graph, pointer_screen) {
                    wire_menu = Some(WireContextMenuState {
                        out_pin,
                        in_pin,
                        graph_pos: ptr_g,
                        screen_pos: ptr_s,
                        just_opened: true,
                    });
                }
            }

            if wire_menu.is_none() && next_wp_drag.is_none() {
                if let (Some(src), Some(dst), Some(ptr_s)) =
                    (snarl.get_node(out_pin.node), snarl.get_node(in_pin.node), pointer_screen)
                {
                    if let (Some(op), Some(ip)) = (
                        src.tool.manifest.ports.outputs.get(out_pin.output),
                        dst.tool.manifest.ports.inputs.get(in_pin.input),
                    ) {
                        let pt = resolve_output_port_type(op, &src.parameters);
                        let tip = format!(
                            "{} -> {} ({pt})  •  Drag + to bend  •  Right-click for options",
                            op.label, ip.label
                        );
                        let galley = fg_painter.layout_no_wrap(
                            tip,
                            FontId::proportional(11.5),
                            self.palette.ink,
                        );
                        let pad = vec2(10.0, 5.0);
                        let tip_rect = Rect::from_min_size(
                            ptr_s + vec2(14.0, -28.0),
                            galley.size() + pad * 2.0,
                        );
                        fg_painter.rect(
                            tip_rect,
                            6.0,
                            with_alpha(self.palette.bg_surface, 240),
                            Stroke::new(1.0_f32, self.palette.border),
                            egui::StrokeKind::Outside,
                        );
                        fg_painter.galley(tip_rect.min + pad, galley, self.palette.ink);
                    }
                }
            }
        }

        let mut disconnect_target: Option<(OutPinId, InPinId)> = None;
        if let Some(mut menu) = wire_menu {
            if !active_wires.contains(&(menu.out_pin, menu.in_pin))
                || ctx.input(|i| i.key_pressed(egui::Key::Escape))
            {
                wire_menu = None;
            } else {
                let mut close_menu = false;
                let has_custom = self
                    .wire_waypoints
                    .get(&(menu.out_pin, menu.in_pin))
                    .map_or(false, |v| !v.is_empty());
                let area_resp = egui::Area::new(self.snarl_id.with("wire_ctx_popup"))
                    .order(Order::Foreground)
                    .fixed_pos(menu.screen_pos + vec2(4.0, 4.0))
                    .show(ctx, |ui| {
                        egui::Frame::new()
                            .fill(self.palette.bg_panel)
                            .stroke(Stroke::new(1.0_f32, self.palette.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(6))
                            .show(ui, |ui| {
                                ui.set_min_width(172.0);
                                if ui.button("Add bend point here").clicked() {
                                    if let (Some(from_pin), Some(to_pin)) = (
                                        cap.out_pins.get(&menu.out_pin),
                                        cap.in_pins.get(&menu.in_pin),
                                    ) {
                                        let wps = self
                                            .wire_waypoints
                                            .entry((menu.out_pin, menu.in_pin))
                                            .or_default();
                                        insert_waypoint_at_nearest_segment(
                                            from_pin.pos,
                                            to_pin.pos,
                                            wps,
                                            menu.graph_pos,
                                        );
                                        ctx.request_repaint();
                                    }
                                    close_menu = true;
                                }
                                if has_custom && ui.button("Reset to auto-route").clicked() {
                                    self.wire_waypoints.remove(&(menu.out_pin, menu.in_pin));
                                    close_menu = true;
                                    ctx.request_repaint();
                                }
                                ui.separator();
                                if ui
                                    .button(
                                        RichText::new("Disconnect wire")
                                            .color(self.palette.error),
                                    )
                                    .clicked()
                                {
                                    disconnect_target = Some((menu.out_pin, menu.in_pin));
                                    close_menu = true;
                                }
                            });
                    });
                let menu_rect = area_resp.response.rect;
                let clicked_outside = !menu.just_opened
                    && ctx.input(|i| i.pointer.any_pressed())
                    && pointer_screen.map_or(true, |p| !menu_rect.expand(4.0).contains(p));
                menu.just_opened = false;
                if close_menu || clicked_outside {
                    wire_menu = None;
                } else {
                    wire_menu = Some(menu);
                }
            }
        }

        // Foreground active dragged wire + magnetic snap target + incompatible reason pill
        let mut next_snap: Option<(DragOrigin, DragSnapTarget)> = None;
        if let (Some((origin, src_pos, src_color)), Some(ptr)) = (active_drag, pointer_graph) {
            let (snap_res, incompat_res) = find_magnetic_snap_target(
                snarl,
                origin,
                ptr,
                &cap.in_pins,
                &cap.out_pins,
                26.0 * CRISP_SCALE,
            );
            let mut drag_shapes: Vec<Shape> = Vec::new();
            if let Some((snap_target, target_pos)) = snap_res {
                next_snap = Some((origin, snap_target));
                let pts = match origin {
                    DragOrigin::Out(_) => direct_wire_points(src_pos, target_pos),
                    DragOrigin::In(_) => direct_wire_points(target_pos, src_pos),
                };
                let screen_pts: Vec<Pos2> = pts.into_iter().map(|p| to_global * p).collect();
                if screen_pts.len() >= 2 {
                    drag_shapes.push(Shape::Path(PathShape::line(
                        screen_pts.clone(),
                        Stroke::new(6.0_f32, with_alpha(src_color, 70)),
                    )));
                    drag_shapes.push(Shape::Path(PathShape::line(
                        screen_pts,
                        Stroke::new(2.6_f32, src_color),
                    )));
                }
                let tgt_screen = to_global * target_pos;
                drag_shapes.push(Shape::circle_stroke(
                    tgt_screen,
                    9.5,
                    Stroke::new(2.2_f32, Color32::WHITE),
                ));
            } else {
                let (end_pos, wire_col, err_reason) = match &incompat_res {
                    Some((bad_pos, reason)) => (*bad_pos, self.palette.error, Some(reason.as_str())),
                    None => (ptr, src_color, None),
                };
                let pts = match origin {
                    DragOrigin::Out(_) => direct_wire_points(src_pos, end_pos),
                    DragOrigin::In(_) => direct_wire_points(end_pos, src_pos),
                };
                let screen_pts: Vec<Pos2> = pts.into_iter().map(|p| to_global * p).collect();
                if screen_pts.len() >= 2 {
                    append_dashed_polyline(
                        &mut drag_shapes,
                        &screen_pts,
                        8.0,
                        5.0,
                        Stroke::new(2.4_f32, wire_col),
                    );
                }
                let ptr_screen = to_global * end_pos;
                drag_shapes.push(Shape::circle_stroke(
                    ptr_screen,
                    6.5,
                    Stroke::new(2.0_f32, wire_col),
                ));
                if let Some(reason) = err_reason {
                    let galley = fg_painter.layout(
                        reason.to_string(),
                        FontId::proportional(11.5),
                        Color32::WHITE,
                        280.0,
                    );
                    let pad = vec2(10.0, 6.0);
                    let rect = Rect::from_min_size(
                        ptr_screen + vec2(14.0, 12.0),
                        galley.size() + pad * 2.0,
                    );
                    fg_painter.rect(
                        rect,
                        6.0,
                        with_alpha(self.palette.error, 238),
                        Stroke::new(1.0_f32, Color32::WHITE),
                        egui::StrokeKind::Outside,
                    );
                    fg_painter.galley(rect.min + pad, galley, Color32::WHITE);
                }
            }
            fg_painter.extend(drag_shapes);
        }

        let updated_hints = cap.side_hints.clone();
        drop(cap);

        let mut grp_ui_active = grp_editor.is_some();
        let mut grp_to_delete: Option<usize> = None;

        if !self.groups.is_empty() && has_valid_inv && !canvas_modal_open {
            for g_idx in 0..self.groups.len() {
                let (gid, gtitle, gcol, gr) = {
                    let g = &self.groups[g_idx];
                    (
                        g.id.clone(),
                        g.title.clone(),
                        group_accent_color(&g.color),
                        Rect::from_min_size(
                            pos2(g.x * CRISP_SCALE, g.y * CRISP_SCALE),
                            vec2(g.width * CRISP_SCALE, g.height * CRISP_SCALE),
                        ),
                    )
                };
                let hdr_screen =
                    to_global * pos2(gr.min.x + 8.0 * CRISP_SCALE, gr.min.y + 4.0 * CRISP_SCALE);
                if hdr_screen.x.is_finite()
                    && hdr_screen.y.is_finite()
                    && canvas_screen.expand(48.0).contains(hdr_screen)
                    && !in_hud(hdr_screen)
                {
                    let hdr_hover_key = self.snarl_id.with(("grp_hdr_hover", gid.clone()));
                    let prev_hdr_hovered =
                        ctx.data(|d| d.get_temp::<bool>(hdr_hover_key).unwrap_or(false));
                    let editing_this = grp_editor.map_or(false, |e| e.group_idx == g_idx);

                    let hdr_area_resp = egui::Area::new(self.snarl_id.with(("grp_hdr", gid.clone())))
                        .order(Order::Middle)
                        .fixed_pos(hdr_screen)
                        .constrain_to(canvas_screen)
                        .show(ctx, |ui| {
                            egui::Frame::new()
                                .fill(with_alpha(self.palette.bg_panel, 232))
                                .stroke(Stroke::new(1.0_f32, with_alpha(gcol, 175)))
                                .corner_radius(6)
                                .inner_margin(Margin::symmetric(7, 3))
                                .show(ui, |ui| {
                                    ui.horizontal(|ui| {
                                        ui.spacing_mut().item_spacing.x = 6.0;
                                        let (dot_r, _) = ui.allocate_exact_size(
                                            vec2(8.0, 8.0),
                                            egui::Sense::hover(),
                                        );
                                        ui.painter().circle_filled(dot_r.center(), 4.0, gcol);

                                        let lbl_text = if gtitle.trim().is_empty() {
                                            "Segment"
                                        } else {
                                            gtitle.as_str()
                                        };
                                        let lbl_resp = ui
                                            .add(
                                                egui::Label::new(
                                                    RichText::new(lbl_text)
                                                        .font(semibold_font(11.5))
                                                        .color(self.palette.ink),
                                                )
                                                .selectable(false)
                                                .sense(egui::Sense::click_and_drag()),
                                            )
                                            .on_hover_text(
                                                "Drag to move segment  •  Right-click to edit",
                                            );
                                        if lbl_resp.dragged() {
                                            grp_ui_active = true;
                                            ctx.set_cursor_icon(egui::CursorIcon::Grabbing);
                                            let delta_g = lbl_resp.drag_delta() / to_global.scaling;
                                            if delta_g.x.is_finite() && delta_g.y.is_finite() {
                                                let g = &mut self.groups[g_idx];
                                                g.x += delta_g.x / CRISP_SCALE;
                                                g.y += delta_g.y / CRISP_SCALE;
                                                ctx.request_repaint();
                                            }
                                        } else if lbl_resp.hovered() {
                                            grp_ui_active = true;
                                            ctx.set_cursor_icon(egui::CursorIcon::Grab);
                                        }
                                        if lbl_resp.secondary_clicked() || lbl_resp.double_clicked()
                                        {
                                            grp_ui_active = true;
                                            grp_editor = Some(GroupEditorState {
                                                group_idx: g_idx,
                                                screen_pos: lbl_resp.rect.left_bottom()
                                                    + vec2(0.0, 4.0),
                                                just_opened: true,
                                            });
                                        }

                                        if prev_hdr_hovered || editing_this {
                                            let edit_resp = ui
                                                .small_button("Edit")
                                                .on_hover_text(
                                                    "Rename, recolor, or remove segment",
                                                );
                                            if edit_resp.hovered() {
                                                grp_ui_active = true;
                                            }
                                            if edit_resp.clicked() {
                                                grp_ui_active = true;
                                                grp_editor = Some(GroupEditorState {
                                                    group_idx: g_idx,
                                                    screen_pos: edit_resp.rect.left_bottom()
                                                        + vec2(0.0, 4.0),
                                                    just_opened: true,
                                                });
                                            }
                                        }
                                    });
                                });
                        });
                    let cur_hdr_hovered = pointer_screen
                        .map_or(false, |p| hdr_area_resp.response.rect.expand(4.0).contains(p));
                    if cur_hdr_hovered {
                        grp_ui_active = true;
                    }
                    ctx.data_mut(|d| {
                        d.insert_temp(hdr_hover_key, cur_hdr_hovered);
                    });
                }

                let grip_corner = to_global * gr.max;
                if grip_corner.x.is_finite()
                    && grip_corner.y.is_finite()
                    && canvas_screen.contains(grip_corner)
                    && !in_hud(grip_corner)
                {
                    egui::Area::new(self.snarl_id.with(("grp_resize", gid)))
                        .order(Order::Middle)
                        .fixed_pos(grip_corner - vec2(15.0, 15.0))
                        .constrain_to(canvas_screen)
                        .show(ctx, |ui| {
                            let (rrect, rresp) = ui.allocate_exact_size(
                                vec2(15.0, 15.0),
                                egui::Sense::drag(),
                            );
                            if rresp.dragged() {
                                grp_ui_active = true;
                                ctx.set_cursor_icon(egui::CursorIcon::ResizeNwSe);
                                let delta_g = rresp.drag_delta() / to_global.scaling;
                                if delta_g.x.is_finite() && delta_g.y.is_finite() {
                                    let g = &mut self.groups[g_idx];
                                    g.width = (g.width + delta_g.x / CRISP_SCALE).max(160.0);
                                    g.height = (g.height + delta_g.y / CRISP_SCALE).max(100.0);
                                    ctx.request_repaint();
                                }
                            } else if rresp.hovered() {
                                grp_ui_active = true;
                                ctx.set_cursor_icon(egui::CursorIcon::ResizeNwSe);
                            }
                            let p = ui.painter();
                            let br = rrect.max - vec2(3.0, 3.0);
                            let s_col = with_alpha(
                                gcol,
                                if rresp.hovered() || rresp.dragged() { 245 } else { 170 },
                            );
                            p.line_segment(
                                [br - vec2(8.0, 0.0), br],
                                Stroke::new(1.8_f32, s_col),
                            );
                            p.line_segment(
                                [br - vec2(0.0, 8.0), br],
                                Stroke::new(1.8_f32, s_col),
                            );
                            p.line_segment(
                                [br - vec2(5.0, 3.0), br - vec2(3.0, 3.0)],
                                Stroke::new(1.4_f32, s_col),
                            );
                            rresp.on_hover_text("Drag to resize segment");
                        });
                }
            }
        }

        let mut next_grp_rect: Option<Rect> = None;
        if let Some(mut ed) = grp_editor {
            if ed.group_idx >= self.groups.len() || ctx.input(|i| i.key_pressed(egui::Key::Escape))
            {
                grp_editor = None;
            } else {
                let mut close_ed = false;
                let area_resp = egui::Area::new(self.snarl_id.with("grp_editor_popup"))
                    .order(Order::Foreground)
                    .fixed_pos(ed.screen_pos)
                    .constrain_to(ctx.content_rect())
                    .show(ctx, |ui| {
                        egui::Frame::new()
                            .fill(self.palette.bg_panel)
                            .stroke(Stroke::new(1.0_f32, self.palette.border))
                            .corner_radius(8)
                            .inner_margin(Margin::same(10))
                            .show(ui, |ui| {
                                ui.set_min_width(196.0);
                                let g = &mut self.groups[ed.group_idx];
                                ui.label(
                                    RichText::new("Segment Name")
                                        .font(semibold_font(11.5))
                                        .color(self.palette.ink_secondary),
                                );
                                ui.add(
                                    egui::TextEdit::singleline(&mut g.title).desired_width(184.0),
                                );
                                ui.add_space(6.0);
                                ui.horizontal(|ui| {
                                    ui.spacing_mut().item_spacing.x = 6.0;
                                    for cname in GROUP_COLOR_NAMES {
                                        let col = group_accent_color(cname);
                                        let selected = g.color.eq_ignore_ascii_case(cname)
                                            || (g.color.is_empty() && cname == "emerald");
                                        let (sw_rect, sw_resp) = ui.allocate_exact_size(
                                            vec2(16.0, 16.0),
                                            egui::Sense::click(),
                                        );
                                        ui.painter().circle_filled(sw_rect.center(), 7.0, col);
                                        if selected {
                                            ui.painter().circle_stroke(
                                                sw_rect.center(),
                                                8.0,
                                                Stroke::new(1.6_f32, Color32::WHITE),
                                            );
                                        }
                                        if sw_resp.on_hover_text(cname).clicked() {
                                            g.color = cname.to_string();
                                        }
                                    }
                                });
                                ui.add_space(6.0);
                                ui.separator();
                                ui.horizontal(|ui| {
                                    if ui
                                        .button(
                                            RichText::new("Delete segment")
                                                .color(self.palette.error),
                                        )
                                        .clicked()
                                    {
                                        grp_to_delete = Some(ed.group_idx);
                                        close_ed = true;
                                    }
                                    ui.with_layout(
                                        egui::Layout::right_to_left(Align::Center),
                                        |ui| {
                                            if ui.button("Done").clicked() {
                                                close_ed = true;
                                            }
                                        },
                                    );
                                });
                            });
                    });
                let clicked_outside = !ed.just_opened
                    && ctx.input(|i| i.pointer.any_pressed())
                    && pointer_screen
                        .map_or(true, |p| !area_resp.response.rect.expand(4.0).contains(p));
                ed.just_opened = false;
                if close_ed || clicked_outside {
                    grp_editor = None;
                } else {
                    next_grp_rect = Some(area_resp.response.rect);
                    grp_editor = Some(ed);
                }
            }
        }
        if let Some(idx) = grp_to_delete {
            if idx < self.groups.len() {
                self.groups.remove(idx);
            }
        }

        ctx.data_mut(|d| {
            d.insert_temp(self.snarl_id.with("wire_side_hints"), updated_hints);
            d.insert_temp(
                self.snarl_id.with("active_wire_drag"),
                active_drag.map(|(orig, _, _)| orig),
            );
            d.insert_temp(self.snarl_id.with("magnetic_snap"), next_snap);
            d.insert_temp(
                self.snarl_id.with("wp_active"),
                wp_hovered_or_dragged || grp_ui_active,
            );
            if let Some(d_state) = next_wp_drag {
                d.insert_temp(drag_key, d_state);
            } else {
                d.remove::<ActiveWireBendDrag>(drag_key);
            }
            if let Some(m) = wire_menu {
                d.insert_temp(menu_key, m);
            } else {
                d.remove::<WireContextMenuState>(menu_key);
            }
            if let Some(e) = grp_editor {
                d.insert_temp(grp_menu_key, e);
            } else {
                d.remove::<GroupEditorState>(grp_menu_key);
            }
            if let Some(gr_rect) = next_grp_rect {
                d.insert_temp(grp_rect_key, gr_rect);
            } else {
                d.remove::<Rect>(grp_rect_key);
            }
        });

        if let Some((out_pin, in_pin)) = disconnect_target {
            snarl.disconnect(out_pin, in_pin);
            self.wire_waypoints.remove(&(out_pin, in_pin));
        }

        to_global
    }
}

impl SnarlViewer<BioNode> for BioViewer<'_> {
    fn current_transform(&mut self, to_global: &mut TSTransform, _snarl: &mut Snarl<BioNode>) {
        let mut cap = self.capture.borrow_mut();
        cap.to_global = *to_global;
        cap.canvas_clip = None;
        cap.painter = None;
        cap.wire_slot = None;
        cap.node_rects.clear();
        cap.in_pins.clear();
        cap.out_pins.clear();
        cap.routed_wires.clear();
    }

    fn draw_background(
        &mut self,
        background: Option<&BackgroundPattern>,
        viewport: &Rect,
        snarl_style: &SnarlStyle,
        style: &Style,
        painter: &Painter,
        _snarl: &Snarl<BioNode>,
    ) {
        if let Some(bg) = background {
            bg.draw(viewport, snarl_style, style, painter);
        }
        for g in self.groups.iter() {
            let gr = Rect::from_min_size(
                pos2(g.x * CRISP_SCALE, g.y * CRISP_SCALE),
                vec2(g.width * CRISP_SCALE, g.height * CRISP_SCALE),
            );
            let col = group_accent_color(&g.color);
            let fill = with_alpha(col, if self.palette.is_dark { 18 } else { 24 });
            let stroke = Stroke::new(1.4 * CRISP_SCALE, with_alpha(col, 150));
            painter.rect(
                gr,
                12.0 * CRISP_SCALE,
                fill,
                stroke,
                egui::StrokeKind::Inside,
            );
            let hdr_h = (28.0 * CRISP_SCALE).min(gr.height());
            let hdr_rect = Rect::from_min_max(gr.min, pos2(gr.max.x, gr.min.y + hdr_h));
            let r_nw_ne = (12.0 * CRISP_SCALE) as u8;
            painter.rect_filled(
                hdr_rect,
                CornerRadius {
                    nw: r_nw_ne,
                    ne: r_nw_ne,
                    sw: 0,
                    se: 0,
                },
                with_alpha(col, if self.palette.is_dark { 34 } else { 42 }),
            );
        }
        let slot = painter.add(Shape::Noop);
        let (side_hints, prev_drag, prev_snap) = painter.ctx().data(|d| {
            (
                d.get_temp::<HashMap<(OutPinId, InPinId), bool>>(
                    self.snarl_id.with("wire_side_hints"),
                )
                .unwrap_or_default(),
                d.get_temp::<Option<DragOrigin>>(self.snarl_id.with("active_wire_drag"))
                    .flatten(),
                d.get_temp::<Option<(DragOrigin, DragSnapTarget)>>(
                    self.snarl_id.with("magnetic_snap"),
                )
                .flatten(),
            )
        });
        let mut cap = self.capture.borrow_mut();
        cap.canvas_clip = Some(*viewport);
        cap.painter = Some(painter.clone());
        cap.wire_slot = Some(slot);
        cap.side_hints = side_hints;
        cap.prev_drag = prev_drag;
        cap.prev_snap = prev_snap;
    }
    fn title(&mut self, node: &BioNode) -> String {
        node.tool.manifest.name.clone()
    }

    fn has_node_style(
        &mut self,
        _node: NodeId,
        _inputs: &[InPin],
        _outputs: &[OutPin],
        _snarl: &Snarl<BioNode>,
    ) -> bool {
        true
    }

    fn apply_node_style(
        &mut self,
        style: &mut egui::Style,
        _node: NodeId,
        _inputs: &[InPin],
        _outputs: &[OutPin],
        _snarl: &Snarl<BioNode>,
    ) {
        style.interaction.selectable_labels = false;
    }

    fn node_frame(
        &mut self,
        default: egui::Frame,
        node: NodeId,
        _inputs: &[InPin],
        _outputs: &[OutPin],
        snarl: &Snarl<BioNode>,
    ) -> egui::Frame {
        if *self.selected_node == Some(node) {
            default.stroke(Stroke::new(
                (default.stroke.width * 1.75).max(1.75),
                self.palette.accent,
            ))
        } else if snarl[node].run_status.as_deref() == Some("Running...") {
            default.stroke(Stroke::new(
                (default.stroke.width * 1.75).max(1.75),
                self.palette.online_ink,
            ))
        } else if snarl[node].run_status.as_deref() == Some("Failed") {
            default.stroke(Stroke::new(
                (default.stroke.width * 1.5).max(1.5),
                self.palette.error,
            ))
        } else {
            default
        }
    }

    fn show_header(
        &mut self,
        node: NodeId,
        _inputs: &[InPin],
        _outputs: &[OutPin],
        ui: &mut Ui,
        snarl: &mut Snarl<BioNode>,
    ) {
        let s = ui_scale(ui);
        let data = &snarl[node];
        let is_online = data.mode == "online";
        let io_badge = format_io_badge(&data.parameters);
        let pal = self.palette;

        ui.allocate_ui_with_layout(
            vec2(NODE_CONTENT_WIDTH * s, 0.0),
            Layout::top_down(Align::Min),
            |ui| {
                ui.add(
                    egui::Label::new(
                        RichText::new(&data.tool.manifest.name)
                            .font(semibold_font(13.0 * s))
                            .color(pal.ink),
                    )
                    .wrap()
                    .selectable(false),
                );
                ui.add_space(1.5 * s);
                ui.add(
                    egui::Label::new(
                        RichText::new(&data.id)
                            .font(FontId::monospace(10.5 * s))
                            .color(pal.ink_secondary),
                    )
                    .selectable(false),
                );
                ui.add_space(4.0 * s);
                ui.horizontal_wrapped(|ui| {
                    let (bg, fg, label) = if is_online {
                        (pal.online_dim, pal.online_ink, "Online")
                    } else {
                        (pal.accent_dim, pal.accent_ink, "Local")
                    };
                    egui::Frame::new()
                        .fill(bg)
                        .corner_radius(scaled_radius(6.0, s))
                        .inner_margin(scaled_margin(6.0, 2.0, s))
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(
                                    RichText::new(label).size(11.0 * s).color(fg),
                                )
                                .selectable(false),
                            );
                        });

                    if let Some(io_label) = &io_badge {
                        egui::Frame::new()
                            .fill(pal.badge_muted_bg)
                            .stroke(Stroke::new(1.0_f32 * s, pal.border))
                            .corner_radius(scaled_radius(6.0, s))
                            .inner_margin(scaled_margin(6.0, 2.0, s))
                            .show(ui, |ui| {
                                ui.add(
                                    egui::Label::new(
                                        RichText::new(io_label)
                                            .size(10.5 * s)
                                            .color(pal.ink_secondary),
                                    )
                                    .selectable(false),
                                );
                            });
                    }

                    if !is_online {
                        if let Some(local) = &data.tool.manifest.backends.local {
                            if local.requirements.gpu.mode == "required" {
                                let vram = local.requirements.gpu.vram_gb;
                                let gpu_lbl = if vram >= 1.0 {
                                    format!("GPU {:.0}G", vram)
                                } else {
                                    "GPU".to_string()
                                };
                                egui::Frame::new()
                                    .fill(pal.online_dim)
                                    .corner_radius(scaled_radius(6.0, s))
                                    .inner_margin(scaled_margin(5.0, 2.0, s))
                                    .show(ui, |ui| {
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(gpu_lbl)
                                                    .size(10.5 * s)
                                                    .color(pal.online_ink),
                                            )
                                            .selectable(false),
                                        );
                                    });
                            }
                        }
                    }

                    if data.pause_after {
                        egui::Frame::new()
                            .fill(Color32::from_rgb(0x3A, 0x2B, 0x10))
                            .stroke(Stroke::new(1.0_f32 * s, pal.warn))
                            .corner_radius(scaled_radius(6.0, s))
                            .inner_margin(scaled_margin(5.0, 2.0, s))
                            .show(ui, |ui| {
                                ui.add(
                                    egui::Label::new(
                                        RichText::new("PAUSE")
                                            .size(10.0 * s)
                                            .color(pal.warn),
                                    )
                                    .selectable(false),
                                );
                            });
                    }
                });
            },
        );
    }

    fn has_body(&mut self, node: &BioNode) -> bool {
        let missing_local = node.mode == "local" && !node.tool.installed;
        missing_local || node.run_status.is_some()
    }

    fn show_body(
        &mut self,
        node: NodeId,
        _inputs: &[InPin],
        _outputs: &[OutPin],
        ui: &mut Ui,
        snarl: &mut Snarl<BioNode>,
    ) {
        let s = ui_scale(ui);
        let data = &snarl[node];
        let pal = self.palette;
        ui.allocate_ui_with_layout(
            vec2(NODE_CONTENT_WIDTH * s, 0.0),
            Layout::top_down(Align::Min),
            |ui| {
                if data.mode == "local" && !data.tool.installed {
                    ui.add(
                        egui::Label::new(
                            RichText::new("Local env not installed")
                                .size(11.5 * s)
                                .color(pal.warn),
                        )
                        .wrap()
                        .selectable(false),
                    );
                }
                if let Some(status) = &data.run_status {
                    let status_col = match status.as_str() {
                        "Failed" => pal.error,
                        "Running..." => pal.online_ink,
                        "Cancelled" => pal.warn,
                        "Queued" => pal.ink_secondary,
                        _ => pal.accent_ink,
                    };
                    ui.add(
                        egui::Label::new(
                            RichText::new(status).size(11.5 * s).color(status_col),
                        )
                        .wrap()
                        .selectable(false),
                    );
                }
            },
        );
    }

    fn inputs(&mut self, node: &BioNode) -> usize {
        node.tool.manifest.ports.inputs.len()
    }

    fn show_input(
        &mut self,
        pin: &InPin,
        ui: &mut Ui,
        snarl: &mut Snarl<BioNode>,
    ) -> impl SnarlPin + 'static {
        let s = ui_scale(ui);
        let pal = self.palette;
        let port = &snarl[pin.id.node].tool.manifest.ports.inputs[pin.id.input];
        let (prev_drag, prev_snap) = {
            let cap = self.capture.borrow();
            (cap.prev_drag, cap.prev_snap)
        };
        let drag_state = match prev_drag {
            None => DragPinState::Normal,
            Some(DragOrigin::In(orig_id)) => {
                if orig_id == pin.id {
                    DragPinState::Origin
                } else {
                    DragPinState::Incompatible
                }
            }
            Some(DragOrigin::Out(out_id)) => {
                if prev_snap == Some((DragOrigin::Out(out_id), DragSnapTarget::In(pin.id))) {
                    DragPinState::SnappedTarget
                } else if check_pin_compatibility(snarl, out_id, pin.id).is_ok() {
                    DragPinState::CompatibleTarget
                } else {
                    DragPinState::Incompatible
                }
            }
        };
        let text_col = if drag_state == DragPinState::Incompatible {
            with_alpha(pal.node_port_ink, 72)
        } else {
            pal.node_port_ink
        };
        ui.allocate_ui_with_layout(
            vec2(NODE_CONTENT_WIDTH * s, 0.0),
            Layout::top_down(Align::Min),
            |ui| {
                ui.add(
                    egui::Label::new(
                        RichText::new(&port.label)
                            .size(12.0 * s)
                            .color(text_col),
                    )
                    .wrap()
                    .selectable(false),
                )
                .on_hover_text(format!(
                    "{} ({}, {})",
                    port.label, port.port_type, port.cardinality
                ));
            },
        );
        let drag_id = ui.next_auto_id();
        BioPin {
            info: PinInfo::default()
                .with_shape(port_pin_shape(&port.port_type))
                .with_fill(port_color(&port.port_type))
                .with_stroke(Stroke::new(1.5_f32 * s, pal.bg_surface)),
            pin_ref: PinRef::In(pin.id),
            drag_id,
            connected: !pin.remotes.is_empty(),
            drag_state,
            bg_surface: pal.bg_surface,
            capture: Rc::clone(&self.capture),
        }
    }

    fn outputs(&mut self, node: &BioNode) -> usize {
        node.tool.manifest.ports.outputs.len()
    }

    fn show_output(
        &mut self,
        pin: &OutPin,
        ui: &mut Ui,
        snarl: &mut Snarl<BioNode>,
    ) -> impl SnarlPin + 'static {
        let s = ui_scale(ui);
        let pal = self.palette;
        let node = &snarl[pin.id.node];
        let port = &node.tool.manifest.ports.outputs[pin.id.output];
        let resolved_type = resolve_output_port_type(port, &node.parameters);
        let (prev_drag, prev_snap) = {
            let cap = self.capture.borrow();
            (cap.prev_drag, cap.prev_snap)
        };
        let drag_state = match prev_drag {
            None => DragPinState::Normal,
            Some(DragOrigin::Out(orig_id)) => {
                if orig_id == pin.id {
                    DragPinState::Origin
                } else {
                    DragPinState::Incompatible
                }
            }
            Some(DragOrigin::In(in_id)) => {
                if prev_snap == Some((DragOrigin::In(in_id), DragSnapTarget::Out(pin.id))) {
                    DragPinState::SnappedTarget
                } else if check_pin_compatibility(snarl, pin.id, in_id).is_ok() {
                    DragPinState::CompatibleTarget
                } else {
                    DragPinState::Incompatible
                }
            }
        };
        let text_col = if drag_state == DragPinState::Incompatible {
            with_alpha(pal.node_port_ink, 72)
        } else {
            pal.node_port_ink
        };
        ui.allocate_ui_with_layout(
            vec2(NODE_CONTENT_WIDTH * s, 0.0),
            Layout::top_down(Align::Max),
            |ui| {
                ui.add(
                    egui::Label::new(
                        RichText::new(&port.label)
                            .size(12.0 * s)
                            .color(text_col),
                    )
                    .wrap()
                    .selectable(false),
                )
                .on_hover_text(format!(
                    "{} ({}, {})",
                    port.label, resolved_type, port.cardinality
                ));
            },
        );
        let drag_id = ui.next_auto_id();
        BioPin {
            info: PinInfo::default()
                .with_shape(port_pin_shape(&resolved_type))
                .with_fill(port_color(&resolved_type))
                .with_stroke(Stroke::new(1.5_f32 * s, pal.bg_surface)),
            pin_ref: PinRef::Out(pin.id),
            drag_id,
            connected: !pin.remotes.is_empty(),
            drag_state,
            bg_surface: pal.bg_surface,
            capture: Rc::clone(&self.capture),
        }
    }

    fn final_node_rect(
        &mut self,
        node: NodeId,
        rect: Rect,
        ui: &mut Ui,
        snarl: &mut Snarl<BioNode>,
    ) {
        self.capture.borrow_mut().node_rects.insert(node, rect);
        let s = ui_scale(ui);
        let license = &snarl[node].tool.manifest.license;
        if !is_commercial_license(license) {
            let corner_size = 15.0 * s;
            draw_license_corner_triangle(ui.painter(), rect, 10.0 * s, corner_size, false);
            let badge_rect = Rect::from_min_size(rect.min, vec2(corner_size, corner_size));
            if ui.rect_contains_pointer(badge_rect) {
                let msg = format!("Academic / Non-commercial only ({license})");
                egui::Tooltip::always_open(
                    ui.ctx().clone(),
                    ui.layer_id(),
                    self.snarl_id.with(("license_tip", node)),
                    badge_rect,
                )
                .show(|ui| {
                    ui.label(msg);
                });
            }
        }
        let frame_id = self.snarl_id.with(("snarl-node", node)).with("frame");
        if let Some(resp) = ui.ctx().read_response(frame_id) {
            if resp.clicked_by(PointerButton::Primary) {
                *self.selected_node = Some(node);
            }
        }
    }

    fn connect(&mut self, from: &OutPin, to: &InPin, snarl: &mut Snarl<BioNode>) {
        match check_pin_compatibility(snarl, from.id, to.id) {
            Ok(()) => {
                snarl.drop_inputs(to.id);
                snarl.connect(from.id, to.id);
                *self.banner = None;
            }
            Err(reason) => {
                *self.banner = Some((true, reason));
            }
        }
    }

    fn disconnect(&mut self, _from: &OutPin, _to: &InPin, _snarl: &mut Snarl<BioNode>) {
        // Handled explicitly in finish_routed_wires against the obstacle-routed wire geometry
        // so right-clicking empty space along egui-snarl's hidden unrouted wire cannot delete wires.
    }

    fn has_node_menu(&mut self, _node: &BioNode) -> bool {
        true
    }

    fn show_node_menu(
        &mut self,
        node: NodeId,
        inputs: &[InPin],
        outputs: &[OutPin],
        ui: &mut Ui,
        snarl: &mut Snarl<BioNode>,
    ) {
        let locked = matches!(
            snarl[node].run_status.as_deref(),
            Some("done") | Some("running")
        );
        if ui.button("Inspect / Configure").clicked() {
            *self.selected_node = Some(node);
            ui.close();
        }
        if ui.button("Duplicate node").clicked() {
            if let Some(new_nid) = duplicate_node(snarl, node, self.next_counter) {
                *self.selected_node = Some(new_nid);
            }
            ui.close();
        }
        if ui.button("Wrap in node segment").clicked() {
            let nrect = self.capture.borrow().node_rects.get(&node).copied();
            let (gx, gy, gw, gh) = if let Some(r) = nrect {
                (
                    r.min.x / CRISP_SCALE - 24.0,
                    r.min.y / CRISP_SCALE - 42.0,
                    r.width() / CRISP_SCALE + 48.0,
                    r.height() / CRISP_SCALE + 66.0,
                )
            } else {
                let pos = snarl
                    .get_node_info(node)
                    .map(|info| info.pos)
                    .unwrap_or(Pos2::ZERO);
                (pos.x / CRISP_SCALE - 24.0, pos.y / CRISP_SCALE - 42.0, 280.0, 210.0)
            };
            let title = format!("{} Stage", snarl[node].tool.manifest.name);
            add_canvas_group(self.groups, gx, gy, gw, gh, &title);
            ui.close();
        }
        let pause_lbl = if snarl[node].pause_after {
            "Remove pause point"
        } else {
            "Pause after this step"
        };
        let pause_resp = ui.add_enabled(!locked, egui::Button::new(pause_lbl));
        if pause_resp
            .on_disabled_hover_text("Completed or running step cannot be modified while paused")
            .clicked()
        {
            snarl[node].pause_after = !snarl[node].pause_after;
            ui.close();
        }
        let disc_resp = ui.add_enabled(!locked, egui::Button::new("Disconnect wires"));
        if disc_resp
            .on_disabled_hover_text("Completed or running step cannot be modified while paused")
            .clicked()
        {
            for pin in inputs {
                snarl.drop_inputs(pin.id);
            }
            for pin in outputs {
                snarl.drop_outputs(pin.id);
            }
            ui.close();
        }
        ui.separator();
        let del_resp = ui.add_enabled(
            !locked,
            egui::Button::new(RichText::new("Delete node").color(self.palette.error)),
        );
        if del_resp
            .on_disabled_hover_text("Completed or running step cannot be removed while paused")
            .clicked()
        {
            snarl.remove_node(node);
            if *self.selected_node == Some(node) {
                *self.selected_node = None;
            }
            ui.close();
        }
    }

    fn has_graph_menu(&mut self, pos: Pos2, snarl: &mut Snarl<BioNode>) -> bool {
        if self.catalog.is_empty() {
            return false;
        }
        let wp_or_menu_active = self.capture.borrow().painter.as_ref().map_or(false, |p| {
            p.ctx().data(|d| {
                d.get_temp::<bool>(self.snarl_id.with("wp_active"))
                    .unwrap_or(false)
                    || d.get_temp::<WireContextMenuState>(self.snarl_id.with("wire_ctx_menu"))
                        .is_some()
                    || d.get_temp::<GroupEditorState>(self.snarl_id.with("grp_editor"))
                        .is_some()
            })
        });
        if wp_or_menu_active {
            return false;
        }
        let mut cap = self.capture.borrow_mut();
        Self::ensure_routed_wires(snarl, &mut cap, self.wire_waypoints);
        Self::hovered_wire_at(pos, &cap).is_none()
    }

    fn show_graph_menu(&mut self, pos: Pos2, ui: &mut Ui, snarl: &mut Snarl<BioNode>) {
        if ui.button("Add node segment").clicked() {
            add_canvas_group(
                self.groups,
                pos.x / CRISP_SCALE,
                pos.y / CRISP_SCALE,
                280.0,
                200.0,
                "",
            );
            ui.close();
            return;
        }
        if snarl.node_ids().next().is_some() {
            if ui.button("Auto-layout pipeline").clicked() {
                auto_layout_snarl(snarl);
                self.wire_waypoints.clear();
                ui.close();
                return;
            }
        }
        ui.separator();
        ui.label(
            RichText::new("Add tool")
                .font(semibold_font(13.0))
                .color(self.palette.ink),
        );
        ui.separator();

        let mut grouped: BTreeMap<(usize, String), Vec<&ToolSummary>> = BTreeMap::new();
        for tool in self.catalog {
            let cat = &tool.manifest.category;
            grouped
                .entry((category_sort_rank(cat), category_display_name(cat)))
                .or_default()
                .push(tool);
        }

        for ((_rank, cat_label), mut items) in grouped {
            items.sort_by(|a, b| a.manifest.name.cmp(&b.manifest.name));
            ui.menu_button(cat_label, |ui| {
                for tool in items {
                    if ui.button(&tool.manifest.name).clicked() {
                        let id = next_unique_node_id(snarl, &tool.manifest.id, self.next_counter);
                        let mode = tool.active_mode.clone();
                        let cpu_cores = recommended_cores(
                            tool,
                            &mode,
                            self.hardware,
                            self.default_cpu_cores,
                        );
                        let nid = snarl.insert_node(
                            pos,
                            BioNode {
                                id,
                                tool: tool.clone(),
                                mode,
                                cpu_cores,
                                pause_after: false,
                                parameters: blank_new_node_parameters(tool),
                                extra_args: String::new(),
                                static_inputs: BTreeMap::new(),
                                run_status: None,
                            },
                        );
                        *self.selected_node = Some(nid);
                        ui.close();
                    }
                }
            });
        }
    }

    fn has_dropped_wire_menu(&mut self, src_pins: AnyPins, snarl: &mut Snarl<BioNode>) -> bool {
        let maybe_snap = self.capture.borrow().prev_snap;
        if let Some((origin, target)) = maybe_snap {
            let matches_src = match (origin, &src_pins) {
                (DragOrigin::Out(o), AnyPins::Out(outs)) => outs.contains(&o),
                (DragOrigin::In(i), AnyPins::In(ins)) => ins.contains(&i),
                _ => false,
            };
            if matches_src {
                let pair = match (origin, target) {
                    (DragOrigin::Out(o), DragSnapTarget::In(i)) => Some((o, i)),
                    (DragOrigin::In(i), DragSnapTarget::Out(o)) => Some((o, i)),
                    _ => None,
                };
                if let Some((out_id, in_id)) = pair {
                    if check_pin_compatibility(snarl, out_id, in_id).is_ok() {
                        snarl.drop_inputs(in_id);
                        snarl.connect(out_id, in_id);
                        *self.banner = None;
                        self.capture.borrow_mut().prev_snap = None;
                        return false;
                    }
                }
            }
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dummy_bio_node(id: &str) -> BioNode {
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "t",
                "name": "T",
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
        BioNode {
            id: id.to_string(),
            tool,
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: None,
        }
    }

    #[test]
    fn route_wire_points_avoids_intermediate_node() {
        let mut snarl = Snarl::new();
        let n_src = snarl.insert_node(Pos2::ZERO, dummy_bio_node("src"));
        let n_mid = snarl.insert_node(pos2(300.0, 0.0), dummy_bio_node("mid"));
        let n_dst = snarl.insert_node(pos2(700.0, 0.0), dummy_bio_node("dst"));

        let mut rects = HashMap::new();
        let mid_rect = Rect::from_min_max(pos2(280.0, 40.0), pos2(520.0, 220.0));
        rects.insert(n_src, Rect::from_min_max(pos2(0.0, 60.0), pos2(200.0, 200.0)));
        rects.insert(n_mid, mid_rect);
        rects.insert(n_dst, Rect::from_min_max(pos2(600.0, 60.0), pos2(800.0, 200.0)));

        let pts = route_wire_points(pos2(200.0, 130.0), pos2(600.0, 130.0), n_src, n_dst, 0, &rects);
        assert!(pts.len() > 20);
        for p in &pts {
            assert!(p.x.is_finite() && p.y.is_finite());
            assert!(!mid_rect.contains(*p), "point {p:?} entered {mid_rect:?}");
        }
        for win in pts.windows(2) {
            assert!(
                !segment_intersects_rect(win[0], win[1], mid_rect),
                "segment {:?}->{:?} crossed {mid_rect:?}",
                win[0],
                win[1]
            );
        }
    }

    #[test]
    fn route_wire_points_backward_avoids_endpoint_and_middle_nodes() {
        let mut snarl = Snarl::new();
        let n_dst = snarl.insert_node(Pos2::ZERO, dummy_bio_node("dst"));
        let n_src = snarl.insert_node(pos2(500.0, 0.0), dummy_bio_node("src"));

        let dst_rect = Rect::from_min_max(pos2(0.0, 60.0), pos2(200.0, 200.0));
        let src_rect = Rect::from_min_max(pos2(500.0, 60.0), pos2(700.0, 200.0));
        let mut rects = HashMap::new();
        rects.insert(n_dst, dst_rect);
        rects.insert(n_src, src_rect);

        // Route from src right edge (700, 130) back to dst left edge (0, 130)
        let pts = route_wire_points(pos2(700.0, 130.0), pos2(0.0, 130.0), n_src, n_dst, 0, &rects);
        assert!(pts.len() > 30);
        for p in &pts[2..pts.len() - 2] {
            assert!(p.x.is_finite() && p.y.is_finite());
            assert!(!src_rect.shrink(4.0).contains(*p), "backward wire sliced src: {p:?}");
            assert!(!dst_rect.shrink(4.0).contains(*p), "backward wire sliced dst: {p:?}");
        }
    }

    #[test]
    fn route_wire_points_never_panics_on_tight_spans_endpoints_or_non_finite() {
        let mut snarl = Snarl::new();
        let n_src = snarl.insert_node(Pos2::ZERO, dummy_bio_node("src"));
        let n_mid = snarl.insert_node(pos2(10.0, 0.0), dummy_bio_node("mid"));
        let n_dst = snarl.insert_node(pos2(20.0, 0.0), dummy_bio_node("dst"));

        let mut rects = HashMap::new();
        rects.insert(n_src, Rect::from_min_max(pos2(-200.0, 50.0), pos2(0.0, 200.0)));
        rects.insert(n_mid, Rect::from_min_max(pos2(-10.0, 40.0), pos2(60.0, 220.0)));
        rects.insert(n_dst, Rect::from_min_max(pos2(40.0, 50.0), pos2(240.0, 200.0)));

        for dx_steps in [12.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0] {
            let from = pos2(0.0, 130.0);
            let to = pos2(dx_steps * CRISP_SCALE, 130.0);
            let pts = route_wire_points(from, to, n_src, n_dst, 0, &rects);
            assert!(pts.len() >= 2);
            assert!(pts.iter().all(|p| p.x.is_finite() && p.y.is_finite()));
        }

        // Endpoint inside obstacle and non-finite coords must never panic
        let inside_pts = route_wire_points(pos2(10.0, 130.0), pos2(50.0, 130.0), n_src, n_dst, 0, &rects);
        assert!(inside_pts.iter().all(|p| p.x.is_finite() && p.y.is_finite()));
        assert!(route_wire_points(pos2(f32::NAN, 0.0), pos2(100.0, 0.0), n_src, n_dst, 0, &rects).is_empty());
        assert!(direct_wire_points(pos2(0.0, f32::INFINITY), pos2(100.0, 0.0)).is_empty());
    }

    #[test]
    fn next_unique_node_id_skips_existing_ids() {
        let mut snarl = Snarl::new();
        snarl.insert_node(Pos2::ZERO, dummy_bio_node("cd_hit_1"));
        snarl.insert_node(pos2(200.0, 0.0), dummy_bio_node("cd_hit_3"));
        assert_eq!(max_node_id_suffix(&snarl), 3);

        let mut counter = 1;
        assert_eq!(next_unique_node_id(&snarl, "cd-hit", &mut counter), "cd_hit_2");
        assert_eq!(next_unique_node_id(&snarl, "cd-hit", &mut counter), "cd_hit_4");
    }

    #[test]
    fn sample_rounded_corridor_stays_within_hull_and_handles_edge_cases() {
        let corners = [
            pos2(0.0, 0.0),
            pos2(100.0, 0.0),
            pos2(200.0, 0.0), // collinear interior point -> simplified out
            pos2(200.0, 120.0),
            pos2(400.0, 120.0),
        ];
        let pts = sample_rounded_corridor(&corners, 32.0 * CRISP_SCALE);
        assert!(pts.len() > 20);
        assert_eq!(pts.first().copied(), Some(pos2(0.0, 0.0)));
        assert_eq!(pts.last().copied(), Some(pos2(400.0, 120.0)));
        for p in &pts {
            assert!(p.x.is_finite() && p.y.is_finite());
            assert!(p.x >= -1e-4 && p.x <= 400.0 + 1e-4, "x overshoot: {p:?}");
            assert!(p.y >= -1e-4 && p.y <= 120.0 + 1e-4, "y overshoot: {p:?}");
        }

        // Tight duplicate/near-zero corners and non-finite inputs
        let tight = [pos2(0.0, 0.0), pos2(0.5, 0.0), pos2(6.0, 8.0), pos2(20.0, 8.0)];
        let tight_pts = sample_rounded_corridor(&tight, 32.0 * CRISP_SCALE);
        assert!(tight_pts.len() >= 2);
        assert!(tight_pts.iter().all(|p| p.x.is_finite() && p.y.is_finite()));
        assert!(sample_rounded_corridor(&[pos2(f32::NAN, 0.0), pos2(10.0, 0.0)], 16.0).is_empty());
    }

    #[test]
    fn polyline_point_and_tangent_at_computes_midpoint_and_tangent() {
        let pts = [pos2(0.0, 10.0), pos2(50.0, 10.0), pos2(100.0, 10.0)];
        let (mid, tangent, total) = polyline_point_and_tangent_at(&pts, 0.5).unwrap();
        assert!((total - 100.0).abs() < 1e-3);
        assert!((mid.x - 50.0).abs() < 1e-3 && (mid.y - 10.0).abs() < 1e-3);
        assert!((tangent.x - 1.0).abs() < 1e-3 && tangent.y.abs() < 1e-3);

        // Diagonal L-bend midpoint at fraction 0.5 lies right at the corner (100, 0)
        let bent = [pos2(0.0, 0.0), pos2(100.0, 0.0), pos2(100.0, 100.0)];
        let (bend_mid, _tan, bend_total) = polyline_point_and_tangent_at(&bent, 0.5).unwrap();
        assert!((bend_total - 200.0).abs() < 1e-3);
        assert!((bend_mid.x - 100.0).abs() < 1e-3 && bend_mid.y.abs() < 1e-3);

        assert!(polyline_point_and_tangent_at(&[pos2(0.0, 0.0)], 0.5).is_none());
    }

    #[test]
    fn route_wire_over_clump_is_deterministic_and_hysteretic() {
        let mut snarl = Snarl::new();
        let n_src = snarl.insert_node(Pos2::ZERO, dummy_bio_node("src"));
        let n_c1 = snarl.insert_node(pos2(300.0, 0.0), dummy_bio_node("c1"));
        let n_c2 = snarl.insert_node(pos2(450.0, 40.0), dummy_bio_node("c2"));
        let n_dst = snarl.insert_node(pos2(900.0, 0.0), dummy_bio_node("dst"));

        let mut rects = HashMap::new();
        let c1_rect = Rect::from_min_max(pos2(260.0, 60.0), pos2(440.0, 200.0));
        let c2_rect = Rect::from_min_max(pos2(460.0, 80.0), pos2(660.0, 220.0));
        rects.insert(n_src, Rect::from_min_max(pos2(0.0, 60.0), pos2(180.0, 220.0)));
        rects.insert(n_c1, c1_rect);
        rects.insert(n_c2, c2_rect);
        rects.insert(n_dst, Rect::from_min_max(pos2(800.0, 60.0), pos2(980.0, 220.0)));

        let from = pos2(180.0, 140.0);
        let to = pos2(800.0, 140.0);
        let (pts_a, side_a) =
            route_wire_points_with_hint(from, to, n_src, n_dst, 0, &rects, None);
        let (pts_b, side_b) =
            route_wire_points_with_hint(from, to, n_src, n_dst, 0, &rects, None);
        assert_eq!(pts_a, pts_b);
        assert!(side_a.is_some());
        assert_eq!(side_a, side_b);

        for win in pts_a.windows(2) {
            assert!(!segment_intersects_rect(win[0], win[1], c1_rect));
            assert!(!segment_intersects_rect(win[0], win[1], c2_rect));
        }

        // Hysteresis: a small vertical nudge must not flip an established side hint
        let (keep_above, s1) = route_wire_points_with_hint(
            pos2(from.x, from.y + 8.0),
            pos2(to.x, to.y + 8.0),
            n_src,
            n_dst,
            0,
            &rects,
            Some(true),
        );
        assert_eq!(s1, Some(true));
        assert!(keep_above.iter().any(|p| p.y < c1_rect.min.y));

        let (keep_below, s2) = route_wire_points_with_hint(
            pos2(from.x, from.y - 8.0),
            pos2(to.x, to.y - 8.0),
            n_src,
            n_dst,
            0,
            &rects,
            Some(false),
        );
        assert_eq!(s2, Some(false));
        assert!(keep_below.iter().any(|p| p.y > c2_rect.max.y));
    }

    #[test]
    fn recommended_cores_honors_global_override_only_for_multithreaded_local_tools() {
        let mut tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "mt-tool",
                "name": "MT",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": { "inputs": [], "outputs": [] },
                "parameters": [],
                "backends": {
                    "local": {
                        "env": { "dependencies": { "python": "3.12.*" } },
                        "command": ["python", "-V"],
                        "requirements": {
                            "cpu_cores": { "min": 1, "recommended": 2, "supports_multithreading": true },
                            "ram_gb": { "min": 1.0, "recommended": 2.0 },
                            "gpu": { "mode": "none", "vram_gb": 0.0 },
                            "env_size_mb": 50.0,
                            "db_size_gb": 0.0
                        }
                    },
                    "online": {
                        "provider": "ebi",
                        "adapter": "adapter.py",
                        "network_required": true,
                        "limits": "none",
                        "privacy_note": "test",
                        "requirements": {
                            "cpu_cores": { "min": 1, "recommended": 1, "supports_multithreading": false },
                            "ram_gb": { "min": 0.5, "recommended": 1.0 },
                            "gpu": { "mode": "none", "vram_gb": 0.0 },
                            "env_size_mb": 0.0,
                            "db_size_gb": 0.0
                        }
                    }
                },
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();

        let hw = HostHardware {
            os_name: "Linux".to_string(),
            is_wsl2: false,
            cpu_cores: 12,
            ram_gb: 32.0,
            free_disk_gb: 100.0,
            gpu_name: None,
            gpu_vram_gb: 0.0,
            env_backend: Some("pixi".to_string()),
            env_binary: Some("pixi".to_string()),
            ram_note: None,
        };

        assert_eq!(recommended_cores(&tool, "local", Some(&hw), None), 2);
        assert_eq!(recommended_cores(&tool, "local", Some(&hw), Some(8)), 8);
        assert_eq!(recommended_cores(&tool, "local", Some(&hw), Some(64)), 12);
        assert_eq!(recommended_cores(&tool, "online", Some(&hw), Some(8)), 1);

        if let Some(ref mut local) = tool.manifest.backends.local {
            local.requirements.cpu_cores.supports_multithreading = false;
        }
        assert_eq!(recommended_cores(&tool, "local", Some(&hw), Some(8)), 2);
    }

    #[test]
    fn auto_layout_places_dag_left_to_right_without_overlap() {
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "io-tool",
                "name": "IO",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [{ "name": "in", "label": "In", "type": "sequence.protein.fasta", "cardinality": "one", "required": false }],
                    "outputs": [{ "name": "out", "label": "Out", "type": "sequence.protein.fasta", "cardinality": "one", "required": true }]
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
        let make_node = |id: &str| BioNode {
            id: id.to_string(),
            tool: tool.clone(),
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: None,
        };
        let mut snarl = Snarl::new();
        let a = snarl.insert_node(pos2(500.0, 500.0), make_node("a"));
        let b = snarl.insert_node(pos2(10.0, 20.0), make_node("b"));
        let c = snarl.insert_node(pos2(10.0, 20.0), make_node("c"));
        let d = snarl.insert_node(pos2(10.0, 20.0), make_node("d"));
        snarl.connect(OutPinId { node: a, output: 0 }, InPinId { node: b, input: 0 });
        snarl.connect(OutPinId { node: a, output: 0 }, InPinId { node: c, input: 0 });
        snarl.connect(OutPinId { node: b, output: 0 }, InPinId { node: d, input: 0 });

        auto_layout_snarl(&mut snarl);

        let pa = snarl.get_node_info(a).unwrap().pos;
        let pb = snarl.get_node_info(b).unwrap().pos;
        let pc = snarl.get_node_info(c).unwrap().pos;
        let pd = snarl.get_node_info(d).unwrap().pos;
        assert!(pa.x < pb.x);
        assert_eq!(pb.x, pc.x);
        assert_ne!(pb.y, pc.y);
        assert!(pb.x < pd.x);

        // Tall multi-port nodes stacked in the same layer must never overlap vertically.
        let tall_tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "tall-tool",
                "name": "Very Long Multi-Output Bioinformatics Node Name",
                "version": "1.0",
                "category": "docking",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [
                        { "name": "in1", "label": "Prepared Receptor Structure (PDBQT)", "type": "structure.pdbqt", "cardinality": "single", "required": true },
                        { "name": "in2", "label": "Prepared Ligand Pose (PDBQT)", "type": "ligand.pdbqt", "cardinality": "single", "required": true },
                        { "name": "in3", "label": "AutoGrid4 Docking Map (FLD)", "type": "docking.grid_fld", "cardinality": "single", "required": false }
                    ],
                    "outputs": [
                        { "name": "out1", "label": "Docking Affinity Table (TSV)", "type": "table.tsv", "cardinality": "single", "required": true },
                        { "name": "out2", "label": "Best Docked Protein-Ligand Complex (PDB)", "type": "structure.pdb", "cardinality": "single", "required": true },
                        { "name": "out3", "label": "Top Docked Ligand Conformation (PDBQT)", "type": "ligand.pdbqt", "cardinality": "single", "required": true },
                        { "name": "out4", "label": "Pocket Surrounding Residues (TSV)", "type": "table.tsv", "cardinality": "single", "required": true },
                        { "name": "out5", "label": "Execution Summary Report (JSON)", "type": "report.json", "cardinality": "single", "required": true }
                    ]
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
        let make_tall = |id: &str| BioNode {
            id: id.to_string(),
            tool: tall_tool.clone(),
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: Some("Queued".to_string()),
        };
        let mut tall_snarl = Snarl::new();
        let t1 = tall_snarl.insert_node(pos2(0.0, 0.0), make_tall("t1"));
        let t2 = tall_snarl.insert_node(pos2(0.0, 10.0), make_tall("t2"));
        auto_layout_snarl(&mut tall_snarl);
        let pt1 = tall_snarl.get_node_info(t1).unwrap().pos;
        let pt2 = tall_snarl.get_node_info(t2).unwrap().pos;
        let est_h = estimated_node_size(&tall_snarl[t1]).y * CRISP_SCALE;
        assert!(pt2.y - pt1.y > est_h);
    }

    #[test]
    fn cycle_detection_and_magnetic_snap_selection_work() {
        let prot_tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "prot-io",
                "name": "Protein IO",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [
                        { "name": "seq_in", "label": "Protein In", "type": "sequence.protein.fasta", "cardinality": "single", "required": true },
                        { "name": "pdb_in", "label": "Structure In", "type": "structure.pdb", "cardinality": "single", "required": false }
                    ],
                    "outputs": [
                        { "name": "seq_out", "label": "Protein Out", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }
                    ]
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

        let mk = |id: &str| BioNode {
            id: id.to_string(),
            tool: prot_tool.clone(),
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: None,
        };

        let mut snarl = Snarl::new();
        let a = snarl.insert_node(pos2(0.0, 0.0), mk("a"));
        let b = snarl.insert_node(pos2(300.0, 0.0), mk("b"));
        let c = snarl.insert_node(pos2(600.0, 0.0), mk("c"));
        let d = snarl.insert_node(pos2(600.0, 200.0), mk("d"));
        snarl.connect(OutPinId { node: a, output: 0 }, InPinId { node: b, input: 0 });
        snarl.connect(OutPinId { node: b, output: 0 }, InPinId { node: c, input: 0 });

        assert!(would_create_cycle(&snarl, a, a));
        assert!(would_create_cycle(&snarl, c, a));
        assert!(!would_create_cycle(&snarl, c, d));

        // Direct self-loop and indirect cycle are rejected with clear messages
        assert!(check_pin_compatibility(
            &snarl,
            OutPinId { node: c, output: 0 },
            InPinId { node: a, input: 0 },
        )
        .is_err());

        // Incompatible port type (protein.fasta -> structure.pdb) is rejected
        assert!(check_pin_compatibility(
            &snarl,
            OutPinId { node: a, output: 0 },
            InPinId { node: d, input: 1 },
        )
        .is_err());

        // Magnetic snap picks compatible pin on D over closer incompatible pin 1 on D
        let mut in_pins = HashMap::new();
        in_pins.insert(
            InPinId { node: d, input: 1 },
            CapturedPin {
                pos: pos2(600.0, 210.0),
                color: Color32::RED,
                dragging: false,
            },
        );
        in_pins.insert(
            InPinId { node: d, input: 0 },
            CapturedPin {
                pos: pos2(600.0, 224.0),
                color: Color32::GREEN,
                dragging: false,
            },
        );
        let out_pins = HashMap::new();
        let (snap_ok, incompat) = find_magnetic_snap_target(
            &snarl,
            DragOrigin::Out(OutPinId { node: a, output: 0 }),
            pos2(598.0, 215.0),
            &in_pins,
            &out_pins,
            26.0 * CRISP_SCALE,
        );
        assert_eq!(snap_ok, Some((DragSnapTarget::In(InPinId { node: d, input: 0 }), pos2(600.0, 224.0))));
        assert!(incompat.is_none());

        // If only incompatible pin is in range, returns explanatory error reason
        in_pins.remove(&InPinId { node: d, input: 0 });
        let (snap_none, incompat_err) = find_magnetic_snap_target(
            &snarl,
            DragOrigin::Out(OutPinId { node: a, output: 0 }),
            pos2(598.0, 212.0),
            &in_pins,
            &out_pins,
            26.0 * CRISP_SCALE,
        );
        assert!(snap_none.is_none());
        assert!(incompat_err.is_some());
    }

    #[test]
    fn direct_bezier_wires_are_smooth_forward_and_loop_cleanly_backward() {
        let fwd = direct_wire_points(pos2(100.0, 200.0), pos2(420.0, 310.0));
        assert!(fwd.len() >= 20);
        assert_eq!(fwd.first().copied(), Some(pos2(100.0, 200.0)));
        assert_eq!(fwd.last().copied(), Some(pos2(420.0, 310.0)));
        assert!(fwd.iter().all(|p| p.x.is_finite() && p.y.is_finite()));

        let bwd = direct_wire_points(pos2(500.0, 200.0), pos2(160.0, 210.0));
        assert!(bwd.len() >= 20);
        assert_eq!(bwd.first().copied(), Some(pos2(500.0, 200.0)));
        assert_eq!(bwd.last().copied(), Some(pos2(160.0, 210.0)));
        assert!(bwd.iter().all(|p| p.x.is_finite() && p.y.is_finite()));
        // Loop flares beyond endpoints instead of collapsing straight between ports
        let max_x = bwd.iter().map(|p| p.x).fold(f32::NEG_INFINITY, f32::max);
        let min_x = bwd.iter().map(|p| p.x).fold(f32::INFINITY, f32::min);
        assert!(max_x > 500.0 && min_x < 160.0);
    }

    #[test]
    fn blank_new_node_parameters_clears_example_strings_but_keeps_auto_and_enums() {
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "plasmid-map",
                "name": "Plasmid Map",
                "version": "1.0",
                "category": "dna-cloning",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": { "inputs": [], "outputs": [] },
                "parameters": [
                    { "name": "enzymes", "label": "Enzymes", "type": "string", "default": "EcoRI, BamHI", "help": "h" },
                    { "name": "chain", "label": "Chain", "type": "string", "default": "auto", "help": "h" },
                    { "name": "format", "label": "Format", "type": "enum", "default": "circular", "options": ["circular", "linear"], "help": "h" },
                    { "name": "threads", "label": "Threads", "type": "integer", "default": 4, "help": "h" }
                ],
                "backends": {},
                "license": "MIT"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();
        let params = blank_new_node_parameters(&tool);
        assert_eq!(params.get("enzymes").and_then(|v| v.as_str()), Some(""));
        assert_eq!(params.get("chain").and_then(|v| v.as_str()), Some("auto"));
        assert_eq!(params.get("format").and_then(|v| v.as_str()), Some("circular"));
        assert_eq!(params.get("threads").and_then(|v| v.as_i64()), Some(4));
    }

    #[test]
    fn socket_hollow_filled_and_snarl_render_tessellate_finitely() {
        let ctx = egui::Context::default();
        let mut fonts = egui::FontDefinitions::default();
        if let Some(prop) = fonts.families.get(&FontFamily::Proportional).cloned() {
            fonts
                .families
                .insert(FontFamily::Name("semibold".into()), prop);
        }
        ctx.set_fonts(fonts);
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "io",
                "name": "Socket IO",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [{ "name": "in", "label": "Input FASTA", "type": "sequence.protein.fasta", "cardinality": "single", "required": false }],
                    "outputs": [{ "name": "out", "label": "Output FASTA", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }]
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

        let mk = |id: &str| BioNode {
            id: id.to_string(),
            tool: tool.clone(),
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: None,
        };
        let mut snarl = Snarl::new();
        let n1 = snarl.insert_node(pos2(80.0, 120.0), mk("n1"));
        let n2 = snarl.insert_node(pos2(460.0, 120.0), mk("n2"));
        let catalog = vec![tool.clone()];
        let mut selected = Some(n1);
        let mut banner = None;
        let mut counter = 3_usize;
        let mut wire_waypoints: HashMap<(OutPinId, InPinId), Vec<Pos2>> = HashMap::new();
        let mut groups: Vec<PresetGroup> = Vec::new();
        let style = SnarlStyle {
            pin_size: Some(10.0),
            wire_width: Some(0.0),
            ..SnarlStyle::new()
        };

        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, vec2(960.0, 600.0))),
            ..Default::default()
        };
        let out = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let mut viewer = BioViewer::new(
                    Id::new("test_snarl"),
                    pal,
                    &catalog,
                    None,
                    None,
                    &mut selected,
                    &mut banner,
                    &mut counter,
                    &mut wire_waypoints,
                    &mut groups,
                );
                snarl.show(&mut viewer, &style, Id::new("test_snarl"), ui);
                let _ = viewer.finish_routed_wires(ctx, &mut snarl);
                let out_p = snarl.out_pin(OutPinId { node: n1, output: 0 });
                let in_p = snarl.in_pin(InPinId { node: n2, input: 0 });
                viewer.connect(&out_p, &in_p, &mut snarl);
            });
        });
        assert_eq!(snarl.wires().count(), 1);
        let clipped = ctx.tessellate(out.shapes, out.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn custom_wire_waypoints_route_segment_and_roundtrip_preset() {
        let from = pos2(100.0, 200.0);
        let to = pos2(500.0, 200.0);
        let mut wps = Vec::new();
        let idx0 = insert_waypoint_at_nearest_segment(from, to, &mut wps, pos2(300.0, 120.0));
        assert_eq!(idx0, 0);
        assert_eq!(wps.len(), 1);

        let idx1 = insert_waypoint_at_nearest_segment(from, to, &mut wps, pos2(200.0, 160.0));
        assert_eq!(idx1, 0);
        let idx2 = insert_waypoint_at_nearest_segment(from, to, &mut wps, pos2(420.0, 165.0));
        assert_eq!(idx2, 2);
        assert_eq!(wps.len(), 3);

        let pts = route_custom_wire_points(from, to, &wps);
        assert!(pts.len() >= 10);
        assert_eq!(pts.first().copied(), Some(from));
        assert_eq!(pts.last().copied(), Some(to));
        assert!(pts.iter().all(|p| p.x.is_finite() && p.y.is_finite()));
        let min_y = pts.iter().map(|p| p.y).fold(f32::INFINITY, f32::min);
        assert!(min_y < 140.0, "custom wire did not pass through upper bend: min_y={min_y}");

        let tool: ToolSummary = serde_json::from_value(serde_json::json!({
            "manifest": {
                "schema_version": "1.0",
                "id": "io",
                "name": "Socket IO",
                "version": "1.0",
                "category": "sequence-qc",
                "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                "ports": {
                    "inputs": [{ "name": "in", "label": "Input", "type": "sequence.protein.fasta", "cardinality": "single", "required": false }],
                    "outputs": [{ "name": "out", "label": "Output", "type": "sequence.protein.fasta", "cardinality": "single", "required": true }]
                },
                "parameters": [],
                "backends": {},
                "license": "Non-Commercial Academic (Test)"
            },
            "installed": true,
            "active_mode": "local",
            "warnings": {}
        }))
        .unwrap();

        let mk = |id: &str| BioNode {
            id: id.to_string(),
            tool: tool.clone(),
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: None,
        };
        let mut snarl = Snarl::new();
        let n1 = snarl.insert_node(pos2(80.0, 120.0), mk("n1"));
        let n2 = snarl.insert_node(pos2(500.0, 120.0), mk("n2"));
        let out_pin = OutPinId { node: n1, output: 0 };
        let in_pin = InPinId { node: n2, input: 0 };
        snarl.connect(out_pin, in_pin);
        let mut map = HashMap::new();
        map.insert((out_pin, in_pin), vec![pos2(240.0, 60.0), pos2(380.0, 60.0)]);
        let mut groups = Vec::new();
        add_canvas_group(&mut groups, 40.0, 20.0, 300.0, 180.0, "Design Stage");

        let preset = snarl_to_preset(
            &snarl,
            PresetMetadata {
                name: "Waypoints".into(),
                description: "d".into(),
                author: None,
            },
            &map,
            &groups,
        );
        assert_eq!(preset.edges.len(), 1);
        assert_eq!(preset.edges[0].waypoints.len(), 2);
        assert_eq!(preset.groups.len(), 1);
        assert_eq!(preset.groups[0].title, "Design Stage");

        let (loaded_snarl, loaded_wps) = load_preset_into_snarl_with_waypoints(&preset, &[tool], None, None);
        assert_eq!(loaded_snarl.wires().count(), 1);
        assert_eq!(loaded_wps.values().map(|v| v.len()).sum::<usize>(), 2);
    }

    #[test]
    fn smooth_wire_curves_have_no_sharp_corners_and_groups_tessellate_finitely() {
        let max_turn_cos = |pts: &[Pos2]| -> f32 {
            let mut min_cos = 1.0_f32;
            for w in pts.windows(3) {
                let d1 = w[1] - w[0];
                let d2 = w[2] - w[1];
                let l1 = d1.length();
                let l2 = d2.length();
                if l1 > 1e-3 && l2 > 1e-3 {
                    min_cos = min_cos.min((d1 / l1).dot(d2 / l2));
                }
            }
            min_cos
        };

        // 1. Steep diagonal forward wire + custom waypoint S-curve + backward loop should all be smooth (turn < ~40 deg)
        let steep = direct_wire_points(pos2(200.0, 100.0), pos2(220.0, 420.0));
        assert!(max_turn_cos(&steep) > 0.75, "steep curve had sharp bend: {}", max_turn_cos(&steep));

        let custom = route_custom_wire_points(
            pos2(100.0, 200.0),
            pos2(500.0, 320.0),
            &[pos2(240.0, 380.0), pos2(380.0, 140.0)],
        );
        assert!(max_turn_cos(&custom) > 0.75, "custom spline had sharp bend: {}", max_turn_cos(&custom));

        let mut snarl_obs = Snarl::new();
        let mut rects = HashMap::new();
        let n_src = snarl_obs.insert_node(Pos2::ZERO, dummy_bio_node("src"));
        let n_mid = snarl_obs.insert_node(Pos2::ZERO, dummy_bio_node("mid"));
        let n_dst = snarl_obs.insert_node(Pos2::ZERO, dummy_bio_node("dst"));
        rects.insert(n_src, Rect::from_min_max(pos2(0.0, 60.0), pos2(200.0, 200.0)));
        rects.insert(n_mid, Rect::from_min_max(pos2(280.0, 40.0), pos2(520.0, 220.0)));
        rects.insert(n_dst, Rect::from_min_max(pos2(600.0, 60.0), pos2(800.0, 200.0)));
        let obs_pts = route_wire_points(pos2(200.0, 130.0), pos2(600.0, 130.0), n_src, n_dst, 0, &rects);
        assert!(max_turn_cos(&obs_pts) > 0.75, "obstacle arch had sharp corner: {}", max_turn_cos(&obs_pts));

        let bwd_pts = route_wire_points(pos2(800.0, 130.0), pos2(0.0, 130.0), n_dst, n_src, 0, &rects);
        assert!(max_turn_cos(&bwd_pts) > 0.75, "backward loop had sharp corner: {}", max_turn_cos(&bwd_pts));

        // 2. Canvas groups + custom wires + license corner triangles tessellate cleanly
        let ctx = egui::Context::default();
        let mut fonts = egui::FontDefinitions::default();
        if let Some(prop) = fonts.families.get(&FontFamily::Proportional).cloned() {
            fonts
                .families
                .insert(FontFamily::Name("semibold".into()), prop);
        }
        ctx.set_fonts(fonts);
        let pal = Palette::for_mode(crate::theme::ThemeMode::Dark);
        let mk_tool = |id: &str, lic: &str| -> ToolSummary {
            serde_json::from_value(serde_json::json!({
                "manifest": {
                    "schema_version": "1.0",
                    "id": id,
                    "name": id,
                    "version": "1.0",
                    "category": "docking",
                    "description": { "summary": "s", "when_to_use": "w", "citation": "c", "docs_url": "https://example.org" },
                    "ports": {
                        "inputs": [{ "name": "in", "label": "In", "type": "structure.pdb", "cardinality": "single", "required": false }],
                        "outputs": [{ "name": "out", "label": "Out", "type": "structure.pdb", "cardinality": "single", "required": true }]
                    },
                    "parameters": [],
                    "backends": {},
                    "license": lic
                },
                "installed": true,
                "active_mode": "local",
                "warnings": {}
            }))
            .unwrap()
        };
        let t_comm = mk_tool("comm", "MIT");
        let t_acad = mk_tool("acad", "Non-Commercial Academic (Cao Lab)");
        let mk = |id: &str, t: &ToolSummary| BioNode {
            id: id.to_string(),
            tool: t.clone(),
            mode: "local".to_string(),
            cpu_cores: 1,
            pause_after: false,
            parameters: Map::new(),
            extra_args: String::new(),
            static_inputs: BTreeMap::new(),
            run_status: None,
        };
        let mut snarl = Snarl::new();
        let n1 = snarl.insert_node(pos2(60.0, 120.0), mk("n1", &t_comm));
        let _n_mid = snarl.insert_node(pos2(300.0, 120.0), mk("n_mid", &t_acad));
        let n2 = snarl.insert_node(pos2(560.0, 120.0), mk("n2", &t_comm));
        let out_pin = OutPinId { node: n1, output: 0 };
        let in_pin = InPinId { node: n2, input: 0 };
        snarl.connect(out_pin, in_pin);

        let catalog = vec![t_comm, t_acad];
        let mut selected = None;
        let mut banner = None;
        let mut counter = 4_usize;
        let mut wire_waypoints = HashMap::new();
        wire_waypoints.insert((out_pin, in_pin), vec![pos2(360.0, 40.0)]);
        let mut groups = Vec::new();
        add_canvas_group(&mut groups, 20.0, 30.0, 320.0, 220.0, "Screening Segment");
        let style = SnarlStyle {
            pin_size: Some(10.0),
            wire_width: Some(0.0),
            ..SnarlStyle::new()
        };
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, vec2(1024.0, 640.0))),
            ..Default::default()
        };
        let out = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let mut viewer = BioViewer::new(
                    Id::new("test_corner_wp"),
                    pal,
                    &catalog,
                    None,
                    None,
                    &mut selected,
                    &mut banner,
                    &mut counter,
                    &mut wire_waypoints,
                    &mut groups,
                );
                snarl.show(&mut viewer, &style, Id::new("test_corner_wp"), ui);
                let _ = viewer.finish_routed_wires(ctx, &mut snarl);
            });
        });
        let clipped = ctx.tessellate(out.shapes, out.pixels_per_point);
        assert!(!clipped.is_empty());
        for c in clipped {
            assert!(c.clip_rect.max.x.is_finite() && c.clip_rect.max.y.is_finite());
        }
    }

    #[test]
    fn wire_padding_does_not_snap_early_avoids_close_third_node_and_projects_polyline() {
        let mut snarl = Snarl::new();
        let n_src = snarl.insert_node(Pos2::ZERO, dummy_bio_node("src"));
        let n_mid = snarl.insert_node(Pos2::ZERO, dummy_bio_node("mid"));
        let n_dst = snarl.insert_node(Pos2::ZERO, dummy_bio_node("dst"));

        // Wire at y=130 passing 12 logical px (24 graph units) above n_mid (y=154..300) must stay direct
        let mut rects = HashMap::new();
        rects.insert(n_src, Rect::from_min_max(pos2(0.0, 60.0), pos2(200.0, 200.0)));
        rects.insert(n_mid, Rect::from_min_max(pos2(280.0, 154.0), pos2(520.0, 300.0)));
        rects.insert(n_dst, Rect::from_min_max(pos2(600.0, 60.0), pos2(800.0, 200.0)));

        let pts_near = route_wire_points(pos2(200.0, 130.0), pos2(600.0, 130.0), n_src, n_dst, 0, &rects);
        assert!(
            pts_near.iter().all(|p| (p.y - 130.0).abs() < 1.0),
            "wire at 12px clearance snapped early instead of staying smooth & direct"
        );

        // A third node sitting close (20 graph units) to the output port must NOT be dropped as an obstacle
        let mut close_rects = HashMap::new();
        let close_mid = Rect::from_min_max(pos2(220.0, 60.0), pos2(460.0, 220.0));
        close_rects.insert(n_src, Rect::from_min_max(pos2(0.0, 60.0), pos2(200.0, 200.0)));
        close_rects.insert(n_mid, close_mid);
        close_rects.insert(n_dst, Rect::from_min_max(pos2(540.0, 60.0), pos2(740.0, 200.0)));

        let pts_close = route_wire_points(pos2(200.0, 130.0), pos2(540.0, 130.0), n_src, n_dst, 0, &close_rects);
        for win in pts_close.windows(2) {
            assert!(
                !segment_intersects_rect(win[0], win[1], close_mid),
                "segment {:?}->{:?} sliced through close middle node {close_mid:?}",
                win[0],
                win[1]
            );
        }

        // Polyline projection snaps cleanly onto curved wires
        let curve = direct_wire_points(pos2(100.0, 200.0), pos2(500.0, 320.0));
        let proj = closest_point_on_polyline(pos2(300.0, 270.0), &curve).unwrap();
        assert!(proj.is_finite());
        assert!(polyline_distance(proj, &curve) < 1e-2);
    }
}
