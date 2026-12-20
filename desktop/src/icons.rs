use eframe::egui::{self, pos2, vec2, Color32, CornerRadius, Rect, Response, Sense, Stroke, Ui};

#[derive(Clone, Copy)]
pub enum PinLegendShape {
    Circle,
    Square,
    Triangle,
}

pub fn draw_brand_mark(ui: &mut Ui, size: f32, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(vec2(size, size), Sense::hover());
    let p = ui.painter_at(rect);
    let c = rect.center();
    let r = size * 0.14;
    let left = pos2(c.x - size * 0.28, c.y + size * 0.18);
    let top = pos2(c.x, c.y - size * 0.28);
    let right = pos2(c.x + size * 0.28, c.y + size * 0.18);
    let stroke = Stroke::new(1.5_f32, color);

    p.line_segment([left, top], stroke);
    p.line_segment([top, right], stroke);
    p.line_segment([left, right], Stroke::new(1.2_f32, color.linear_multiply(0.55)));
    p.circle_filled(top, r, color);
    p.circle_filled(left, r, color);
    p.circle_filled(right, r, color);
}

pub fn draw_chevron_at(painter: &egui::Painter, rect: Rect, open: bool, color: Color32) {
    let c = rect.center();
    let stroke = Stroke::new(1.5_f32, color);
    if open {
        painter.line_segment([pos2(c.x - 3.5, c.y - 1.5), pos2(c.x, c.y + 2.0)], stroke);
        painter.line_segment([pos2(c.x, c.y + 2.0), pos2(c.x + 3.5, c.y - 1.5)], stroke);
    } else {
        painter.line_segment([pos2(c.x - 1.5, c.y - 3.5), pos2(c.x + 2.0, c.y)], stroke);
        painter.line_segment([pos2(c.x + 2.0, c.y), pos2(c.x - 1.5, c.y + 3.5)], stroke);
    }
}

pub fn draw_folder(painter: &egui::Painter, rect: Rect, open: bool, color: Color32) {
    let l = rect.left() + 1.0;
    let r = rect.right() - 1.0;
    let t = rect.top() + 2.0;
    let b = rect.bottom() - 2.0;
    let tab_r = l + (r - l) * 0.42;
    let tab_b = t + 2.5;
    let stroke = Stroke::new(1.4_f32, color);

    // Folder tab + back plate
    painter.line_segment([pos2(l, t), pos2(tab_r - 1.5, t)], stroke);
    painter.line_segment([pos2(tab_r - 1.5, t), pos2(tab_r + 1.0, tab_b)], stroke);
    painter.line_segment([pos2(tab_r + 1.0, tab_b), pos2(r, tab_b)], stroke);
    painter.line_segment([pos2(l, t), pos2(l, b)], stroke);
    painter.line_segment([pos2(l, b), pos2(r, b)], stroke);
    painter.line_segment([pos2(r, tab_b), pos2(r, b)], stroke);

    if open {
        let flap_t = tab_b + 2.6;
        painter.rect_filled(
            Rect::from_min_max(pos2(l + 1.0, flap_t), pos2(r - 1.0, b - 0.8)),
            1.0,
            color.gamma_multiply(0.18),
        );
        painter.line_segment([pos2(l + 0.5, flap_t), pos2(r - 0.5, flap_t)], stroke);
    }
}

pub fn draw_file_doc(painter: &egui::Painter, rect: Rect, accent: Color32) {
    let l = rect.left() + 2.0;
    let r = rect.right() - 2.0;
    let t = rect.top() + 1.5;
    let b = rect.bottom() - 1.5;
    let fold = 3.2_f32;
    let stroke = Stroke::new(1.35_f32, accent);

    painter.line_segment([pos2(l, t), pos2(r - fold, t)], stroke);
    painter.line_segment([pos2(r - fold, t), pos2(r, t + fold)], stroke);
    painter.line_segment([pos2(r, t + fold), pos2(r, b)], stroke);
    painter.line_segment([pos2(r, b), pos2(l, b)], stroke);
    painter.line_segment([pos2(l, b), pos2(l, t)], stroke);
    // Dog-ear crease
    painter.line_segment([pos2(r - fold, t), pos2(r - fold, t + fold)], stroke);
    painter.line_segment([pos2(r - fold, t + fold), pos2(r, t + fold)], stroke);
}

pub fn draw_chevron(ui: &mut Ui, open: bool, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(vec2(12.0, 12.0), Sense::hover());
    let p = ui.painter_at(rect);
    let c = rect.center();
    let stroke = Stroke::new(1.5_f32, color);
    if open {
        p.line_segment([pos2(c.x - 3.5, c.y - 1.5), pos2(c.x, c.y + 2.0)], stroke);
        p.line_segment([pos2(c.x, c.y + 2.0), pos2(c.x + 3.5, c.y - 1.5)], stroke);
    } else {
        p.line_segment([pos2(c.x - 1.5, c.y - 3.5), pos2(c.x + 2.0, c.y)], stroke);
        p.line_segment([pos2(c.x + 2.0, c.y), pos2(c.x - 1.5, c.y + 3.5)], stroke);
    }
}

pub fn draw_plus(painter: &egui::Painter, rect: Rect, color: Color32) {
    let c = rect.center();
    let d = rect.width().min(rect.height()) * 0.26;
    let stroke = Stroke::new(1.5_f32, color);
    painter.line_segment([pos2(c.x - d, c.y), pos2(c.x + d, c.y)], stroke);
    painter.line_segment([pos2(c.x, c.y - d), pos2(c.x, c.y + d)], stroke);
}

pub fn draw_close(painter: &egui::Painter, rect: Rect, color: Color32) {
    let c = rect.center();
    let d = rect.width().min(rect.height()) * 0.23;
    let stroke = Stroke::new(1.5_f32, color);
    painter.line_segment([pos2(c.x - d, c.y - d), pos2(c.x + d, c.y + d)], stroke);
    painter.line_segment([pos2(c.x + d, c.y - d), pos2(c.x - d, c.y + d)], stroke);
}

pub fn draw_play(ui: &mut Ui, size: f32, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(vec2(size, size), Sense::hover());
    let p = ui.painter_at(rect);
    let c = rect.center();
    let dx = size * 0.28;
    let dy = size * 0.34;
    p.add(egui::Shape::convex_polygon(
        vec![
            pos2(c.x - dx * 0.7, c.y - dy),
            pos2(c.x + dx * 1.1, c.y),
            pos2(c.x - dx * 0.7, c.y + dy),
        ],
        color,
        Stroke::NONE,
    ));
}

pub fn draw_pin_legend_glyph(ui: &mut Ui, kind: PinLegendShape, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(vec2(11.0, 11.0), Sense::hover());
    let p = ui.painter_at(rect);
    let c = rect.center();
    let r = 3.8_f32;
    match kind {
        PinLegendShape::Circle => {
            p.circle_filled(c, r, color);
        }
        PinLegendShape::Square => {
            p.rect_filled(Rect::from_center_size(c, vec2(r * 1.85, r * 1.85)), 1.5, color);
        }
        PinLegendShape::Triangle => {
            p.add(egui::Shape::convex_polygon(
                vec![
                    pos2(c.x, c.y - r),
                    pos2(c.x + r, c.y + r * 0.85),
                    pos2(c.x - r, c.y + r * 0.85),
                ],
                color,
                Stroke::NONE,
            ));
        }
    }
}

pub fn icon_button(
    ui: &mut Ui,
    size: f32,
    fill: Color32,
    hover_fill: Color32,
    stroke_color: Color32,
    tooltip: &str,
    draw_fn: impl FnOnce(&egui::Painter, Rect, Color32),
) -> Response {
    let (rect, resp) = ui.allocate_exact_size(vec2(size, size), Sense::click());
    let bg = if resp.hovered() { hover_fill } else { fill };
    ui.painter().rect_filled(rect, CornerRadius::same(5), bg);
    draw_fn(ui.painter(), rect, stroke_color);
    resp.on_hover_text(tooltip)
}

fn dist_to_segment(px: f32, py: f32, ax: f32, ay: f32, bx: f32, by: f32) -> f32 {
    let dx = bx - ax;
    let dy = by - ay;
    let len_sq = dx * dx + dy * dy;
    if len_sq == 0.0 {
        return (px - ax).hypot(py - ay);
    }
    let t = (((px - ax) * dx + (py - ay) * dy) / len_sq).clamp(0.0, 1.0);
    (px - (ax + t * dx)).hypot(py - (ay + t * dy))
}

fn rounded_box_sdf(px: f32, py: f32, cx: f32, cy: f32, hx: f32, hy: f32, r: f32) -> f32 {
    let qx = (px - cx).abs() - hx + r;
    let qy = (py - cy).abs() - hy + r;
    qx.max(0.0).hypot(qy.max(0.0)) + qx.max(qy).min(0.0) - r
}

/// Generates the 64x64 RGBA window & taskbar icon matching `draw_brand_mark`.
pub fn app_window_icon() -> egui::IconData {
    const SIZE: u32 = 64;
    let mut rgba = Vec::with_capacity((SIZE * SIZE * 4) as usize);

    let top = (32.0_f32, 17.5_f32);
    let left = (18.0_f32, 44.0_f32);
    let right = (46.0_f32, 44.0_f32);

    for y in 0..SIZE {
        for x in 0..SIZE {
            let mut r_sum = 0.0_f32;
            let mut g_sum = 0.0_f32;
            let mut b_sum = 0.0_f32;
            let mut cov = 0.0_f32;

            for sy in 0..4 {
                for sx in 0..4 {
                    let px = x as f32 + (sx as f32 + 0.5) * 0.25;
                    let py = y as f32 + (sy as f32 + 0.5) * 0.25;
                    let tile_sdf = rounded_box_sdf(px, py, 32.0, 32.0, 30.0, 30.0, 14.0);
                    if tile_sdf > 0.0 {
                        continue;
                    }

                    let (sr, sg, sb) = if tile_sdf > -1.5 {
                        (0x2A as f32, 0x39 as f32, 0x47 as f32)
                    } else {
                        let d_nodes = (px - top.0)
                            .hypot(py - top.1)
                            .min((px - left.0).hypot(py - left.1))
                            .min((px - right.0).hypot(py - right.1));
                        if d_nodes <= 2.6 {
                            (0x34 as f32, 0xD3 as f32, 0x99 as f32)
                        } else if d_nodes <= 6.2 {
                            (0x10 as f32, 0xB9 as f32, 0x81 as f32)
                        } else if dist_to_segment(px, py, left.0, left.1, top.0, top.1) <= 1.8
                            || dist_to_segment(px, py, top.0, top.1, right.0, right.1) <= 1.8
                        {
                            (0x10 as f32, 0xB9 as f32, 0x81 as f32)
                        } else if dist_to_segment(px, py, left.0, left.1, right.0, right.1) <= 1.4 {
                            (0x0C as f32, 0x7C as f32, 0x58 as f32)
                        } else {
                            let t = (py / 64.0).clamp(0.0, 1.0);
                            (
                                19.0 * (1.0 - t) + 12.0 * t,
                                27.0 * (1.0 - t) + 17.0 * t,
                                34.0 * (1.0 - t) + 22.0 * t,
                            )
                        }
                    };
                    r_sum += sr;
                    g_sum += sg;
                    b_sum += sb;
                    cov += 1.0;
                }
            }

            if cov > 0.0 {
                rgba.push((r_sum / cov).round() as u8);
                rgba.push((g_sum / cov).round() as u8);
                rgba.push((b_sum / cov).round() as u8);
                rgba.push(((cov / 16.0) * 255.0).round() as u8);
            } else {
                rgba.extend_from_slice(&[0, 0, 0, 0]);
            }
        }
    }

    egui::IconData {
        rgba,
        width: SIZE,
        height: SIZE,
    }
}

#[cfg(test)]
mod tests {
    use super::app_window_icon;

    #[test]
    fn generates_64x64_rgba_brand_icon() {
        let icon = app_window_icon();
        assert_eq!(icon.width, 64);
        assert_eq!(icon.height, 64);
        assert_eq!(icon.rgba.len(), 64 * 64 * 4);
        assert_eq!(icon.rgba[3], 0);
        let center = ((32 * 64 + 32) * 4) as usize;
        assert_eq!(icon.rgba[center + 3], 255);
        let top_node = ((18 * 64 + 32) * 4) as usize;
        assert!(icon.rgba[top_node + 1] > icon.rgba[top_node]);
    }
}
