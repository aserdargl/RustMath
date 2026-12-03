use egui::{Align2, Color32, CornerRadius, FontId, Pos2, Rect, Sense, Stroke, Ui, Vec2};
use rustsheet_core::{
    evaluate_chart, render_chart_svg, ChartKind, ChartSeriesSpec, ChartSpec, EvaluatedChart,
    TrendlineKind, Workbook, CHART_PALETTE,
};

use crate::theme::{pill_button, SheetPalette};

/// Interactive pan/zoom viewport state per chart.
#[derive(Default, Clone)]
pub struct ChartViewport {
    pub custom_bounds: Option<(f64, f64, f64, f64)>,
}

impl ChartViewport {
    pub fn reset(&mut self) {
        self.custom_bounds = None;
    }
}

/// Interactive chart canvas widget (usable both in full Charts tab AND docked live panel).
pub fn draw_chart_canvas(
    ui: &mut Ui,
    pal: &SheetPalette,
    wb: &Workbook,
    spec: &ChartSpec,
    viewport: &mut ChartViewport,
    height: f32,
) {
    let eval = match evaluate_chart(wb, spec) {
        Ok(c) => c,
        Err(msg) => {
            egui::Frame::group(ui.style())
                .fill(pal.grid_bg)
                .stroke(Stroke::new(1.0, pal.border))
                .show(ui, |ui| {
                    ui.set_min_size(Vec2::new(ui.available_width().max(200.0), height));
                    ui.centered_and_justified(|ui| {
                        ui.label(egui::RichText::new(msg).color(pal.text_muted));
                    });
                });
            return;
        }
    };

    let avail = Vec2::new(ui.available_width().max(220.0), height.max(180.0));
    let (rect, resp) = ui.allocate_exact_size(avail, Sense::click_and_drag());

    let (base_x0, base_x1, base_y0, base_y1) = padded_bounds(&eval, spec);
    let (mut x_min, mut x_max, mut y_min, mut y_max) =
        viewport.custom_bounds.unwrap_or((base_x0, base_x1, base_y0, base_y1));

    let pad_l = 58.0;
    let pad_r = 20.0;
    let pad_t = 34.0;
    let pad_b = 42.0;
    let plot_rect = Rect::from_min_max(
        Pos2::new(rect.left() + pad_l, rect.top() + pad_t),
        Pos2::new((rect.right() - pad_r).max(rect.left() + pad_l + 40.0), (rect.bottom() - pad_b).max(rect.top() + pad_t + 40.0)),
    );

    if resp.double_clicked() {
        viewport.reset();
        x_min = base_x0;
        x_max = base_x1;
        y_min = base_y0;
        y_max = base_y1;
    }

    // Pan
    if resp.dragged() {
        let d = resp.drag_delta();
        let dx = -(d.x as f64) / (plot_rect.width() as f64) * (x_max - x_min);
        let dy = (d.y as f64) / (plot_rect.height() as f64) * (y_max - y_min);
        x_min += dx;
        x_max += dx;
        y_min += dy;
        y_max += dy;
        viewport.custom_bounds = Some((x_min, x_max, y_min, y_max));
    }

    // Scroll zoom
    if resp.hovered() {
        let scroll = ui.input(|i| i.raw_scroll_delta.y);
        if scroll.abs() > 0.1 {
            let factor = if scroll > 0.0 { 0.88 } else { 1.14 };
            let cx = 0.5 * (x_min + x_max);
            let cy = 0.5 * (y_min + y_max);
            let hw = 0.5 * (x_max - x_min) * factor;
            let hh = 0.5 * (y_max - y_min) * factor;
            if hw > 1e-8 && hh > 1e-8 && hw < 1e12 && hh < 1e12 {
                x_min = cx - hw;
                x_max = cx + hw;
                y_min = cy - hh;
                y_max = cy + hh;
                viewport.custom_bounds = Some((x_min, x_max, y_min, y_max));
            }
        }
    }

    let p = ui.painter_at(rect);
    p.rect(
        rect,
        CornerRadius::same(6),
        pal.grid_bg,
        Stroke::new(1.0, pal.border),
        egui::StrokeKind::Inside,
    );

    // Title
    p.text(
        Pos2::new(rect.center().x, rect.top() + 16.0),
        Align2::CENTER_CENTER,
        &eval.title,
        FontId::proportional(13.5),
        pal.text,
    );

    // Plot frame
    p.rect_stroke(
        plot_rect,
        CornerRadius::ZERO,
        Stroke::new(1.0, pal.border),
        egui::StrokeKind::Inside,
    );

    let to_x = |x: f64| -> f32 {
        let t = ((x - x_min) / (x_max - x_min).max(1e-12)) as f32;
        plot_rect.left() + t * plot_rect.width()
    };
    let to_y = |y: f64| -> f32 {
        let t = ((y - y_min) / (y_max - y_min).max(1e-12)) as f32;
        plot_rect.bottom() - t * plot_rect.height()
    };

    // Grid & tick labels
    let step_x = nice_step((x_max - x_min) / 6.0);
    let step_y = nice_step((y_max - y_min) / 5.0);

    let mut gx = (x_min / step_x).ceil() * step_x;
    let mut guard = 0;
    while gx <= x_max && guard < 40 {
        let sx = to_x(gx);
        if sx >= plot_rect.left() - 1.0 && sx <= plot_rect.right() + 1.0 {
            if spec.show_grid {
                p.line_segment(
                    [Pos2::new(sx, plot_rect.top()), Pos2::new(sx, plot_rect.bottom())],
                    Stroke::new(0.8, pal.grid_line),
                );
            }
            let tick_txt = if eval.categorical_x {
                let idx = gx.round() as isize - 1;
                if idx >= 0 && (idx as usize) < eval.categories.len() && (gx - gx.round()).abs() < 0.05 {
                    truncate_label(&eval.categories[idx as usize], 10)
                } else {
                    String::new()
                }
            } else {
                format_tick(gx)
            };
            if !tick_txt.is_empty() {
                p.text(
                    Pos2::new(sx, plot_rect.bottom() + 4.0),
                    Align2::CENTER_TOP,
                    tick_txt,
                    FontId::monospace(10.0),
                    pal.text_muted,
                );
            }
        }
        gx += step_x;
        guard += 1;
    }

    let mut gy = (y_min / step_y).ceil() * step_y;
    guard = 0;
    while gy <= y_max && guard < 40 {
        let sy = to_y(gy);
        if sy >= plot_rect.top() - 1.0 && sy <= plot_rect.bottom() + 1.0 {
            if spec.show_grid {
                p.line_segment(
                    [Pos2::new(plot_rect.left(), sy), Pos2::new(plot_rect.right(), sy)],
                    Stroke::new(0.8, pal.grid_line),
                );
            }
            p.text(
                Pos2::new(plot_rect.left() - 6.0, sy),
                Align2::RIGHT_CENTER,
                format_tick(gy),
                FontId::monospace(10.0),
                pal.text_muted,
            );
        }
        gy += step_y;
        guard += 1;
    }

    // Axis labels
    p.text(
        Pos2::new(plot_rect.center().x, rect.bottom() - 8.0),
        Align2::CENTER_BOTTOM,
        &eval.x_label,
        FontId::proportional(11.5),
        pal.text_muted,
    );
    p.text(
        Pos2::new(rect.left() + 8.0, plot_rect.top() - 10.0),
        Align2::LEFT_CENTER,
        &eval.y_label,
        FontId::proportional(11.0),
        pal.text_muted,
    );

    // Clipped plot painter for curves/bars/markers
    let pp = ui.painter_at(plot_rect);

    let total_s = eval.series.len().max(1);
    for (si, s) in eval.series.iter().enumerate() {
        let col = Color32::from_rgb(s.color[0], s.color[1], s.color[2]);
        match spec.kind {
            ChartKind::Bar | ChartKind::Histogram => {
                let n = s.points.len().max(1);
                let slot_w = plot_rect.width() / n as f32;
                let bar_w = (slot_w * 0.72 / total_s as f32).clamp(3.0, 48.0);
                let base_y = to_y(0.0).clamp(plot_rect.top(), plot_rect.bottom());
                for (pi, &(xv, yv)) in s.points.iter().enumerate() {
                    let cx = if spec.kind == ChartKind::Histogram {
                        to_x(xv)
                    } else {
                        plot_rect.left() + (pi as f32 + 0.5) * slot_w
                    };
                    let bx = cx - 0.5 * bar_w * total_s as f32 + si as f32 * bar_w;
                    let py = to_y(yv);
                    let bar_rect = Rect::from_min_max(
                        Pos2::new(bx, py.min(base_y)),
                        Pos2::new(bx + bar_w - 1.0, py.max(base_y)),
                    );
                    pp.rect_filled(
                        bar_rect,
                        CornerRadius::same(2),
                        Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), 210),
                    );
                    pp.rect_stroke(bar_rect, CornerRadius::same(2), Stroke::new(1.0, col), egui::StrokeKind::Inside);
                }
            }
            ChartKind::Scatter => {
                for &(xv, yv) in &s.points {
                    let pt = Pos2::new(to_x(xv), to_y(yv));
                    pp.circle_filled(pt, 4.2, col);
                    pp.circle_stroke(pt, 4.2, Stroke::new(1.2, pal.grid_bg));
                }
            }
            ChartKind::Line | ChartKind::Area => {
                let pts: Vec<Pos2> = s
                    .points
                    .iter()
                    .map(|&(xv, yv)| Pos2::new(to_x(xv), to_y(yv)))
                    .collect();
                if spec.kind == ChartKind::Area && pts.len() >= 2 {
                    let base_y = to_y(0.0).clamp(plot_rect.top(), plot_rect.bottom());
                    let fill_col = Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), 44);
                    for win in pts.windows(2) {
                        let poly = vec![
                            Pos2::new(win[0].x, base_y),
                            win[0],
                            win[1],
                            Pos2::new(win[1].x, base_y),
                        ];
                        pp.add(egui::Shape::convex_polygon(poly, fill_col, Stroke::NONE));
                    }
                }
                if pts.len() >= 2 {
                    pp.add(egui::Shape::line(pts.clone(), Stroke::new(2.2, col)));
                }
                if spec.show_markers {
                    for pt in pts {
                        pp.circle_filled(pt, 3.2, col);
                        pp.circle_stroke(pt, 3.2, Stroke::new(1.0, pal.grid_bg));
                    }
                }
            }
        }

        // Trendline overlay
        if let Some(tl) = &s.trendline {
            let tpts: Vec<Pos2> = tl
                .curve_points
                .iter()
                .map(|&(xv, yv)| Pos2::new(to_x(xv), to_y(yv)))
                .collect();
            for chunk in tpts.chunks(2) {
                if chunk.len() == 2 {
                    pp.line_segment([chunk[0], chunk[1]], Stroke::new(1.6, col));
                }
            }
        }
    }

    // Legend & trendline equations overlay
    if spec.show_legend && !eval.series.is_empty() {
        let mut ly = plot_rect.top() + 8.0;
        let lx = plot_rect.right() - 10.0;
        for s in &eval.series {
            let col = Color32::from_rgb(s.color[0], s.color[1], s.color[2]);
            let mut label = s.name.clone();
            if let Some(tl) = &s.trendline {
                if let Some(r2) = tl.r_squared {
                    label.push_str(&format!("  |  {} (R²={:.4})", tl.equation, r2));
                } else {
                    label.push_str(&format!("  |  {}", tl.equation));
                }
            }
            let galley = p.layout_no_wrap(label.clone(), FontId::proportional(11.0), pal.text);
            let badge_w = galley.size().x + 22.0;
            let badge_rect = Rect::from_min_size(
                Pos2::new(lx - badge_w, ly),
                Vec2::new(badge_w, 18.0),
            );
            p.rect_filled(
                badge_rect,
                CornerRadius::same(4),
                Color32::from_rgba_unmultiplied(pal.panel_bg.r(), pal.panel_bg.g(), pal.panel_bg.b(), 220),
            );
            p.rect_stroke(badge_rect, CornerRadius::same(4), Stroke::new(0.8, pal.border), egui::StrokeKind::Inside);
            p.circle_filled(Pos2::new(badge_rect.left() + 8.0, badge_rect.center().y), 4.0, col);
            p.text(
                Pos2::new(badge_rect.left() + 16.0, badge_rect.center().y),
                Align2::LEFT_CENTER,
                label,
                FontId::proportional(11.0),
                pal.text,
            );
            ly += 21.0;
        }
    }

    // Hover crosshair + nearest data point snap tooltip
    if let Some(hover) = resp.hover_pos() {
        if plot_rect.contains(hover) {
            let mut best: Option<(f32, Pos2, String, f64, f64, Color32)> = None;
            for s in &eval.series {
                let col = Color32::from_rgb(s.color[0], s.color[1], s.color[2]);
                for &(xv, yv) in &s.points {
                    let pt = Pos2::new(to_x(xv), to_y(yv));
                    let dist = pt.distance(hover);
                    if dist < 24.0 && best.as_ref().is_none_or(|b| dist < b.0) {
                        best = Some((dist, pt, s.name.clone(), xv, yv, col));
                    }
                }
            }

            if let Some((_, pt, name, xv, yv, col)) = best {
                pp.line_segment(
                    [Pos2::new(pt.x, plot_rect.top()), Pos2::new(pt.x, plot_rect.bottom())],
                    Stroke::new(0.8, Color32::from_rgba_unmultiplied(120, 128, 140, 120)),
                );
                pp.line_segment(
                    [Pos2::new(plot_rect.left(), pt.y), Pos2::new(plot_rect.right(), pt.y)],
                    Stroke::new(0.8, Color32::from_rgba_unmultiplied(120, 128, 140, 120)),
                );
                pp.circle_filled(pt, 5.5, col);
                pp.circle_stroke(pt, 5.5, Stroke::new(1.8, Color32::WHITE));

                let tip = format!("{name}:  X = {:.4},  Y = {:.4}", xv, yv);
                let g = p.layout_no_wrap(tip.clone(), FontId::monospace(11.0), pal.text);
                let tip_pos = Pos2::new(
                    (pt.x + 10.0).min(plot_rect.right() - g.size().x - 14.0).max(plot_rect.left() + 4.0),
                    (pt.y - 24.0).max(plot_rect.top() + 4.0),
                );
                let tip_rect = Rect::from_min_size(tip_pos, Vec2::new(g.size().x + 12.0, 20.0));
                p.rect_filled(tip_rect, CornerRadius::same(4), pal.panel_bg);
                p.rect_stroke(tip_rect, CornerRadius::same(4), Stroke::new(1.0, col), egui::StrokeKind::Inside);
                p.text(
                    tip_rect.center(),
                    Align2::CENTER_CENTER,
                    tip,
                    FontId::monospace(11.0),
                    pal.text,
                );
            }
        }
    }
}

/// Full Charts Studio tab: chart list, interactive big canvas, configuration & SVG export.
pub fn show_charts_tab(
    ui: &mut Ui,
    pal: &SheetPalette,
    wb: &mut Workbook,
    active_chart: &mut usize,
    viewport: &mut ChartViewport,
    status_out: &mut Option<String>,
) {
    if wb.charts.is_empty() {
        ui.centered_and_justified(|ui| {
            ui.vertical_centered(|ui| {
                ui.add_space(60.0);
                ui.label(
                    egui::RichText::new("Henüz grafik oluşturulmadı.")
                        .size(16.0)
                        .color(pal.text_muted),
                );
                ui.add_space(8.0);
                ui.label(
                    egui::RichText::new(
                        "Hesap Tablosu sekmesinde veri aralığı seçip 'Seçimden Grafik' butonuna basın veya aşağıdan yeni grafik ekleyin.",
                    )
                    .color(pal.text_muted),
                );
                ui.add_space(12.0);
                if pill_button(ui, pal, "+ Yeni Boş Grafik Ekle", false, Some(pal.green)).clicked() {
                    let sname = wb.active().name.clone();
                    wb.charts.push(ChartSpec::from_columns(
                        "Yeni Grafik",
                        sname,
                        0,
                        &[1],
                        1,
                        12,
                    ));
                    *active_chart = 0;
                    viewport.reset();
                }
            });
        });
        return;
    }

    if *active_chart >= wb.charts.len() {
        *active_chart = wb.charts.len() - 1;
    }

    // Top bar: Chart selector tabs + actions
    ui.horizontal(|ui| {
        for i in 0..wb.charts.len() {
            let label = format!("📈 {}", wb.charts[i].title);
            if pill_button(ui, pal, &label, *active_chart == i, None).clicked() {
                *active_chart = i;
                viewport.reset();
            }
        }
        if pill_button(ui, pal, "+ Yeni Grafik", false, Some(pal.green)).clicked() {
            let sname = wb.active().name.clone();
            let idx = wb.charts.len() + 1;
            wb.charts.push(ChartSpec::from_columns(
                format!("Grafik {idx}"),
                sname,
                0,
                &[1],
                1,
                12,
            ));
            *active_chart = wb.charts.len() - 1;
            viewport.reset();
        }
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if wb.charts.len() > 1
                && pill_button(ui, pal, "🗑 Sil", false, Some(pal.red)).clicked()
            {
                wb.charts.remove(*active_chart);
                *active_chart = (*active_chart).min(wb.charts.len().saturating_sub(1));
                viewport.reset();
            }
            if pill_button(ui, pal, "💾 SVG Kaydet", false, Some(pal.blue)).clicked() {
                let spec = &wb.charts[*active_chart];
                if let Ok(eval) = evaluate_chart(wb, spec) {
                    let svg = render_chart_svg(&eval, spec, 900.0, 520.0);
                    let safe: String = spec
                        .title
                        .chars()
                        .map(|c| if c.is_alphanumeric() { c } else { '_' })
                        .collect();
                    let path = format!("chart_{safe}.svg");
                    match std::fs::write(&path, svg) {
                        Ok(_) => *status_out = Some(format!("Grafik SVG kaydedildi: {path}")),
                        Err(e) => *status_out = Some(format!("SVG yazılamadı: {e}")),
                    }
                }
            }
            if pill_button(ui, pal, "↺ Görünümü Sıfırla", false, None).clicked() {
                viewport.reset();
            }
        });
    });

    ui.separator();

    let total_w = ui.available_width();
    let total_h = ui.available_height().max(320.0);
    let side_w = 310.0_f32.min(total_w * 0.34);

    ui.horizontal_top(|ui| {
        // Left configuration panel
        egui::Frame::group(ui.style())
            .fill(pal.panel_bg)
            .stroke(Stroke::new(1.0, pal.border))
            .show(ui, |ui| {
                ui.set_width(side_w);
                ui.set_min_height(total_h - 12.0);
                egui::ScrollArea::vertical().show(ui, |ui| {
                    let sheet_names: Vec<String> = wb.sheets.iter().map(|s| s.name.clone()).collect();
                    let spec = &mut wb.charts[*active_chart];
                    ui.label(egui::RichText::new("Grafik Ayarları").strong().size(13.5));
                    ui.add_space(4.0);

                    ui.horizontal(|ui| {
                        ui.label("Başlık:");
                        ui.text_edit_singleline(&mut spec.title);
                    });

                    ui.horizontal(|ui| {
                        ui.label("Sayfa:");
                        egui::ComboBox::from_id_salt("chart_sheet_combo")
                            .selected_text(&spec.sheet_name)
                            .show_ui(ui, |ui| {
                                for sn in &sheet_names {
                                    ui.selectable_value(&mut spec.sheet_name, sn.clone(), sn);
                                }
                            });
                    });

                    ui.horizontal(|ui| {
                        ui.label("Grafik Tipi:");
                        egui::ComboBox::from_id_salt("chart_kind_combo")
                            .selected_text(spec.kind.label_tr())
                            .show_ui(ui, |ui| {
                                for &k in ChartKind::ALL {
                                    if ui
                                        .selectable_value(&mut spec.kind, k, k.label_tr())
                                        .clicked()
                                    {
                                        viewport.reset();
                                    }
                                }
                            });
                    });

                    if spec.kind == ChartKind::Histogram {
                        ui.horizontal(|ui| {
                            ui.label("Kutu (Bin) Sayısı:");
                            ui.add(egui::DragValue::new(&mut spec.histogram_bins).range(3..=50));
                        });
                    }

                    ui.horizontal(|ui| {
                        ui.label("X Aralığı:");
                        ui.add(
                            egui::TextEdit::singleline(&mut spec.x_range)
                                .hint_text("ör. A2:A13 (boş = indeks)"),
                        );
                    });
                    ui.horizontal(|ui| {
                        ui.label("X Etiketi:");
                        ui.text_edit_singleline(&mut spec.x_label);
                    });
                    ui.horizontal(|ui| {
                        ui.label("Y Etiketi:");
                        ui.text_edit_singleline(&mut spec.y_label);
                    });

                    ui.add_space(4.0);
                    ui.horizontal(|ui| {
                        ui.label("Eğilim (Fit):");
                        egui::ComboBox::from_id_salt("chart_trend_combo")
                            .selected_text(spec.trendline.label_tr())
                            .show_ui(ui, |ui| {
                                for &t in TrendlineKind::ALL {
                                    ui.selectable_value(&mut spec.trendline, t, t.label_tr());
                                }
                            });
                    });

                    ui.horizontal_wrapped(|ui| {
                        ui.checkbox(&mut spec.show_grid, "Izgara");
                        ui.checkbox(&mut spec.show_legend, "Lejant");
                        ui.checkbox(&mut spec.show_markers, "Noktalar");
                    });

                    ui.separator();
                    ui.horizontal(|ui| {
                        ui.label(egui::RichText::new("Y Serileri").strong());
                        if ui.small_button("+ Seri Ekle").clicked() {
                            let idx = spec.series.len();
                            spec.series.push(ChartSeriesSpec {
                                name: format!("Seri {}", idx + 1),
                                y_range: "B2:B13".into(),
                                color: CHART_PALETTE[idx % CHART_PALETTE.len()],
                                visible: true,
                            });
                        }
                    });

                    let mut remove_idx = None;
                    for (idx, ser) in spec.series.iter_mut().enumerate() {
                        egui::Frame::group(ui.style())
                            .fill(pal.grid_bg)
                            .show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    ui.checkbox(&mut ser.visible, "");
                                    let col = Color32::from_rgb(ser.color[0], ser.color[1], ser.color[2]);
                                    let (dot_r, _) = ui.allocate_exact_size(Vec2::splat(12.0), Sense::hover());
                                    ui.painter().circle_filled(dot_r.center(), 5.0, col);
                                    ui.add(egui::TextEdit::singleline(&mut ser.name).desired_width(130.0));
                                    if ui.small_button("✕").clicked() {
                                        remove_idx = Some(idx);
                                    }
                                });
                                ui.horizontal(|ui| {
                                    ui.label("Y Aralığı:");
                                    ui.add(egui::TextEdit::singleline(&mut ser.y_range).desired_width(140.0));
                                });
                            });
                    }
                    if let Some(rm) = remove_idx {
                        if spec.series.len() > 1 {
                            spec.series.remove(rm);
                        }
                    }
                });
            });

        // Right big interactive chart canvas
        ui.vertical(|ui| {
            let spec_clone = wb.charts[*active_chart].clone();
            draw_chart_canvas(ui, pal, wb, &spec_clone, viewport, total_h - 14.0);
        });
    });
}

fn padded_bounds(eval: &EvaluatedChart, spec: &ChartSpec) -> (f64, f64, f64, f64) {
    let dx = (eval.x_max - eval.x_min).max(1e-9);
    let dy = (eval.y_max - eval.y_min).max(1e-9);
    let x_pad = dx * 0.06;
    let y_pad = dy * 0.10;
    let y0 = if spec.kind == ChartKind::Bar || spec.kind == ChartKind::Histogram {
        eval.y_min.min(0.0)
    } else {
        eval.y_min - y_pad
    };
    (eval.x_min - x_pad, eval.x_max + x_pad, y0, eval.y_max + y_pad)
}

fn nice_step(raw: f64) -> f64 {
    if !raw.is_finite() || raw <= 0.0 {
        return 1.0;
    }
    let exp = raw.log10().floor();
    let base = 10f64.powf(exp);
    let frac = raw / base;
    let nice = if frac < 1.5 {
        1.0
    } else if frac < 3.5 {
        2.0
    } else if frac < 7.5 {
        5.0
    } else {
        10.0
    };
    (nice * base).max(1e-9)
}

fn format_tick(v: f64) -> String {
    let c = if v.abs() < 1e-12 { 0.0 } else { v };
    if c != 0.0 && (c.abs() >= 1e5 || c.abs() < 1e-3) {
        format!("{c:.1e}")
    } else if (c - c.round()).abs() < 1e-6 {
        format!("{}", c.round() as i64)
    } else {
        format!("{c:.2}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string()
    }
}

fn truncate_label(s: &str, max_chars: usize) -> String {
    let chars: Vec<char> = s.chars().collect();
    if chars.len() <= max_chars {
        s.to_string()
    } else {
        let mut out: String = chars[..max_chars.saturating_sub(1)].iter().collect();
        out.push('…');
        out
    }
}
