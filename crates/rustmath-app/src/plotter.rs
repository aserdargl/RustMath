use std::collections::HashMap;

use egui::{Align2, Color32, CornerRadius, FontId, Pos2, Rect, Sense, Stroke, Ui, Vec2};
use rustmath_core::{differentiate, eval, find_roots, Expr};

/// Interactive 2D function plotter (Desmos-style pan/zoom/crosshair + derivative overlay).
pub struct GraphPlotter {
    pub x_min: f64,
    pub x_max: f64,
    pub y_min: f64,
    pub y_max: f64,
    pub show_derivative: bool,
    pub show_roots: bool,
}

impl Default for GraphPlotter {
    fn default() -> Self {
        Self {
            x_min: -8.0,
            x_max: 8.0,
            y_min: -5.0,
            y_max: 5.0,
            show_derivative: true,
            show_roots: true,
        }
    }
}

impl GraphPlotter {
    pub fn reset_view(&mut self) {
        self.x_min = -8.0;
        self.x_max = 8.0;
        self.y_min = -5.0;
        self.y_max = 5.0;
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        expr: Option<&Expr>,
        vars: &HashMap<String, f64>,
        dark_mode: bool,
    ) {
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.show_derivative, "f'(x) Türev");
            ui.checkbox(&mut self.show_roots, "Kökler");
            if ui.button("Görünümü Sıfırla").clicked() {
                self.reset_view();
            }
        });

        let avail = Vec2::new(ui.available_width().max(240.0), 260.0);
        let (rect, response) = ui.allocate_exact_size(avail, Sense::click_and_drag());

        // Pan on drag
        if response.dragged() {
            let delta = response.drag_delta();
            let dx = -(delta.x as f64) / (rect.width() as f64) * (self.x_max - self.x_min);
            let dy = (delta.y as f64) / (rect.height() as f64) * (self.y_max - self.y_min);
            self.x_min += dx;
            self.x_max += dx;
            self.y_min += dy;
            self.y_max += dy;
        }

        // Scroll zoom around cursor
        if response.hovered() {
            let scroll = ui.input(|i| i.raw_scroll_delta.y);
            if scroll.abs() > 0.1 {
                let factor = if scroll > 0.0 { 0.88 } else { 1.14 };
                let cx = (self.x_min + self.x_max) * 0.5;
                let cy = (self.y_min + self.y_max) * 0.5;
                let hw = (self.x_max - self.x_min) * 0.5 * factor;
                let hh = (self.y_max - self.y_min) * 0.5 * factor;
                if hw > 1e-4 && hw < 1e5 {
                    self.x_min = cx - hw;
                    self.x_max = cx + hw;
                    self.y_min = cy - hh;
                    self.y_max = cy + hh;
                }
            }
        }

        let painter = ui.painter_at(rect);
        let bg = if dark_mode {
            Color32::from_rgb(18, 21, 28)
        } else {
            Color32::from_rgb(248, 250, 253)
        };
        let grid_col = if dark_mode {
            Color32::from_rgb(38, 44, 58)
        } else {
            Color32::from_rgb(225, 230, 238)
        };
        let axis_col = if dark_mode {
            Color32::from_rgb(120, 130, 152)
        } else {
            Color32::from_rgb(90, 100, 118)
        };
        let label_col = if dark_mode {
            Color32::from_rgb(155, 165, 185)
        } else {
            Color32::from_rgb(75, 85, 102)
        };

        painter.rect(
            rect,
            CornerRadius::same(8),
            bg,
            Stroke::new(1.0, grid_col),
            egui::StrokeKind::Inside,
        );

        let to_screen = |x: f64, y: f64| -> Pos2 {
            let tx = ((x - self.x_min) / (self.x_max - self.x_min)) as f32;
            let ty = 1.0 - ((y - self.y_min) / (self.y_max - self.y_min)) as f32;
            Pos2::new(rect.left() + tx * rect.width(), rect.top() + ty * rect.height())
        };

        // Adaptive grid spacing
        let step_x = nice_step((self.x_max - self.x_min) / 8.0);
        let step_y = nice_step((self.y_max - self.y_min) / 6.0);

        let mut gx = (self.x_min / step_x).floor() * step_x;
        while gx <= self.x_max {
            let p0 = to_screen(gx, self.y_min);
            let p1 = to_screen(gx, self.y_max);
            painter.line_segment([p0, p1], Stroke::new(1.0, grid_col));
            if gx.abs() > step_x * 0.25 {
                let label_y = to_screen(gx, 0.0).y.clamp(rect.top() + 14.0, rect.bottom() - 12.0);
                painter.text(
                    Pos2::new(p0.x, label_y + 10.0),
                    Align2::CENTER_TOP,
                    format_tick(gx),
                    FontId::monospace(10.0),
                    label_col,
                );
            }
            gx += step_x;
        }

        let mut gy = (self.y_min / step_y).floor() * step_y;
        while gy <= self.y_max {
            let p0 = to_screen(self.x_min, gy);
            let p1 = to_screen(self.x_max, gy);
            painter.line_segment([p0, p1], Stroke::new(1.0, grid_col));
            if gy.abs() > step_y * 0.25 {
                let label_x = to_screen(0.0, gy).x.clamp(rect.left() + 6.0, rect.right() - 28.0);
                painter.text(
                    Pos2::new(label_x + 4.0, p0.y),
                    Align2::LEFT_CENTER,
                    format_tick(gy),
                    FontId::monospace(10.0),
                    label_col,
                );
            }
            gy += step_y;
        }

        // Axes (x=0, y=0)
        if self.x_min <= 0.0 && self.x_max >= 0.0 {
            painter.line_segment(
                [to_screen(0.0, self.y_min), to_screen(0.0, self.y_max)],
                Stroke::new(1.5, axis_col),
            );
        }
        if self.y_min <= 0.0 && self.y_max >= 0.0 {
            painter.line_segment(
                [to_screen(self.x_min, 0.0), to_screen(self.x_max, 0.0)],
                Stroke::new(1.5, axis_col),
            );
        }

        // Extract plottable function f(x)
        let target_expr = expr.map(|e| match e {
            Expr::Equation(_, rhs) => rhs.as_ref(),
            other => other,
        });

        let Some(f_expr) = target_expr else {
            painter.text(
                rect.center(),
                Align2::CENTER_CENTER,
                "Grafik çizmek için x içeren bir ifade yazın",
                FontId::proportional(13.0),
                label_col,
            );
            return;
        };

        // Plot derivative f'(x) first (underneath)
        if self.show_derivative {
            if let Ok(df_expr) = differentiate(f_expr, "x") {
                plot_curve(
                    &painter,
                    rect,
                    &df_expr,
                    vars,
                    self.x_min,
                    self.x_max,
                    &to_screen,
                    Color32::from_rgb(245, 158, 11),
                    1.6,
                );
            }
        }

        // Plot primary curve f(x)
        plot_curve(
            &painter,
            rect,
            f_expr,
            vars,
            self.x_min,
            self.x_max,
            &to_screen,
            Color32::from_rgb(56, 152, 255),
            2.4,
        );

        // Plot root markers
        if self.show_roots {
            let roots = find_roots(f_expr, "x", vars);
            for r in roots {
                if r >= self.x_min && r <= self.x_max {
                    let pt = to_screen(r, 0.0);
                    painter.circle_filled(pt, 4.2, Color32::from_rgb(239, 68, 68));
                    painter.circle_stroke(pt, 4.2, Stroke::new(1.2, Color32::WHITE));
                }
            }
        }

        // Hover crosshair & live (x, f(x)) coordinate badge
        if let Some(hover) = response.hover_pos() {
            if rect.contains(hover) {
                let x_val = self.x_min
                    + ((hover.x - rect.left()) as f64 / rect.width() as f64)
                        * (self.x_max - self.x_min);
                let mut local = vars.clone();
                local.insert("x".into(), x_val);
                if let Ok(y_val) = eval(f_expr, &local) {
                    if y_val.is_finite() {
                        let pt = to_screen(x_val, y_val);
                        if rect.contains(pt) {
                            painter.line_segment(
                                [Pos2::new(pt.x, rect.top()), Pos2::new(pt.x, rect.bottom())],
                                Stroke::new(0.8, Color32::from_rgba_unmultiplied(150, 160, 180, 110)),
                            );
                            painter.circle_filled(pt, 4.5, Color32::from_rgb(56, 152, 255));
                            painter.circle_stroke(pt, 4.5, Stroke::new(1.5, Color32::WHITE));
                        }
                        let badge = format!("x = {:.3},  f(x) = {:.4}", x_val, y_val);
                        painter.text(
                            Pos2::new(rect.left() + 8.0, rect.top() + 8.0),
                            Align2::LEFT_TOP,
                            badge,
                            FontId::monospace(11.5),
                            Color32::from_rgb(56, 152, 255),
                        );
                    }
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn plot_curve(
    painter: &egui::Painter,
    rect: Rect,
    expr: &Expr,
    vars: &HashMap<String, f64>,
    x_min: f64,
    x_max: f64,
    to_screen: &impl Fn(f64, f64) -> Pos2,
    color: Color32,
    width: f32,
) {
    let samples = 480usize;
    let mut local = vars.clone();
    let mut segment: Vec<Pos2> = Vec::new();
    let mut prev_y: Option<f64> = None;
    let mut prev_dy: Option<f64> = None;

    for i in 0..=samples {
        let t = i as f64 / samples as f64;
        let x = x_min + t * (x_max - x_min);
        local.insert("x".into(), x);
        match eval(expr, &local) {
            Ok(y) if y.is_finite() && y.abs() < 1e6 => {
                let dy = prev_y.map(|py| y - py);
                // Break polyline on vertical asymptotes OR step/piecewise jump discontinuities
                // (e.g. Heaviside 0 -> 1 step) without drawing an artificial vertical connector!
                let is_asymptote = dy.is_some_and(|d| d.abs() > 50.0);
                let is_step_jump = match (dy, prev_dy) {
                    (Some(d), Some(pd)) => d.abs() > 0.35 && d.abs() > pd.abs().max(0.02) * 12.0,
                    _ => false,
                };
                if (is_asymptote || is_step_jump) && segment.len() >= 2 {
                    painter.add(egui::Shape::line(
                        std::mem::take(&mut segment),
                        Stroke::new(width, color),
                    ));
                    prev_dy = None;
                } else {
                    prev_dy = dy;
                }
                let pt = to_screen(x, y);
                if pt.y >= rect.top() - 200.0 && pt.y <= rect.bottom() + 200.0 {
                    segment.push(pt);
                } else if segment.len() >= 2 {
                    painter.add(egui::Shape::line(
                        std::mem::take(&mut segment),
                        Stroke::new(width, color),
                    ));
                }
                prev_y = Some(y);
            }
            _ => {
                if segment.len() >= 2 {
                    painter.add(egui::Shape::line(
                        std::mem::take(&mut segment),
                        Stroke::new(width, color),
                    ));
                }
                prev_y = None;
                prev_dy = None;
            }
        }
    }
    if segment.len() >= 2 {
        painter.add(egui::Shape::line(segment, Stroke::new(width, color)));
    }
}

fn nice_step(raw: f64) -> f64 {
    let exp = raw.abs().log10().floor();
    let base = 10_f64.powf(exp);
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
    (nice * base).max(1e-6)
}

fn format_tick(v: f64) -> String {
    if (v - v.round()).abs() < 1e-6 {
        format!("{}", v.round() as i64)
    } else {
        format!("{:.2}", v)
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string()
    }
}
