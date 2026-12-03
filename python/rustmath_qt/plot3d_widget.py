"""Interactive WebView-free PyQt6 3D Mathematical Plot Widget powered by RustMath 3D samplers.

Supports all 5 3D mathematical plot types out of the box with zero WebView / OpenGL setup:
1. Explicit 3D surfaces `z = f(x, y)` (shaded with Phong lighting + scientific Viridis-like colormap + optional contour overlay)
2. Parametric 3D surfaces `(x(u, v), y(u, v), z(u, v))`
3. Implicit 3D isosurfaces `F(x, y, z) = 0` (Surface Nets meshes)
4. 3D parametric space curves `(x(t), y(t), z(t))`
5. 3D vector fields `(Fx, Fy, Fz)` + RK4 streamlines

Controls:
- Left-drag: smooth 3D orbit (azimuth & elevation)
- Mouse wheel: zoom in/out
- Double-click: reset default isometric camera

Datenburg can replace this software viewport with Rust **CarbonPlot 3D** via
`RustMathPaperSheet.set_plot3d_widget_factory(...)` while reusing the exact same Rust samplers.
"""

from __future__ import annotations

import math
from typing import Any

try:
    from PyQt6.QtCore import QPointF, QRectF, Qt
    from PyQt6.QtGui import QColor, QFont, QMouseEvent, QPainter, QPainterPath, QPen, QPolygonF, QWheelEvent
    from PyQt6.QtWidgets import QSizePolicy, QWidget
except ImportError:
    from PySide6.QtCore import QPointF, QRectF, Qt
    from PySide6.QtGui import QColor, QFont, QMouseEvent, QPainter, QPainterPath, QPen, QPolygonF, QWheelEvent
    from PySide6.QtWidgets import QSizePolicy, QWidget


def _viridis_like(t: float) -> tuple[float, float, float]:
    """Smooth scientific elevation colormap (deep indigo -> teal -> emerald -> warm gold)."""
    u = max(0.0, min(1.0, float(t)))
    stops = (
        (0.00, (59.0, 28.0, 122.0)),
        (0.28, (33.0, 102.0, 172.0)),
        (0.55, (28.0, 169.0, 148.0)),
        (0.80, (148.0, 206.0, 88.0)),
        (1.00, (249.0, 212.0, 52.0)),
    )
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if u <= t1:
            f = (u - t0) / max(1e-6, t1 - t0)
            return (
                c0[0] + (c1[0] - c0[0]) * f,
                c0[1] + (c1[1] - c0[1]) * f,
                c0[2] + (c1[2] - c0[2]) * f,
            )
    return stops[-1][1]


class NativeRustPlot3DWidget(QWidget):
    """Interactive mouse-orbit 3D viewport rendering Rust `Mesh3DData`, `Curve3DData`, and `VectorField3DData`."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._mesh: dict[str, Any] | None = None
        self._curve: dict[str, Any] | None = None
        self._vector_field: dict[str, Any] | None = None
        self._streamlines: list[dict[str, Any]] = []
        self._error: str = ""
        self._wireframe: bool = False
        self._azimuth: float = -0.68  # radians
        self._elevation: float = 0.52  # radians
        self._zoom: float = 1.0
        self._drag_pos: QPointF | None = None

        self.setMinimumHeight(260)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setCursor(Qt.CursorShape.OpenHandCursor)

    def set_wireframe(self, enabled: bool) -> None:
        self._wireframe = bool(enabled)
        self.update()

    def set_camera(self, azimuth: float, elevation: float, zoom: float = 1.0) -> None:
        self._azimuth = float(azimuth)
        self._elevation = max(-1.45, min(1.45, float(elevation)))
        self._zoom = max(0.35, min(3.5, float(zoom)))
        self.update()

    def set_mesh_data(self, mesh: dict[str, Any] | None, *, error: str = "") -> None:
        self._mesh = mesh
        self._curve = None
        self._vector_field = None
        self._streamlines = []
        self._error = str(error or "")
        self.update()

    def set_curve3d_data(self, curve: dict[str, Any] | None, *, error: str = "") -> None:
        self._mesh = None
        self._curve = curve
        self._vector_field = None
        self._streamlines = []
        self._error = str(error or "")
        self.update()

    def set_vector_field_data(
        self,
        field: dict[str, Any] | None,
        *,
        streamlines: list[dict[str, Any]] | None = None,
        error: str = "",
    ) -> None:
        self._mesh = None
        self._curve = None
        self._vector_field = field
        self._streamlines = list(streamlines or [])
        self._error = str(error or "")
        self.update()

    def mousePressEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            self._drag_pos = event.position()
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
            event.accept()
            return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        if self._drag_pos is not None and (event.buttons() & Qt.MouseButton.LeftButton):
            delta = event.position() - self._drag_pos
            self._drag_pos = event.position()
            self._azimuth += float(delta.x()) * 0.011
            self._elevation = max(-1.45, min(1.45, self._elevation + float(delta.y()) * 0.011))
            self.update()
            event.accept()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        self._drag_pos = None
        self.setCursor(Qt.CursorShape.OpenHandCursor)
        super().mouseReleaseEvent(event)

    def mouseDoubleClickEvent(self, _event) -> None:  # noqa: N802
        self.set_camera(-0.68, 0.52, 1.0)

    def wheelEvent(self, event: QWheelEvent) -> None:  # noqa: N802
        dy = event.angleDelta().y()
        if dy:
            factor = 1.12 if dy > 0 else (1.0 / 1.12)
            self._zoom = max(0.35, min(3.5, self._zoom * factor))
            self.update()
            event.accept()
            return
        super().wheelEvent(event)

    def _compute_bounds(self) -> tuple[list[float], list[float]]:
        if self._mesh is not None:
            return list(self._mesh.get("bounds_min", [-1, -1, -1])), list(
                self._mesh.get("bounds_max", [1, 1, 1])
            )
        if self._curve is not None:
            return list(self._curve.get("bounds_min", [-1, -1, -1])), list(
                self._curve.get("bounds_max", [1, 1, 1])
            )
        if self._vector_field is not None:
            arrows = self._vector_field.get("arrows") or []
            if arrows:
                xs = [a["origin"][0] for a in arrows]
                ys = [a["origin"][1] for a in arrows]
                zs = [a["origin"][2] for a in arrows]
                return [min(xs), min(ys), min(zs)], [max(xs), max(ys), max(zs)]
        return [-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        outer = QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0)
        p.setBrush(QColor(250, 249, 246))
        p.setPen(QPen(QColor(208, 203, 195), 1.0))
        p.drawRoundedRect(outer, 5.0, 5.0)

        if self._error:
            p.setPen(QColor(185, 28, 28))
            p.setFont(QFont("Segoe UI", 10))
            p.drawText(outer.adjusted(14, 14, -14, -14), Qt.AlignmentFlag.AlignCenter, self._error)
            return

        if self._mesh is None and self._curve is None and self._vector_field is None:
            p.setPen(QColor(120, 113, 108))
            p.setFont(QFont("Segoe UI", 10))
            p.drawText(outer, Qt.AlignmentFlag.AlignCenter, "3B denklem girin (örn: sin(x)*cos(y))")
            return

        bmin, bmax = self._compute_bounds()
        center = [(bmin[i] + bmax[i]) * 0.5 for i in range(3)]
        spans = [max(1e-6, bmax[i] - bmin[i]) for i in range(3)]
        xy_half = max(spans[0], spans[1]) * 0.5
        # For explicit `z = f(x, y)` surfaces with shallow Z range (e.g. sinc), auto-aspect Z so relief pops cleanly
        if self._mesh is not None and self._mesh.get("grid_dims") is not None and spans[2] < xy_half * 0.9:
            half_x, half_y, half_z = xy_half, xy_half, max(spans[2] * 0.5 / 0.65, 1e-6)
        else:
            iso = max(spans) * 0.5
            half_x = half_y = half_z = iso

        ca, sa = math.cos(self._azimuth), math.sin(self._azimuth)
        ce, se = math.cos(self._elevation), math.sin(self._elevation)
        cx_px = outer.center().x()
        cy_px = outer.center().y() + 6.0
        scale = min(outer.width(), outer.height()) * 0.34 * self._zoom
        cam_dist = 4.2

        def project(pt: list[float] | tuple[float, float, float]) -> tuple[float, float, float]:
            nx = (pt[0] - center[0]) / half_x
            ny = (pt[1] - center[1]) / half_y
            nz = (pt[2] - center[2]) / half_z
            # Rotate around Z (azimuth), then tilt around X (elevation)
            rx = nx * ca - ny * sa
            ry = nx * sa + ny * ca
            rz = nz
            yr = ry * ce - rz * se
            zr = ry * se + rz * ce
            persp = cam_dist / max(0.8, cam_dist - yr)
            return (cx_px + rx * scale * persp, cy_px - zr * scale * persp, yr)

        # Draw subtle 3D bounding wireframe & X/Y/Z axes
        self._draw_axes_box(p, bmin, bmax, project)

        if self._mesh is not None:
            self._draw_mesh(p, self._mesh, project)
        elif self._curve is not None:
            self._draw_curve3d(p, self._curve, project)
        elif self._vector_field is not None:
            self._draw_vector_field(p, self._vector_field, self._streamlines, project)

        # Subtle HUD hint
        p.setFont(QFont("Segoe UI", 8))
        p.setPen(QColor(120, 113, 108))
        p.drawText(
            QRectF(outer.left() + 8, outer.bottom() - 18, outer.width() - 16, 15),
            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
            "Sürükle: Döndür • Tekerlek: Yakınlaştır • Çift tık: Sıfırla",
        )

    def _draw_axes_box(self, p: QPainter, bmin: list[float], bmax: list[float], project) -> None:
        corners = [
            [bmin[0], bmin[1], bmin[2]],
            [bmax[0], bmin[1], bmin[2]],
            [bmax[0], bmax[1], bmin[2]],
            [bmin[0], bmax[1], bmin[2]],
            [bmin[0], bmin[1], bmax[2]],
            [bmax[0], bmin[1], bmax[2]],
            [bmax[0], bmax[1], bmax[2]],
            [bmin[0], bmax[1], bmax[2]],
        ]
        proj = [project(c) for c in corners]
        p.setPen(QPen(QColor(214, 211, 209), 0.9, Qt.PenStyle.DotLine))
        for a, b in (
            (0, 1), (1, 2), (2, 3), (3, 0),
            (4, 5), (5, 6), (6, 7), (7, 4),
            (0, 4), (1, 5), (2, 6), (3, 7),
        ):
            p.drawLine(QPointF(proj[a][0], proj[a][1]), QPointF(proj[b][0], proj[b][1]))

        # Highlight primary X, Y, Z edges
        p.setFont(QFont("Segoe UI", 8, QFont.Weight.DemiBold))
        for idx_end, col, lbl in (
            (1, QColor(220, 38, 38), "X"),
            (3, QColor(22, 163, 74), "Y"),
            (4, QColor(37, 99, 235), "Z"),
        ):
            p.setPen(QPen(col, 1.5))
            p.drawLine(QPointF(proj[0][0], proj[0][1]), QPointF(proj[idx_end][0], proj[idx_end][1]))
            p.drawText(QPointF(proj[idx_end][0] + 4.0, proj[idx_end][1] + 3.0), lbl)

    def _draw_mesh(self, p: QPainter, mesh: dict[str, Any], project) -> None:
        verts = mesh.get("vertices") or []
        norms = mesh.get("normals") or []
        indices = mesh.get("indices") or []
        if not verts or not indices:
            return

        s_min = float(mesh.get("scalar_min", -1.0))
        s_max = float(mesh.get("scalar_max", 1.0))
        s_span = max(1e-6, s_max - s_min)

        proj = [project(v) if math.isfinite(v[2]) else (0.0, 0.0, -1e9) for v in verts]
        # Fixed key light direction in world space (normalized)
        light = (0.45, -0.55, 0.70)

        tris = []
        for i in range(0, len(indices) - 2, 3):
            ia, ib, ic = int(indices[i]), int(indices[i + 1]), int(indices[i + 2])
            pa, pb, pc = proj[ia], proj[ib], proj[ic]
            depth = (pa[2] + pb[2] + pc[2]) / 3.0
            z_avg = (verts[ia][2] + verts[ib][2] + verts[ic][2]) / 3.0
            if norms and ia < len(norms) and ib < len(norms) and ic < len(norms):
                nx = (norms[ia][0] + norms[ib][0] + norms[ic][0]) / 3.0
                ny = (norms[ia][1] + norms[ib][1] + norms[ic][1]) / 3.0
                nz = (norms[ia][2] + norms[ib][2] + norms[ic][2]) / 3.0
                ndotl = abs(nx * light[0] + ny * light[1] + nz * light[2])
            else:
                ndotl = 0.7
            shade = 0.42 + 0.58 * min(1.0, ndotl)
            tris.append((depth, pa, pb, pc, (z_avg - s_min) / s_span, shade))

        # Back-to-front Painter's algorithm
        tris.sort(key=lambda item: item[0])

        wire_pen = QPen(QColor(41, 37, 36, 52), 0.55)
        for _depth, pa, pb, pc, t_col, shade in tris:
            poly = QPolygonF([QPointF(pa[0], pa[1]), QPointF(pb[0], pb[1]), QPointF(pc[0], pc[1])])
            if self._wireframe:
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.setPen(QPen(QColor(37, 99, 235, 190), 0.9))
                p.drawPolygon(poly)
            else:
                r, g, b = _viridis_like(t_col)
                col = QColor(
                    max(0, min(255, int(r * shade))),
                    max(0, min(255, int(g * shade))),
                    max(0, min(255, int(b * shade))),
                    236,
                )
                p.setBrush(col)
                p.setPen(wire_pen)
                p.drawPolygon(poly)

    def _draw_curve3d(self, p: QPainter, curve: dict[str, Any], project) -> None:
        segments = curve.get("segments") or []
        pen = QPen(QColor(37, 99, 235), 2.2)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        for seg in segments:
            if len(seg) < 2:
                continue
            p0 = project(seg[0])
            path = QPainterPath(QPointF(p0[0], p0[1]))
            for pt in seg[1:]:
                pp = project(pt)
                path.lineTo(pp[0], pp[1])
            p.drawPath(path)

    def _draw_vector_field(
        self,
        p: QPainter,
        field: dict[str, Any],
        streamlines: list[dict[str, Any]],
        project,
    ) -> None:
        arrows = field.get("arrows") or []
        mag_max = max(1e-6, float(field.get("mag_max", 1.0)))
        for a in arrows:
            orig = a["origin"]
            vec = a["vector"]
            mag = float(a.get("magnitude", 0.0))
            if mag < 1e-9:
                continue
            s = 0.42 * (mag / mag_max) / mag
            tip = [orig[0] + vec[0] * s, orig[1] + vec[1] * s, orig[2] + vec[2] * s]
            p0 = project(orig)
            p1 = project(tip)
            r, g, b = _viridis_like(mag / mag_max)
            p.setPen(QPen(QColor(int(r), int(g), int(b), 210), 1.4))
            p.drawLine(QPointF(p0[0], p0[1]), QPointF(p1[0], p1[1]))

        # Optional RK4 streamlines overlaid in crisp amber-red
        if streamlines:
            p.setPen(QPen(QColor(180, 83, 9), 2.0))
            for st in streamlines:
                pts = st.get("points") or []
                if len(pts) < 2:
                    continue
                p0 = project(pts[0])
                path = QPainterPath(QPointF(p0[0], p0[1]))
                for pt in pts[1:]:
                    pp = project(pt)
                    path.lineTo(pp[0], pp[1])
                p.drawPath(path)
