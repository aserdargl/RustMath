#include "rustmath_ffi.h"
#include "math_canvas.h"
#include "lean_editor.h"
#include "worksheet_controls.h"
#include "engineering_panel.h"

#include <QApplication>
#include <QClipboard>
#include <QCloseEvent>
#include <QComboBox>
#include <QDateTime>
#include <QDir>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QSaveFile>
#include <QFileInfo>
#include <QFrame>
#include <QGraphicsDropShadowEffect>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QImage>
#include <QInputDialog>
#include <QKeyEvent>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QLineEdit>
#include <QListView>
#include <QLockFile>
#include <QMainWindow>
#include <QMenu>
#include <QMessageBox>
#include <QToolTip>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QPixmap>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QScreen>
#include <QScrollArea>
#include <QSettings>
#include <QSlider>
#include <QSplitter>
#include <QStandardPaths>
#include <QStyledItemDelegate>
#include <QTabBar>
#include <QTimer>
#include <QVBoxLayout>
#include <QWidget>
#include <QWindow>
#include <QToolButton>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace {
using rustmath_ui::MathCanvasWidget;
using rustmath_ui::imageToPixmap;

constexpr int CTRL_H = 25;
constexpr int BTN_W = 65;
constexpr int ICON_W = 25;
constexpr int STEPPER_W = 90;
constexpr int DROPDOWN_W = 90;
constexpr int TILE_H = 48;

QString takeRustStr(char* p) {
    if (!p) return {};
    QString s = QString::fromUtf8(p);
    rm_free_str(p);
    return s;
}

QIcon makeUndoRedoIcon(bool isUndo, bool enabled, qreal dpr) {
    const int logicalSz = 16;
    const int px = std::max(16, qRound(logicalSz * dpr * 2.0));
    QImage img(px, px, QImage::Format_ARGB32_Premultiplied);
    img.fill(Qt::transparent);

    QPainter p(&img);
    p.setRenderHint(QPainter::Antialiasing, true);
    qreal s = px / 16.0;
    p.scale(s, s);

    QColor col = enabled ? QColor(30, 41, 59) : QColor(154, 165, 180);
    p.setPen(QPen(col, 1.65, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
    p.setBrush(Qt::NoBrush);

    if (!isUndo) {
        p.translate(16.0, 0.0);
        p.scale(-1.0, 1.0);
    }

    // Crisp curved U-turn arrow matching Datenburg toolbar Undo/Redo icon
    QPainterPath path;
    path.moveTo(4.0, 6.2);
    path.lineTo(9.4, 6.2);
    path.arcTo(QRectF(6.2, 6.2, 6.6, 6.6), 90.0, -180.0);
    path.lineTo(6.2, 12.8);
    p.drawPath(path);

    // Crisp arrowhead at (4.0, 6.2)
    QPainterPath head;
    head.moveTo(6.8, 3.6);
    head.lineTo(3.8, 6.2);
    head.lineTo(6.8, 8.8);
    p.drawPath(head);

    p.end();
    QPixmap pm = QPixmap::fromImage(img);
    pm.setDevicePixelRatio(dpr * 2.0);
    return QIcon(pm);
}

class SectionToggle final : public QPushButton {
public:
    explicit SectionToggle(QString title) {
        setObjectName("SectionToggle");
        setProperty("skipCustomButtonStyle", true);
        setAccessibleName(title);
        setText(title.replace("&", "&&"));
        setCheckable(true);
        setAutoDefault(false);
        setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
        setFixedHeight(26);
        setCursor(Qt::PointingHandCursor);
    }

protected:
    void paintEvent(QPaintEvent* event) override {
        QPushButton::paintEvent(event);
        QPainter painter(this);
        painter.setRenderHint(QPainter::Antialiasing);
        painter.translate(width() - 14.0, height() / 2.0);
        if (isChecked()) painter.rotate(90);
        painter.setPen(QPen(QColor(isChecked() ? "#2E66B8" : "#526378"), 1.4,
                            Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
        QPainterPath chevron;
        chevron.moveTo(-2, -4);
        chevron.lineTo(2, 0);
        chevron.lineTo(-2, 4);
        painter.drawPath(chevron);
    }
};

struct ToolDef {
    const char* preview;
    const char* tip;
    const char* keywords;
    float font_px;
    int32_t kind; // 6=Editor nodes, 1=Command, 2=Sup, 3=Sub, 4=Delim, 5=Matrix
    const char* arg;
    int32_t p1;
    int32_t p2;
};

#include "rustmath_tools.inc"

const std::vector<ToolDef>& categoryTools(int cat) {
    switch (cat) {
        case 0: return kCalculusTools;
        case 1: return kAlgebraTools;
        case 2: return kFunctionTools;
        case 3: return kMatrixTools;
        default: return kSymbolTools;
    }
}

// ============================================================================
// Native Qt Widgets WYSIWYG Math Canvas (renders 2x HiDPI OpenType MATH QImage)
// ============================================================================


// ============================================================================
// Native Qt 2D Graph Widget (QPainter anti-aliased curve directly on paper)
// ============================================================================
class GraphWidget : public QWidget {
public:
    RustMathEngine* engine;
    bool darkMode = false;

    explicit GraphWidget(RustMathEngine* eng, QSettings* prefs, QWidget* parent = nullptr)
        : QWidget(parent), engine(eng) {
        setObjectName("RustMathPlot");
        setMinimumHeight(240);
        grid_.pitch=60;
        grid_.load(prefs,"rustMath/plotGrid");
        setContextMenuPolicy(Qt::ActionsContextMenu);
        auto* previous=addAction("Önceki eğrileri göster");
        previous->setCheckable(true);
        previous->setChecked(true);
        connect(previous,&QAction::toggled,this,[this](bool on){includePrev_=on; update();});
        auto* options=new QWidgetAction(this);
        options->setDefaultWidget(worksheet_controls::gridControls(&grid_,prefs,"rustMath/plotGrid",[this]{update();},true,false));
        addAction(options);
        setMouseTracking(true);
        setCursor(Qt::CrossCursor);
        setToolTip("Sürükle: kaydır | Tekerlek: yakınlaştır | Çift tık: sıfırla");
    }

    void resetView() {
        xMin_ = -8.0;
        xMax_ = 8.0;
        yMin_ = -5.0;
        yMax_ = 5.0;
        update();
    }

protected:
    void paintEvent(QPaintEvent*) override {
        QPainter p(this);
        p.setRenderHint(QPainter::Antialiasing, true);
        QRect r = rect().adjusted(1, 1, -1, -1);
        p.fillRect(r, darkMode ? QColor(24, 28, 36) : QColor(250, 251, 253));
        p.setPen(QPen(darkMode ? QColor(56, 64, 78) : QColor(213, 220, 230), 1.0));
        p.drawRoundedRect(r, 4, 4);

        auto toScreen = [&](double x, double y) -> QPointF {
            double sx = r.left() + (x - xMin_) / (xMax_ - xMin_) * r.width();
            double sy = r.bottom() - (y - yMin_) / (yMax_ - yMin_) * r.height();
            return {sx, sy};
        };

        auto niceStep = [this](double span,int pixels) {
            double raw = span * grid_.pitch / qMax(1,pixels);
            double mag = std::pow(10.0, std::floor(std::log10(std::max(1e-9, raw))));
            double norm = raw / mag;
            if (norm < 1.5) return mag;
            if (norm < 3.5) return 2.0 * mag;
            if (norm < 7.5) return 5.0 * mag;
            return 10.0 * mag;
        };

        const double stepX = niceStep(xMax_ - xMin_,r.width());
        const double stepY = niceStep(yMax_ - yMin_,r.height());

        // Grid
        p.setPen(QPen(grid_.ink(), 1.0));
        for (double gx = std::ceil(xMin_ / stepX) * stepX; gx <= xMax_; gx += stepX) {
            auto pt = toScreen(gx, 0);
            p.drawLine(QPointF(pt.x(), r.top()), QPointF(pt.x(), r.bottom()));
        }
        for (double gy = std::ceil(yMin_ / stepY) * stepY; gy <= yMax_; gy += stepY) {
            auto pt = toScreen(0, gy);
            p.drawLine(QPointF(r.left(), pt.y()), QPointF(r.right(), pt.y()));
        }

        // Axes
        p.setPen(QPen(darkMode ? QColor(148, 163, 184) : QColor(100, 116, 139), 1.2));
        auto origin = toScreen(0, 0);
        if (origin.y() >= r.top() && origin.y() <= r.bottom()) {
            p.drawLine(QPointF(r.left(), origin.y()), QPointF(r.right(), origin.y()));
        }
        if (origin.x() >= r.left() && origin.x() <= r.right()) {
            p.drawLine(QPointF(origin.x(), r.top()), QPointF(origin.x(), r.bottom()));
        }

        // Curves (multi-curve via `;` or preceding worksheet functions)
        static const QColor kCurveColors[] = {
            QColor(37, 99, 235), QColor(220, 38, 38), QColor(22, 163, 74),
            QColor(147, 51, 234), QColor(217, 119, 6), QColor(14, 116, 144)
        };
        const auto plotJson = takeRustStr(rm_plot_multi_segments(engine, xMin_, xMax_, includePrev_ ? 1 : 0)).toUtf8();
        const auto allSeries = QJsonDocument::fromJson(plotJson).array();
        p.save();
        p.setClipRect(r);
        QStringList legendLabels;
        QList<QColor> legendColors;
        for (int si = 0; si < allSeries.size(); ++si) {
            const auto sObj = allSeries.at(si).toObject();
            const QColor col = kCurveColors[si % 6];
            QPainterPath path;
            for (const auto& segment : sObj.value("segments").toArray()) {
                bool start = true;
                for (const auto& point : segment.toArray()) {
                    const auto xy = point.toArray();
                    if (xy.size() != 2) continue;
                    const double y = xy.at(1).toDouble();
                    const auto pos = toScreen(xy.at(0).toDouble(), std::clamp(y, yMin_ - 20., yMax_ + 20.));
                    if (start) path.moveTo(pos);
                    else path.lineTo(pos);
                    start = false;
                }
            }
            p.setPen(QPen(col, si == 0 ? 2.1 : 1.6));
            p.drawPath(path);
            const QString lbl = sObj.value("label").toString();
            if (!lbl.isEmpty()) {
                legendLabels << lbl;
                legendColors << col;
            }
        }
        p.restore();

        // Cache typeset formulas across hover and pan events.
        if (legendKeys_!=legendLabels) {
            legendKeys_=legendLabels;
            legendImages_.clear();
            for (const auto& source : legendLabels) {
                auto* formula=rm_create_formula_engine(source.toUtf8().constData());
                const auto payload=QJsonDocument::fromJson(takeRustStr(rm_math_payload(formula,0,false,false)).toUtf8()).object();
                rm_drop_studio_engine(formula);
                const auto nodes=QJsonDocument(payload["math"].toObject()).toJson(QJsonDocument::Compact);
                auto image=rm_render_math_tile(nodes.constData(),17.f,280.f,62.f,2.f,0);
                legendImages_.append(imageToPixmap(image,2.f));
                rm_free_image(image);
            }
        }
        int lx=r.left()+6, ly=r.top()+6, lineHeight=0;
        for (int i=0;i<legendImages_.size();++i) {
            const auto& pix=legendImages_[i];
            const int w=qMin(r.width()-12,qCeil(pix.deviceIndependentSize().width())+24);
            const int h=qMax(26,qCeil(pix.deviceIndependentSize().height())+8);
            if (lx+w>r.right()-5 && lineHeight) {
                lx=r.left()+6;
                ly+=lineHeight+4;
                lineHeight=0;
            }
            if (ly+h>r.bottom()) break;
            QRect box(lx,ly,w,h);
            p.setPen(QColor("#dce5ef"));
            p.setBrush(QColor(255,255,255,232));
            p.drawRoundedRect(box,4,4);
            p.setPen(Qt::NoPen);
            p.setBrush(legendColors[i]);
            p.drawEllipse(QPointF(lx+8,ly+h/2.),3.2,3.2);
            p.setRenderHint(QPainter::SmoothPixmapTransform);
            const auto size=pix.deviceIndependentSize().scaled(box.adjusted(16,4,-6,-4).size(),Qt::KeepAspectRatio);
            p.drawPixmap(QRectF(lx+16,ly+(h-size.height())/2,size.width(),size.height()),pix,pix.rect());
            lineHeight=qMax(lineHeight,h);
            lx+=w+4;
        }

        // Live coordinate readout
        if (hasHover_) {
            QString coord = hoverOk_
                ? QString("x = %1,  y = %2").arg(hoverX_, 0, 'g', 4).arg(hoverY_, 0, 'g', 4)
                : QString("x = %1").arg(hoverX_, 0, 'g', 4);
            QFont f = p.font();
            f.setPointSizeF(8.5);
            p.setFont(f);
            QFontMetrics fm(f);
            QRect pill(r.right() - fm.horizontalAdvance(coord) - 18, r.top() + 6,
                       fm.horizontalAdvance(coord) + 12, fm.height() + 6);
            p.setPen(QPen(QColor(203, 213, 225), 1.0));
            p.setBrush(QColor(255, 255, 255, 225));
            p.drawRoundedRect(pill, 4, 4);
            p.setPen(QColor(30, 41, 59));
            p.drawText(pill, Qt::AlignCenter, coord);
        }
    }

    void wheelEvent(QWheelEvent* ev) override {
        double factor = (ev->angleDelta().y() > 0) ? 0.85 : 1.18;
        QRect r = rect().adjusted(1, 1, -1, -1);
        double fx = std::clamp((ev->position().x() - r.left()) / std::max(1, r.width()), 0.0, 1.0);
        double fy = std::clamp((r.bottom() - ev->position().y()) / std::max(1, r.height()), 0.0, 1.0);
        double cx = xMin_ + fx * (xMax_ - xMin_);
        double cy = yMin_ + fy * (yMax_ - yMin_);
        xMin_ = cx - (cx - xMin_) * factor;
        xMax_ = cx + (xMax_ - cx) * factor;
        yMin_ = cy - (cy - yMin_) * factor;
        yMax_ = cy + (yMax_ - cy) * factor;
        update();
        ev->accept();
    }

    void mousePressEvent(QMouseEvent* ev) override {
        if (ev->button() == Qt::LeftButton) {
            panning_ = true;
            lastPos_ = ev->position();

        }
    }

    void mouseMoveEvent(QMouseEvent* ev) override {
        QRect r = rect().adjusted(1, 1, -1, -1);
        if (panning_) {
            setCursor(Qt::ClosedHandCursor);
            QPointF d = ev->position() - lastPos_;
            lastPos_ = ev->position();
            double dx = d.x() / std::max(1, r.width()) * (xMax_ - xMin_);
            double dy = d.y() / std::max(1, r.height()) * (yMax_ - yMin_);
            xMin_ -= dx;
            xMax_ -= dx;
            yMin_ += dy;
            yMax_ += dy;
            update();
            return;
        }
        hasHover_ = r.contains(ev->pos());
        if (hasHover_) {
            hoverX_ = xMin_ + (ev->position().x() - r.left()) / std::max(1, r.width()) * (xMax_ - xMin_);
            int32_t ok = 0;
            hoverY_ = rm_eval_graph_y(engine, hoverX_, &ok);
            hoverOk_ = (ok != 0);
        }
        update();
    }

    void mouseReleaseEvent(QMouseEvent*) override {
        panning_ = false;
        setCursor(Qt::CrossCursor);
    }

    void mouseDoubleClickEvent(QMouseEvent*) override {
        resetView();
    }

    void leaveEvent(QEvent*) override {
        hasHover_ = false;
        update();
    }

private:
    double xMin_ = -8.0, xMax_ = 8.0, yMin_ = -5.0, yMax_ = 5.0;
    bool panning_ = false;
    QPointF lastPos_;
    bool hasHover_ = false;
    bool hoverOk_ = false;
    bool includePrev_ = true;
    QStringList legendKeys_;
    QList<QPixmap> legendImages_;
    worksheet_controls::Grid grid_;
    double hoverX_ = 0.0, hoverY_ = 0.0;
};

// ============================================================================
// White A4 Paper Container (supports Plain & Engineering Grid background)
// ============================================================================
class PaperSurface : public QFrame {
public:
    bool gridMode = false;
    worksheet_controls::Grid* grid=nullptr;
    bool darkMode = false;

    explicit PaperSurface(QWidget* parent = nullptr) : QFrame(parent) {
        setObjectName("PaperSurface");
    }

    QSize minimumSizeHint() const override {
        auto size=QFrame::minimumSizeHint();
        size.setHeight(qMax(size.height(),680));
        return size;
    }

    QSize sizeHint() const override {
        auto size=QFrame::sizeHint();
        if (grid) size.setWidth(920);
        return size;
    }

protected:
    void paintEvent(QPaintEvent* ev) override {
        QFrame::paintEvent(ev);
        if (!gridMode) return;
        QPainter p(this);
        p.setPen(QPen(grid ? grid->ink() : (darkMode ? QColor(52,60,76,80) : QColor(235,240,248)),1.0));
        const int step=grid ? grid->pitch : 18;
        for (int x = step; x < width(); x += step) {
            p.drawLine(x, 1, x, height() - 1);
        }
        for (int y = step; y < height(); y += step) {
            p.drawLine(1, y, width() - 1, y);
        }
    }
};

// ============================================================================
// Draggable Row Number Handle (mouse drag up/down to reorder rows!)
// ============================================================================
class RowDragHandle : public QLabel {
public:
    int rowIndex = 0;
    std::function<void(int)> onActivate;
    std::function<void(int, int)> onDragStep; // (row, delta -1 or +1)

    RowDragHandle(int row, bool active, QWidget* parent = nullptr)
        : QLabel(QString::number(row + 1), parent), rowIndex(row) {
        setFixedSize(20, 18);
        setAlignment(Qt::AlignCenter);
        setCursor(Qt::OpenHandCursor);
        setToolTip("Yukarı/aşağı taşımak için sürükleyin");
        setStyleSheet(active ? "QLabel { color: #2563EB; background: transparent; border: none; font-size: 12px; }"
                             : "QLabel { color: #64748B; background: transparent; border: none; font-size: 12px; }");
    }

protected:
    void mousePressEvent(QMouseEvent* ev) override {
        if (ev->button() == Qt::LeftButton) {
            dragging_ = true;
            dragStartY_ = ev->globalPosition().y();
            setCursor(Qt::ClosedHandCursor);
            if (onActivate) onActivate(rowIndex);
        }
    }

    void mouseMoveEvent(QMouseEvent* ev) override {
        if (!dragging_) return;
        qreal dy = ev->globalPosition().y() - dragStartY_;
        if (dy < -28.0) {
            dragStartY_ = ev->globalPosition().y();
            if (onDragStep) onDragStep(rowIndex, -1);
        } else if (dy > 28.0) {
            dragStartY_ = ev->globalPosition().y();
            if (onDragStep) onDragStep(rowIndex, +1);
        }
    }

    void mouseReleaseEvent(QMouseEvent*) override {
        dragging_ = false;
        setCursor(Qt::OpenHandCursor);
    }

private:
    bool dragging_ = false;
    qreal dragStartY_ = 0.0;
};

// ============================================================================
// Datenburg-Exact Modern ComboBox (opens clean dropdown list BELOW the widget)
// ============================================================================
class DatenburgComboDelegate : public QStyledItemDelegate {
public:
    using QStyledItemDelegate::QStyledItemDelegate;

    QSize sizeHint(const QStyleOptionViewItem& option, const QModelIndex& index) const override {
        QSize s = QStyledItemDelegate::sizeHint(option, index);
        s.setHeight(std::max(s.height(), 24));
        return s;
    }
};

class DatenburgCombo : public QComboBox {
public:
    explicit DatenburgCombo(QWidget* parent = nullptr) : QComboBox(parent) {
        auto* lv = new QListView(this);
        lv->setItemDelegate(new DatenburgComboDelegate(lv));
        lv->setSpacing(1);
        lv->setUniformItemSizes(true);
        lv->setVerticalScrollBarPolicy(Qt::ScrollBarAsNeeded);
        lv->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
        setView(lv);
    }

    void showPopup() override {
        QComboBox::showPopup();
        if (QWidget* popup = view() ? view()->window() : nullptr) {
            if (popup != window()) {
                if (auto* frame = qobject_cast<QFrame*>(popup)) {
                    frame->setFrameShape(QFrame::NoFrame);
                    frame->setLineWidth(0);
                    if (frame->layout()) {
                        frame->layout()->setContentsMargins(0, 0, 0, 0);
                    }
                }
                int rows = std::min(count(), maxVisibleItems());
                int rowH = (rows > 0 && view()->sizeHintForRow(0) > 0) ? view()->sizeHintForRow(0) : 24;
                int exactH = rows * (rowH + 2 * static_cast<int>(static_cast<QListView*>(view())->spacing())) + 6;
                int idealW = std::max(width(), view()->sizeHintForColumn(0) + 22);
                int h = (rows < count()) ? std::max(popup->height(), exactH) : exactH;

                QPoint below = mapToGlobal(QPoint(0, height() + 2));
                if (QScreen* scr = screen()) {
                    QRect avail = scr->availableGeometry();
                    if (below.x() + idealW > avail.right()) {
                        below.setX(std::max(avail.left(), avail.right() - idealW));
                    }
                    int roomBelow = avail.bottom() - below.y();
                    if (h > roomBelow) {
                        if (roomBelow >= 96) {
                            h = roomBelow;
                        } else {
                            below.setY(std::max(avail.top(), mapToGlobal(QPoint(0, 0)).y() - h - 2));
                        }
                    }
                }
                popup->setGeometry(below.x(), below.y(), idealW, h);
            }
        }
        update();
    }

    void hidePopup() override {
        QComboBox::hidePopup();
        update();
    }

protected:
    void wheelEvent(QWheelEvent* event) override {
        event->ignore();
    }

    void paintEvent(QPaintEvent* ev) override {
        QComboBox::paintEvent(ev);
        QPainter p(this);
        p.setRenderHint(QPainter::Antialiasing, true);
        qreal cx = width() - 10.5;
        qreal cy = height() * 0.5 + 0.5;
        bool open = view() && view()->window() && view()->window() != window() && view()->window()->isVisible();
        QColor col = !isEnabled() ? QColor(148, 163, 184)
                                  : (open ? QColor(37, 99, 235) : QColor(51, 65, 85));
        p.setPen(QPen(col, 1.5, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
        QPointF pts[3] = {{cx - 3.5, cy - 1.8}, {cx, cy + 2.0}, {cx + 3.5, cy - 1.8}};
        p.drawPolyline(pts, 3);
    }
};

// ============================================================================
// Datenburg-Exact Rounded Stepper (soft #ECEEF2 pill, 6px radius, crisp blue ^/v chevrons)
// ============================================================================
class StepperChevronBtn : public QWidget {
public:
    bool isUp;
    bool enabledState = true;
    std::function<void()> onClick;

    StepperChevronBtn(bool up, QWidget* parent = nullptr) : QWidget(parent), isUp(up) {
        setFixedSize(16, 11);
        setCursor(Qt::PointingHandCursor);
    }

protected:
    void paintEvent(QPaintEvent*) override {
        QPainter p(this);
        p.setRenderHint(QPainter::Antialiasing, true);
        if (hovered_ && enabledState) {
            p.setBrush(QColor(219, 234, 254, 150));
            p.setPen(Qt::NoPen);
            p.drawRoundedRect(rect().adjusted(1, 0, -1, 0), 3, 3);
        }
        QColor col = !enabledState ? QColor(196, 203, 214)
                                   : (pressed_ ? QColor(29, 78, 216) : QColor(45, 108, 235));
        p.setPen(QPen(col, 1.65, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
        qreal cx = width() * 0.5;
        qreal cy = height() * 0.5;
        if (isUp) {
            QPointF pts[3] = {{cx - 3.2, cy + 1.6}, {cx, cy - 1.8}, {cx + 3.2, cy + 1.6}};
            p.drawPolyline(pts, 3);
        } else {
            QPointF pts[3] = {{cx - 3.2, cy - 1.6}, {cx, cy + 1.8}, {cx + 3.2, cy - 1.6}};
            p.drawPolyline(pts, 3);
        }
    }

    void enterEvent(QEnterEvent*) override { hovered_ = true; update(); }
    void leaveEvent(QEvent*) override { hovered_ = false; pressed_ = false; update(); }
    void mousePressEvent(QMouseEvent* ev) override {
        if (ev->button() == Qt::LeftButton && enabledState) {
            pressed_ = true;
            update();
            if (onClick) onClick();
        }
    }
    void mouseReleaseEvent(QMouseEvent*) override { pressed_ = false; update(); }

private:
    bool hovered_ = false;
    bool pressed_ = false;
};

class DatenburgStepper : public QFrame {
public:
    double value = 0.0;
    double step = 0.5;
    double minVal = -1e9;
    double maxVal = 1e9;
    int decimals = 2;
    QString suffix;
    std::function<void(double)> onChanged;

    DatenburgStepper(int width, double initial, double stepSize, int dec,
                     double lo, double hi, const QString& suf = {}, QWidget* parent = nullptr)
        : QFrame(parent), value(initial), step(stepSize), minVal(lo), maxVal(hi),
          decimals(dec), suffix(suf) {
        setObjectName("DatenburgStepper");
        setFixedSize(width, CTRL_H);

        auto* lay = new QHBoxLayout(this);
        lay->setContentsMargins(6, 0, 4, 0);
        lay->setSpacing(0);

        edit_ = new QLineEdit();
        edit_->setObjectName("StepperLineEdit");
        edit_->setAlignment(Qt::AlignCenter);
        edit_->setFrame(false);
        lay->addWidget(edit_, 1);

        auto* arrows = new QWidget();
        arrows->setStyleSheet("background: transparent;");
        auto* aLay = new QVBoxLayout(arrows);
        aLay->setContentsMargins(0, 1, 0, 1);
        aLay->setSpacing(0);

        upBtn_ = new StepperChevronBtn(true);
        dnBtn_ = new StepperChevronBtn(false);
        upBtn_->onClick = [this]() { setValue(value + step, true); };
        dnBtn_->onClick = [this]() { setValue(value - step, true); };
        aLay->addWidget(upBtn_);
        aLay->addWidget(dnBtn_);
        lay->addWidget(arrows, 0, Qt::AlignVCenter);

        connect(edit_, &QLineEdit::editingFinished, [this]() {
            QString t = edit_->text().trimmed();
            if (!suffix.isEmpty() && t.endsWith(suffix)) t.chop(suffix.size());
            bool ok = false;
            double v = t.trimmed().toDouble(&ok);
            if (ok) {
                setValue(v, true);
            } else {
                syncText();
            }
        });
        syncText();
    }

    void setValue(double v, bool emitSignal = false) {
        v = std::clamp(v, minVal, maxVal);
        if (std::abs(v - value) < 1e-12 && !emitSignal) {
            syncText();
            return;
        }
        value = v;
        syncText();
        if (emitSignal && onChanged) onChanged(value);
    }

private:
    QLineEdit* edit_ = nullptr;
    StepperChevronBtn* upBtn_ = nullptr;
    StepperChevronBtn* dnBtn_ = nullptr;

    void syncText() {
        QString txt;
        if (decimals == 0) {
            txt = QString::number(qRound(value));
        } else {
            txt = QString::number(value, 'f', decimals);
            // Strip redundant trailing zeros (e.g. 2.00 -> 2, 1.50 -> 1.5)
            while (txt.contains('.') && (txt.endsWith('0') || txt.endsWith('.'))) {
                bool wasDot = txt.endsWith('.');
                txt.chop(1);
                if (wasDot) break;
            }
        }
        edit_->setText(txt + suffix);
        upBtn_->enabledState = (value < maxVal - 1e-9);
        dnBtn_->enabledState = (value > minVal + 1e-9);
        upBtn_->update();
        dnBtn_->update();
    }
};

// ============================================================================
// Main Datenburg-Style Qt 6 Widgets Window
// ============================================================================
class GraphWindow final : public QWidget {
    GraphWidget* plot_;
    QSettings* settings_;
    QToolButton* maximize_;
    bool restoring_ = true;

    void remember() {
        if (!restoring_ && !isMinimized())
            settings_->setValue("rustMath/graphGeometry", saveGeometry());
    }
    void toggleSize() { isMaximized() ? showNormal() : showMaximized(); }
    Qt::Edges edges(QPoint pos) const {
        Qt::Edges e;
        if (isMaximized()) return e;
        if (pos.x() < 4) e |= Qt::LeftEdge;
        if (pos.x() >= width()-4) e |= Qt::RightEdge;
        if (pos.y() < 3) e |= Qt::TopEdge;
        if (pos.y() >= height()-4) e |= Qt::BottomEdge;
        return e;
    }
public:
    GraphWindow(RustMathEngine* engine, QWidget* owner, QSettings* settings)
        : QWidget(owner, Qt::Window | Qt::FramelessWindowHint),
          settings_(settings ? settings : new QSettings("RustMath", "Studio", this)) {
        setWindowTitle("RustMath — Graph");
        setObjectName("RustMathGraphWindow");
        setMouseTracking(true);
        setMinimumSize(360,280);
        auto* box = new QVBoxLayout(this);
        box->setContentsMargins(0,0,0,4);
        box->setSpacing(0);
        auto* bar = new QHBoxLayout;
        bar->setContentsMargins(6,0,0,0);
        bar->setSpacing(0);
        box->addLayout(bar);
        auto* icon = new QLabel;
        if (windowIcon().isNull()) setWindowIcon(style()->standardIcon(QStyle::SP_ComputerIcon));
        icon->setPixmap(windowIcon().pixmap(16,16));
        icon->setAttribute(Qt::WA_TransparentForMouseEvents);
        bar->addWidget(icon);
        bar->addSpacing(5);
        auto* title = new QLabel(windowTitle());
        title->setStyleSheet("font: 9pt 'Segoe UI';");
        title->setAttribute(Qt::WA_TransparentForMouseEvents);
        bar->addWidget(title,1);
        auto control = [bar](QString glyph, QString tip) {
            auto* b = new QToolButton;
            b->setFixedSize(25,25);
            b->setText(glyph);
            b->setToolTip(tip);
            b->setAccessibleName(tip);
            b->setStyleSheet("QToolButton{border:0;background:transparent;font:10pt 'Segoe MDL2 Assets';}"
                             "QToolButton:hover,QToolButton:checked{background:#cbdff8;color:#17365d;}");
            bar->addWidget(b);
            return b;
        };
        auto* pin = control("\uE718","Üstte tut");
        pin->setCheckable(true);
        connect(pin,&QToolButton::toggled,this,[this](bool on) {
            const auto geometry = saveGeometry();
            restoring_ = true;
            setWindowFlag(Qt::WindowStaysOnTopHint,on);
            restoreGeometry(geometry);
            show();
            restoring_ = false;
        });
        connect(control("\uE921","Küçült"),&QToolButton::clicked,this,&QWidget::showMinimized);
        maximize_ = control("\uE922","Büyüt");
        connect(maximize_,&QToolButton::clicked,this,&GraphWindow::toggleSize);
        connect(control("\uE8BB","Kapat"),&QToolButton::clicked,this,&QWidget::close);
        plot_ = new GraphWidget(engine,settings_,this);
        auto* body = new QHBoxLayout;
        body->setContentsMargins(4,0,4,0);
        body->addWidget(plot_);
        box->addLayout(body,1);
        resize(800,520);
        restoreGeometry(settings_->value("rustMath/graphGeometry").toByteArray());
        restoring_ = false;
    }
    void refresh(bool dark) { plot_->darkMode = dark; plot_->update(); }
protected:
    void moveEvent(QMoveEvent*) override { remember(); }
    void resizeEvent(QResizeEvent*) override { remember(); }
    void changeEvent(QEvent* event) override {
        QWidget::changeEvent(event);
        if (event->type() == QEvent::WindowStateChange) {
            maximize_->setText(isMaximized() ? "\uE923" : "\uE922");
            maximize_->setToolTip(isMaximized() ? "Geri yükle" : "Büyüt");
            maximize_->setAccessibleName(maximize_->toolTip());
            remember();
        }
    }
    void mouseMoveEvent(QMouseEvent* event) override {
        auto e = edges(event->pos());
        bool horizontal = e & (Qt::LeftEdge | Qt::RightEdge);
        bool vertical = e & (Qt::TopEdge | Qt::BottomEdge);
        if (horizontal && vertical)
            setCursor(e == (Qt::LeftEdge | Qt::TopEdge) || e == (Qt::RightEdge | Qt::BottomEdge)
                      ? Qt::SizeFDiagCursor : Qt::SizeBDiagCursor);
        else setCursor(horizontal ? Qt::SizeHorCursor : vertical ? Qt::SizeVerCursor : Qt::ArrowCursor);
    }
    void mousePressEvent(QMouseEvent* event) override {
        if (event->button() != Qt::LeftButton) return;
        auto e = edges(event->pos());
        if (e) windowHandle()->startSystemResize(e);
        else if (event->pos().y() < 25) windowHandle()->startSystemMove();
    }
    void mouseDoubleClickEvent(QMouseEvent* event) override {
        if (event->button() == Qt::LeftButton && event->pos().y() < 25) toggleSize();
    }
};

class RustMathMainWindow : public QMainWindow {
public:
    explicit RustMathMainWindow(RustMathEngine* eng, QWidget* parent = nullptr, QSettings* settings = nullptr)
        : QMainWindow(parent, parent ? Qt::Widget : Qt::Window), engine_(eng), settings_(settings) {
        if (parent) setWindowFlags(Qt::Widget);
        equationsOnly_=parent && parent->property("mathSheetEquationsOnly").toBool();
        setObjectName("RustMathStudio");
        setWindowTitle("RustMath — Calculus Sheet (Qt 6 Native)");
        if (!parent) {
            resize(1280, 820);
            setMinimumSize(780, 500);
        }

        if (!parent && !settings_) claimSessionFile();
        restoreSession();
        rm_set_result_digits(engine_, resultDigits());
        applyStyleSheet();
        buildUi();
        QByteArray capCat = qgetenv("RUSTMATH_CAPTURE_CAT");
        if (!capCat.isEmpty() && catCombo_) {
            int ci = std::clamp(capCat.toInt(), 0, 4);
            currentCategory_ = ci;
            catCombo_->setCurrentIndex(ci);
            updateQuickCatButtons();
        }
        rebuildTabs();
        rebuildToolGrid();
        rebuildVariables();
        rebuildPaperRows();
        if (settings_) {
            dockCombo_->setCurrentIndex(settings_->value("rustMath/studioDock", 0).toInt() == 1 ? 1 : 0);
            const auto splitterState = settings_->value("rustMath/studioSplitter").toByteArray();
            if (!splitterState.isEmpty()) splitter_->restoreState(splitterState);
            splitter_->setHandleWidth(3);
            const auto target = settings_->value("rustMath/target").toString();
            const int index = exportLangCombo_->findText(target, Qt::MatchFixedString);
            if (index >= 0) exportLangCombo_->setCurrentIndex(index);
        }

        resultTimer_.setSingleShot(true);
        connect(&resultTimer_, &QTimer::timeout, this, [this] { refreshPaperContent(); });
        caretTimer_ = new QTimer(this);
        connect(caretTimer_, &QTimer::timeout, [this]() {
            if (paperFontRevision_ != rm_formula_font_revision(engine_)) rebuildPaperRows(false);
            caretOn_ = !caretOn_;
            if (activeCanvas_) activeCanvas_->setCaretBlink(caretOn_);
        });
        caretTimer_->start(480);
        if (!sessionPath_.isEmpty()) {
            auto* autosave = new QTimer(this);
            connect(autosave, &QTimer::timeout, this, [this] { writeSessionFile(); });
            autosave->start(15000);
        }

        leanPollTimer_ = new QTimer(this);
        leanPollTimer_->setInterval(100);
        connect(leanPollTimer_, &QTimer::timeout, [this]() {
            int32_t sIdx = -1, rIdx = -1, st = 0;
            char* raw = rm_poll_lean_verify(engine_, &sIdx, &rIdx, &st);
            if (!raw) {
                if (rm_is_lean_verifying(engine_) == 0) {
                    leanPollTimer_->stop();
                    syncLeanPanel();
                }
                return;
            }
            QString msg = takeRustStr(raw);
            leanPollTimer_->stop();
            rebuildPaperRows(false);
            if (st == 1) {
                setStatus("✓ Lean 4 / Mathlib doğrulaması başarılı");
            } else if (st == 2) {
                setStatus("✗ Lean 4 doğrulama hatası");
            } else {
                setStatus(msg);
            }
        });
    }

    RustMathEngine* engine() const { return engine_; }
    std::function<void(QString,QString)> transfer;

    bool loadWorkbook(const char* json) {
        if (!rm_restore_studio_session(engine_, json)) return false;
        workbookOwned_ = true;
        clearCasBox();
        rebuildTabs();
        rebuildVariables();
        rebuildPaperRows(false);
        return true;
    }

    void closeEvent(QCloseEvent* event) override {
        if (!sessionPath_.isEmpty() && !writeSessionFile()
            && QMessageBox::warning(this, "RustMath",
                   "Çalışmanız kaydedilemedi:\n" + QDir::toNativeSeparators(sessionPath_)
                       + "\n\nKapatırsanız son değişiklikler kaybolur. Yine de kapatılsın mı?",
                   QMessageBox::Yes | QMessageBox::No, QMessageBox::No) != QMessageBox::Yes) {
            event->ignore();
            return;
        }
        QMainWindow::closeEvent(event);
        if (event->isAccepted() && graphWindow_) graphWindow_->close();
    }

    void saveSession() {
        if (!settings_) return;
        const QString session = takeRustStr(rm_studio_session(engine_));
        if (!workbookOwned_ && !session.isEmpty()) settings_->setValue("rustMath/studioSession", session);
        settings_->setValue("rustMath/studioDock", dockCombo_->currentIndex());
        settings_->setValue("rustMath/studioSplitter", splitter_->saveState());
        settings_->setValue("rustMath/target", exportLangCombo_->currentText().toLower());
    }

private:
    RustMathEngine* engine_;
    QSettings* settings_;
    QSettings* ownSettings_ = nullptr;
    bool equationsOnly_ = false;
    bool workbookOwned_ = false;
    // The standalone window has no host to keep its work, so it owns a session file.
    QString sessionPath_;
    std::unique_ptr<QLockFile> sessionLock_;
    QByteArray savedSession_;

    /// Take the first session file no other Studio window is using.
    /// The host's settings, or Studio's own store when it runs alone.
    QSettings* preferences() {
        if (settings_) return settings_;
        if (!ownSettings_) ownSettings_ = new QSettings("RustMath", "Studio", this);
        return ownSettings_;
    }
    int resultDigits() {
        return std::clamp(preferences()->value("rustMath/resultDigits", 0).toInt(), 0, 50);
    }

    void claimSessionFile() {
        if (qEnvironmentVariableIsSet("RUSTMATH_CAPTURE_PNG")) return;
        QString base = qEnvironmentVariable("RUSTMATH_SESSION_FILE");
        if (base.isEmpty())
            base = QStandardPaths::writableLocation(QStandardPaths::AppDataLocation) + "/session.json";
        const QFileInfo info(base);
        QDir().mkpath(info.absolutePath());
        for (int i = 1; i <= 20; ++i) {
            const QString path = i == 1 ? info.absoluteFilePath()
                : QString("%1/%2-%3.json").arg(info.absolutePath(), info.completeBaseName()).arg(i);
            auto lock = std::make_unique<QLockFile>(path + ".lock");
            lock->setStaleLockTime(0);
            const bool locked = lock->tryLock(0);
            if (!locked && lock->error() == QLockFile::LockFailedError) continue;
            // An unwritable folder still gets a path, so closing reports the failed save.
            sessionPath_ = path;
            if (locked) sessionLock_ = std::move(lock);
            return;
        }
    }

    bool writeSessionFile() {
        const QByteArray session = takeRustStr(rm_studio_session(engine_)).toUtf8();
        if (session.isEmpty()) return false;
        if (session == savedSession_) return true;
        QSaveFile file(sessionPath_);
        if (!file.open(QIODevice::WriteOnly) || file.write(session) != session.size() || !file.commit())
            return false;
        savedSession_ = session;
        return true;
    }

    void restoreSessionFile() {
        QFile file(sessionPath_);
        if (!file.exists()) return;
        if (file.open(QIODevice::ReadOnly)) {
            const QByteArray session = file.readAll();
            file.close();
            if (rm_restore_studio_session(engine_, session.constData())) return;
        }
        // Keep what could not be read instead of saving over it.
        const QString kept = sessionPath_ + ".unreadable-" + QDateTime::currentDateTime().toString("yyyyMMdd-HHmmss");
        if (!QFile::rename(sessionPath_, kept)) sessionPath_ += ".new";
    }

    void restoreSession() {
        if (!sessionPath_.isEmpty()) return restoreSessionFile();
        if (!settings_) return;
        const auto session = settings_->value("rustMath/studioSession").toString().toUtf8();
        if (rm_restore_studio_session(engine_, session.constData())) return;
        const auto draft = settings_->value("rustMath/draft").toString().trimmed().toUtf8();
        if (draft.isEmpty()) return;
        const int sheet = rm_add_sheet(engine_, 0);
        rm_set_sheet_name(engine_, sheet, "Taslak");
        rm_set_row_latex(engine_, 0, draft.constData());
    }
    bool darkMode_ = false;
    bool dockLeft_ = true;
    bool gridMode_ = false;
    worksheet_controls::Grid paperGrid_;
    GraphWindow* graphWindow_ = nullptr;
    QPointer<GraphWidget> embeddedPlot_;
    int paperGap_ = 5;
    float zoom_ = 1.0f;
    float formulaPoints_ = 18.f;
    uint64_t paperFontRevision_ = 0;
    int currentCategory_ = 0;
    bool newVarSym_ = false;
    bool caretOn_ = true;

    QString casTitle_;
    QString casMath_;
    QString casSteps_;

    QSplitter* splitter_ = nullptr;
    QWidget* toolsPanel_ = nullptr;
    QScrollArea* paperScroll_ = nullptr;
    PaperSurface* paperSurface_ = nullptr;
    QVBoxLayout* paperRowsLayout_ = nullptr;
    MathCanvasWidget* activeCanvas_ = nullptr;
    QTimer* caretTimer_ = nullptr;

    // Tools panel widgets
    QPushButton* undoBtn_ = nullptr;
    QPushButton* redoBtn_ = nullptr;
    QComboBox* dockCombo_ = nullptr;
    QPushButton* graphToggleBtn_ = nullptr;
    QLineEdit* toolSearchEdit_ = nullptr;
    QComboBox* catCombo_ = nullptr;
    std::vector<QPushButton*> quickCatBtns_;
    QGridLayout* toolGridLayout_ = nullptr;
    QWidget* toolGridContainer_ = nullptr;
    QGridLayout* varsGridLayout_ = nullptr;
    QWidget* varsContainer_ = nullptr;
    QLineEdit* newVarNameEdit_ = nullptr;
    QPushButton* newVarModeBtn_ = nullptr;
    QLineEdit* newVarValEdit_ = nullptr;
    QComboBox* exportLangCombo_ = nullptr;
    QPlainTextEdit* exportPreviewEdit_ = nullptr;
    QPlainTextEdit* latexSourceEdit_ = nullptr;
    QLineEdit* casVarEdit_ = nullptr;
    QLineEdit* casPointEdit_ = nullptr;
    int casOrder_ = 5;
    QComboBox* casAssumeCombo_ = nullptr;
    bool updatingLatexEdit_ = false;

    // Bottom bar
    QTabBar* sheetTabBar_ = nullptr;
    QLabel* statusLabel_ = nullptr;

    // Right-side Lean 4 Proof & Verification column
    QFrame* leanPanel_ = nullptr;
    QLabel* leanRowBadgeLabel_ = nullptr;
    QPushButton* leanRunBtn_ = nullptr;
    QPushButton* leanCalcBtn_ = nullptr;
    QPushButton* leanRefreshBtn_ = nullptr;
    QPushButton* leanCopyBtn_ = nullptr;
    QPlainTextEdit* leanCodeEdit_ = nullptr;
    QLabel* leanStatusLabel_ = nullptr;
    bool updatingLeanEdit_ = false;
    QTimer* leanPollTimer_ = nullptr;
    int lastLeanPanelWidth_ = 360;

    void applyStyleSheet() {
        QString qss = R"(
            QMainWindow {
                background: #F4F6FA;
                font-family: "Segoe UI";
                font-size: 9.5pt;
                color: #102A43;
            }
            QWidget {
                font-family: "Segoe UI";
                font-size: 9.5pt;
                font-weight: normal;
                color: #102A43;
            }
            QFrame#ToolsPanel {
                background: #F4F6FA;
                border-right: 1px solid #CBD5E1;
                border-left: 1px solid #CBD5E1;
            }
            QFrame#LeanPanel {
                background: #F8FAFC;
                border-left: 1px solid #CBD5E1;
            }
            QSplitter::handle {
                background: #DCE3EC;
            }
            QSplitter::handle:horizontal {
                width: 3px;
            }
            QSplitter::handle:hover {
                background: #93C5FD;
            }
            QSplitter::handle:pressed {
                background: #3B82F6;
            }
            QScrollArea#DeskScroll {
                background: #FCF6E6;
                border: none;
            }
            QWidget#DeskContainer {
                background: #FCF6E6;
            }
            QFrame#PaperSurface {
                background: #FFFFFF;
                border: 1px solid #DED8C8;
            }
            QScrollArea#ToolsScroll, QWidget#ToolsBody {
                background: transparent;
                border: none;
            }
            QFrame#LeanBox, QFrame#CasBox {
                background: #F8FAFC;
                border: 1px solid #CBD5E1;
                border-radius: 5px;
            }
            QFrame#ToolGridFrame {
                background: #F8FAFC;
                border: 1px solid #CBD5E1;
                border-radius: 5px;
            }
            /* Subtle micro-emboss Datenburg button style (very gentle vertical sheen + soft bottom rim) */
            QPushButton {
                color: #334155;
                padding: 0px 2px;
                border-top: 1px solid #D3DCE7;
                border-left: 1px solid #C5D0DE;
                border-right: 1px solid #C5D0DE;
                border-bottom: 1px solid #A9B7C8;
                border-radius: 5px;
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #F9FBFD, stop:0.50 #EEF2F7, stop:1 #E3E9F1);
                font-family: "Segoe UI";
                font-size: 9.5pt;
                font-weight: normal;
            }
            QPushButton::menu-indicator {
                image: none;
                width: 0px;
            }
            QPushButton:hover {
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #F2F7FC, stop:0.50 #E5EDF7, stop:1 #DAE4F1);
                border-top: 1px solid #AEBFD4;
                border-left: 1px solid #96A9C1;
                border-right: 1px solid #96A9C1;
                border-bottom: 1px solid #7F95B0;
                color: #1E293B;
            }
            QPushButton:focus {
                border: 1px solid #2E66B8;
            }
            QPushButton:pressed {
                background: #DAE3F0;
                border-top: 1px solid #94A6BD;
                border-left: 1px solid #A6B5C8;
                border-right: 1px solid #A6B5C8;
                border-bottom: 1px solid #C5D0DE;
                padding-top: 1px;
                color: #1E293B;
            }
            QPushButton:disabled {
                background-color: #F3F5F8;
                color: #9AA5B4;
                border: 1px solid #DCE3EC;
            }
            /* Primary / Active Cobalt Blue with subtle micro-emboss */
            QPushButton[accent="true"] {
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #3B78CE, stop:0.50 #2E66B8, stop:1 #24559E);
                border-top: 1px solid #4A85D8;
                border-left: 1px solid #23549C;
                border-right: 1px solid #23549C;
                border-bottom: 1px solid #193F78;
                border-radius: 5px;
                color: #FFFFFF;
            }
            QPushButton[accent="true"]:hover {
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #4583DA, stop:0.50 #3570C6, stop:1 #295EAD);
                border-bottom: 1px solid #16376B;
                color: #FFFFFF;
            }
            QPushButton[accent="true"]:pressed {
                background: #225196;
                border-top: 1px solid #183B70;
                border-bottom: 1px solid #2D64B3;
                padding-top: 1px;
                color: #FFFFFF;
            }
            /* Action Emerald Green with subtle micro-emboss */
            QPushButton[green="true"] {
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #268250, stop:0.50 #1E6F43, stop:1 #175C37);
                border-top: 1px solid #30915C;
                border-left: 1px solid #185D38;
                border-right: 1px solid #185D38;
                border-bottom: 1px solid #114428;
                border-radius: 5px;
                color: #FFFFFF;
            }
            QPushButton[green="true"]:hover {
                background: qlineargradient(x1:0, y1:0, x2:0, y2:1,
                    stop:0 #2C8F59, stop:0.50 #237C4B, stop:1 #1B663D);
                border-bottom: 1px solid #0E3A22;
                color: #FFFFFF;
            }
            QPushButton[green="true"]:pressed {
                background: #175835;
                border-top: 1px solid #103F26;
                border-bottom: 1px solid #217547;
                padding-top: 1px;
                color: #FFFFFF;
            }
            QPushButton[danger="true"] {
                color: #DC2626;
            }
            QPushButton#AddRowStrip {
                background: transparent;
                border: none;
                border-radius: 4px;
                color: #64748B;
                text-align: left;
                padding: 0px 8px;
            }
            QPushButton#AddRowStrip:hover {
                background: #DBEAFE;
                color: #2563EB;
            }
            QPushButton#PlusTabBtn {
                background: #EFF6FF;
                border: 1px solid #93C5FD;
                border-radius: 3px;
                color: #1D4ED8;
                font-size: 14px;
                padding: 0px;
            }
            QPushButton#PlusTabBtn:hover {
                background: #DBEAFE;
                border: 1px solid #2563EB;
            }
            QPushButton#RowMiniBtn {
                background: transparent;
                border: none;
                border-radius: 3px;
                color: #64748B;
                font-family: "Segoe UI";
                font-size: 13px;
                padding: 0px;
                margin: 0px;
            }
            QPushButton#RowMiniBtn:hover {
                background: #DBEAFE;
                border: none;
                color: #2563EB;
            }
            QPushButton#RowMiniBtn:pressed {
                background: #BFDBFE;
                border: none;
                padding: 0px;
            }
            QPushButton#RowMiniDelBtn {
                background: transparent;
                border: none;
                border-radius: 3px;
                color: #64748B;
                font-family: "Segoe UI";
                font-size: 13px;
                padding: 0px;
                margin: 0px;
            }
            QPushButton#RowMiniDelBtn:hover {
                background: #FEE2E2;
                border: none;
                color: #DC2626;
            }
            QPushButton#RowMiniDelBtn:pressed {
                background: #FECACA;
                border: none;
                padding: 0px;
            }
            QPushButton#SectionToggle {
                background: #F8FAFD;
                border: 1px solid #DCE3EC;
                border-radius: 5px;
                color: #334155;
                text-align: left;
                padding: 0 27px 0 8px;
            }
            QPushButton#SectionToggle:checked {
                background: #E8F0FA;
                border-color: #C8D9ED;
                color: #234D7D;
            }
            QPushButton#SectionToggle:hover {
                background: #E0EBF8;
                border-color: #A9C2E0;
            }
            QPushButton#SectionToggle:pressed {
                background: #D5E4F5;
            }
            QPushButton#SectionToggle:focus {
                border-color: #2E66B8;
            }
            QComboBox {
                combobox-popup: 0;
                background: #FFFFFF;
                border: 1px solid #C6D1DE;
                border-radius: 5px;
                color: #334155;
                padding: 0px 4px 0px 7px;
                margin: 0px;
                font-family: "Segoe UI";
                font-size: 9.5pt;
                min-height: 23px;
                max-height: 23px;
            }
            QComboBox::drop-down {
                subcontrol-origin: border;
                subcontrol-position: center right;
                width: 18px;
                border: none;
                background: transparent;
                margin: 0px;
                padding: 0px;
            }
            QComboBox::down-arrow {
                image: none;
                width: 0px;
                height: 0px;
                border: none;
            }
            QComboBox::drop-down:hover {
                background: transparent;
            }
            QComboBox:hover {
                background: #F8FAFC;
                border: 1px solid #94A8BF;
                color: #334155;
            }
            QComboBox:focus, QComboBox:on {
                background: #FFFFFF;
                border: 1px solid #2563EB;
                color: #334155;
            }
            QComboBox QAbstractItemView {
                background: #FFFFFF; color: #202C3D; border: 1px solid #A5B3C4;
                selection-background-color: #E5F1FF; selection-color: #123F76; outline: none;
            }
            QComboBox QAbstractItemView::item {
                min-height: 24px; padding: 0px 7px; border: none; border-left: 3px solid transparent; border-radius: 0;
            }
            QComboBox QAbstractItemView::item:selected {
                background: #E5F1FF; color: #123F76; border-left-color: #2563EB;
            }
            QMenu {
                background: #FFFFFF; color: #202C3D; border: 1px solid #A5B3C4;
                border-radius: 0; padding: 4px; font-family: "Segoe UI"; font-size: 9pt;
            }
            QMenu::item {
                background: transparent; color: #202C3D; min-height: 20px; padding: 5px 24px 5px 10px;
                border: none; border-left: 3px solid transparent; border-radius: 0;
            }
            QMenu::item:selected { background: #E5F1FF; color: #123F76; border-left-color: #2563EB; }
            QMenu::item:disabled { color: #838D9A; }
            QMenu::separator { height: 1px; background: #DCE3EC; margin: 3px 9px; }
            QLineEdit {
                background: #FFFFFF;
                border: 1px solid #C6D1DE;
                border-radius: 5px;
                color: #334155;
                padding: 0px 6px;
                font-family: "Segoe UI";
                font-size: 9.5pt;
                min-height: 23px;
                max-height: 23px;
            }
            QLineEdit:hover {
                border: 1px solid #94A8BF;
            }
            QLineEdit:focus {
                border: 1px solid #3470C4;
            }
            /* Exact Datenburg rounded pill stepper (from user screenshot) */
            QFrame#DatenburgStepper {
                background: #ECEEF2;
                border: 1px solid #9FAAB8;
                border-radius: 6px;
            }
            QFrame#DatenburgStepper:hover {
                border-color: #6B8BB8;
            }
            QLineEdit#StepperLineEdit {
                background: transparent;
                border: none;
                color: #111827;
                font-family: "Segoe UI";
                font-size: 9.5pt;
                padding: 0px;
                margin: 0px;
                min-height: 21px;
                max-height: 21px;
            }
            QPlainTextEdit {
                background: #FFFFFF;
                border: 1px solid #CBD5E1;
                border-radius: 3px;
                color: #102A43;
            }
            QPlainTextEdit#RustMathLatexSource, QPlainTextEdit#RustMathExportPreview {
                font-family: "Consolas";
                font-size: 9pt;
            }
            QFrame#BottomBar {
                background: #F4F6FA;
                border-top: 1px solid #CBD5E1;
            }
            QTabBar::tab {
                background: transparent;
                border: 1px solid transparent;
                border-bottom: 2px solid transparent;
                padding: 3px 12px;
                color: #526378;
                min-width: 85px;
            }
            QTabBar::tab:selected {
                background: #FFFFFF;
                border: 1px solid #CBD5E1;
                border-bottom: 2px solid #2563EB;
                color: #102A43;
            }
            QTabBar::tab:hover:!selected {
                background: #EAF2FC;
            }
        )";
        if (equationsOnly_)
            qss+=" QToolTip {color:#102A43;background:#FFFFFF;border:1px solid #94A3B8;padding:4px;}";
        setStyleSheet(qss);
    }

    void setBtnProp(QPushButton* b, const char* prop, bool on) {
        b->setProperty(prop, on);
        b->style()->unpolish(b);
        b->style()->polish(b);
        b->update();
    }

    void applySubtleEmboss(QPushButton* b) {
        auto* sh = new QGraphicsDropShadowEffect(b);
        sh->setBlurRadius(3.5);
        sh->setOffset(0.0, 1.0);
        sh->setColor(QColor(15, 23, 42, 22));
        b->setGraphicsEffect(sh);
    }

    void signIcon(QPushButton* button, bool cross, QColor color = QColor("#334155")) {
        if (!equationsOnly_) return;
        QPixmap glyph(48,48);
        glyph.fill(Qt::transparent);
        QPainter painter(&glyph);
        painter.setRenderHint(QPainter::Antialiasing);
        painter.translate(24,24);
        painter.scale(3,3);
        if (cross) painter.rotate(45);
        painter.setPen(QPen(color,1.7,Qt::SolidLine,Qt::RoundCap));
        painter.drawLine(QPointF(-5,0),QPointF(5,0));
        painter.drawLine(QPointF(0,-5),QPointF(0,5));
        painter.end();
        glyph.setDevicePixelRatio(3);
        button->setText({});
        button->setIcon(QIcon(glyph));
        button->setIconSize(QSize(16,16));
        button->setAccessibleName(button->toolTip());
        button->setCursor(Qt::ArrowCursor);
    }

    QPushButton* makeBtn(const QString& text, int w, int h, const QString& tip = {}) {
        auto* b = new QPushButton(text);
        b->setProperty("skipCustomButtonStyle", true);
        if (w > 0) {
            b->setFixedSize(w, h);
        } else {
            b->setFixedHeight(h);
        }
        if (!tip.isEmpty()) b->setToolTip(tip);
        applySubtleEmboss(b);
        return b;
    }

    worksheet_controls::SectionBody* precedingSection_=nullptr;
    QWidget* makeCollapsibleSection(const QString& title, bool startOpen, QWidget* content) {
        auto* wrap = new QWidget();
        wrap->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Maximum);
        auto* lay = new QVBoxLayout(wrap);
        lay->setSizeConstraint(QLayout::SetMinimumSize);
        lay->setContentsMargins(0, 2, 0, 2);
        lay->setSpacing(4);

        auto* toggle = new SectionToggle(title);
        worksheet_controls::SectionBody* slot=nullptr;
        if (equationsOnly_) {
            const QString key="rustMath/sections/"+title;
            startOpen=settings_->value(key+"/open",startOpen).toBool();
            const int initial=title=="Available inputs" ? 88 : title=="Paper" ? 250 : title=="Mühendislik" ? 446 : 112;
            slot=new worksheet_controls::SectionBody(content,settings_,key+"/height",1200,initial);
            if (precedingSection_) precedingSection_->resizeAt(toggle);
            precedingSection_=slot;
            content=slot;
            connect(toggle,&QPushButton::toggled,this,[this,key](bool open){settings_->setValue(key+"/open",open);});
        }
        lay->addWidget(toggle);
        lay->addWidget(content);
        toggle->setChecked(startOpen);
        if (slot) {
            slot->setExpanded(startOpen);
            connect(toggle,&QPushButton::toggled,slot,&worksheet_controls::SectionBody::setExpanded);
        } else {
            content->setVisible(startOpen);
            connect(toggle,&QPushButton::toggled,content,&QWidget::setVisible);
        }
        return wrap;
    }

    void buildUi() {
        auto* central = new QWidget(this);
        auto* rootLay = new QVBoxLayout(central);
        rootLay->setContentsMargins(0, 0, 0, 0);
        rootLay->setSpacing(0);

        splitter_ = new QSplitter(Qt::Horizontal, central);
        splitter_->setHandleWidth(3);
        splitter_->setChildrenCollapsible(false);
        splitter_->setOpaqueResize(true);

        toolsPanel_ = buildToolsPanel();
        paperScroll_ = buildPaperDesk();
        paperScroll_->setMinimumWidth(260);
        leanPanel_ = buildLeanPanel();
        leanPanel_->setVisible(false);

        // Default: tools on Left, paper in Center, Lean 4 column on Right (shown on Lean 4 tab)
        splitter_->addWidget(toolsPanel_);
        splitter_->addWidget(paperScroll_);
        splitter_->addWidget(leanPanel_);
        splitter_->setStretchFactor(0, 0);
        splitter_->setStretchFactor(1, 1);
        splitter_->setStretchFactor(2, 0);
        splitter_->setSizes({342, 938, 0});
        connect(splitter_, &QSplitter::splitterMoved, [this](int, int) {
            if (leanPanel_ && leanPanel_->isVisible() && leanPanel_->width() >= 240) {
                lastLeanPanelWidth_ = leanPanel_->width();
            }
        });

        rootLay->addWidget(splitter_, 1);
        rootLay->addWidget(buildBottomBar());
        setCentralWidget(central);
    }

    void syncUndoRedoButtons() {
        qreal dpr = std::max<qreal>(1.0, devicePixelRatioF());
        bool canU = rm_can_undo(engine_) != 0;
        bool canR = rm_can_redo(engine_) != 0;
        undoBtn_->setEnabled(canU);
        redoBtn_->setEnabled(canR);
        undoBtn_->setIcon(makeUndoRedoIcon(true, canU, dpr));
        redoBtn_->setIcon(makeUndoRedoIcon(false, canR, dpr));
    }

    QWidget* buildToolsPanel() {
        auto* panel = new QFrame();
        panel->setObjectName("ToolsPanel");
        panel->setMinimumWidth(240);
        panel->setMaximumWidth(720);

        auto* outerLay = new QVBoxLayout(panel);
        outerLay->setContentsMargins(10, 8, 10, 6);
        outerLay->setSpacing(6);

        // Header: Math Tools | Undo Redo | Left/Right
        auto* hdr = new QHBoxLayout();
        hdr->setSpacing(4);
        auto* titleLbl = new QLabel("Math Tools");
        titleLbl->setStyleSheet("font-size: 11pt; color: #102A43;");
        hdr->addWidget(titleLbl);
        hdr->addStretch(1);

        undoBtn_ = makeBtn("", 28, CTRL_H, "Geri Al (Ctrl+Z)");
        redoBtn_ = makeBtn("", 28, CTRL_H, "İleri Al (Ctrl+Y)");
        undoBtn_->setIconSize(QSize(16, 16));
        redoBtn_->setIconSize(QSize(16, 16));
        connect(undoBtn_, &QPushButton::clicked, [this]() {
            rm_undo(engine_);
            refreshAfterEdit();
        });
        connect(redoBtn_, &QPushButton::clicked, [this]() {
            rm_redo(engine_);
            refreshAfterEdit();
        });
        hdr->addWidget(undoBtn_);
        hdr->addWidget(redoBtn_);

        dockCombo_ = new DatenburgCombo();
        dockCombo_->setObjectName("StudioDock");
        dockCombo_->setFixedSize(DROPDOWN_W, CTRL_H);
        if (equationsOnly_) dockCombo_->setMinimumWidth(65);
        dockCombo_->addItems({"Left", "Right"});
        dockCombo_->setCurrentIndex(0);
        connect(dockCombo_, QOverload<int>::of(&QComboBox::currentIndexChanged), [this](int idx) {
            bool wantLeft = (idx == 0);
            if (wantLeft == dockLeft_) return;
            dockLeft_ = wantLeft;
            bool leanVis = leanPanel_ && leanPanel_->isVisible();
            if (dockLeft_) {
                splitter_->insertWidget(0, toolsPanel_);
                splitter_->insertWidget(1, paperScroll_);
                if (leanPanel_) splitter_->insertWidget(2, leanPanel_);
                splitter_->setSizes(leanVis ? QList<int>{325, 595, 360} : QList<int>{325, 955, 0});
            } else {
                splitter_->insertWidget(0, paperScroll_);
                splitter_->insertWidget(1, toolsPanel_);
                if (leanPanel_) splitter_->insertWidget(2, leanPanel_);
                splitter_->setSizes(leanVis ? QList<int>{595, 325, 360} : QList<int>{955, 325, 0});
            }
        });
        hdr->addWidget(dockCombo_);
        outerLay->addLayout(hdr);

        // Scrollable tools body (SCOPED objectNames so child buttons NEVER inherit transparent bg!)
        auto* scroll = new QScrollArea();
        scroll->setObjectName("ToolsScroll");
        scroll->setWidgetResizable(true);
        scroll->setFrameShape(QFrame::NoFrame);
        auto* body = new QWidget();
        body->setObjectName("ToolsBody");
        auto* lay = new QVBoxLayout(body);
        lay->setSizeConstraint(QLayout::SetMinimumSize);
        lay->setContentsMargins(0, 2, 4, 8);
        lay->setSpacing(6);

        auto menuButton = [this](bool matrix, const QString& tip) {
            auto* button = makeBtn("", ICON_W, CTRL_H, tip);
            button->setAccessibleName(tip);
            QPixmap icon(72,72);
            icon.setDevicePixelRatio(4);
            icon.fill(Qt::transparent);
            QPainter p(&icon);
            p.setRenderHint(QPainter::Antialiasing);
            p.setPen(QPen(QColor("#334155"), 1.5, Qt::SolidLine, Qt::RoundCap));
            if (matrix) {
                for (int x : {2,16}) {
                    const int end = x == 2 ? 4 : 14;
                    p.drawLine(x,2,x,16);
                    p.drawLine(x,2,end,2);
                    p.drawLine(x,16,end,16);
                }
                p.setBrush(QColor("#334155"));
                for (int x : {6,12}) for (int y : {6,12})
                    p.drawEllipse(QPointF(x,y),1,1);
            } else {
                p.setFont(QFont("Cambria Math"));
                auto font = p.font();
                font.setPixelSize(15);
                font.setItalic(true);
                p.setFont(font);
                p.drawText(QRect(0,0,18,18), Qt::AlignCenter, "ƒx");
            }
            p.end();
            button->setIcon(QIcon(icon));
            button->setIconSize(QSize(18,18));
            return button;
        };
        auto* presetBtn = menuButton(false, "Hazır formüller");
        auto* presetMenu = new QMenu(presetBtn);
        struct PresetItem { const char* title; const char* latex; };
        const PresetItem presets[] = {
            {"İkinci Dereceden Kök", R"(x = \frac{-b \pm \sqrt{b^{2} - 4ac}}{2a})"},
            {"Belirli İntegral", R"(\int_{0}^{3} x^{2}\,dx)"},
            {"Taylor Serisi (e^x)", R"(e^{x} = \sum_{n=0}^{\infty} \frac{x^{n}}{n!})"},
            {"Gaussian İntegral", R"(\int_{-\infty}^{\infty} e^{-x^{2}}\,dx = \sqrt{\pi})"},
            {"3×3 Matris", R"(\begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix})"},
            {"Euler Özdeşliği", R"(e^{i\pi} + 1 = 0)"},
        };
        for (const auto& pr : presets) {
            presetMenu->addAction(QString::fromUtf8(pr.title), [this, ltx = pr.latex]() {
                rm_add_row_after(engine_, rm_active_row(engine_), ltx);
                clearCasBox();
                rebuildPaperRows();
            });
        }
        presetBtn->setMenu(presetMenu);

        auto* matBtn = menuButton(true, "Matris ekle");
        auto* matMenu = new QMenu(matBtn);
        for (int r = 2; r <= 4; ++r) {
            matMenu->addAction(QString("%1×%1 Parantezli ( )").arg(r), [this, r]() {
                rm_insert_tool(engine_, 5, "paren", r, r);
                refreshAfterEdit();
            });
        }
        matMenu->addSeparator();
        matMenu->addAction("2×2 Köşeli [ ]", [this]() {
            rm_insert_tool(engine_, 5, "bracket", 2, 2);
            refreshAfterEdit();
        });
        matMenu->addAction("2×2 Determinant | |", [this]() {
            rm_insert_tool(engine_, 5, "pipe", 2, 2);
            refreshAfterEdit();
        });
        matBtn->setMenu(matMenu);

        graphToggleBtn_ = makeBtn("Graph", BTN_W, CTRL_H, "Grafiği ayrı pencerede aç");
        graphToggleBtn_->setObjectName("RustMathGraphButton");
        if (parentWidget() && parentWidget()->property("mathSheetSharedPlot").toBool()) {
            embeddedPlot_ = new GraphWidget(engine_,settings_,this);
            embeddedPlot_->hide();
        } else connect(graphToggleBtn_, &QPushButton::clicked, this, [this]() {
            if (!graphWindow_) graphWindow_ = new GraphWindow(engine_, this, settings_);
            graphWindow_->refresh(darkMode_);
            if (graphWindow_->isMinimized())
                graphWindow_->setWindowState(graphWindow_->windowState() & ~Qt::WindowMinimized);
            graphWindow_->show();
            graphWindow_->raise();
            graphWindow_->activateWindow();
        });

        auto* insGrid = new QGridLayout();
        insGrid->setSpacing(4);
        insGrid->setContentsMargins(0, 0, 0, 0);
        int column=0;
        if (!equationsOnly_) {
            auto* noteBtn=makeBtn("Note", BTN_W, CTRL_H, "Yeni not satırı ekle");
            connect(noteBtn,&QPushButton::clicked,[this]() {
                rm_add_note_after(engine_,rm_active_row(engine_),"");
                clearCasBox();
                rebuildPaperRows();
            });
            insGrid->addWidget(noteBtn,0,column++);
        }
        insGrid->addWidget(presetBtn,0,column++);
        insGrid->addWidget(matBtn,0,column);
        if (equationsOnly_) {
            auto* calculate=makeBtn("Hesapla",BTN_W,CTRL_H,"Sayfadaki denklemleri hesapla (Ctrl+Enter)");
            calculate->setObjectName("RustMathCalculate");
            calculate->setAccessibleName("Hesapla");
            setBtnProp(calculate,"accent",true);
            connect(calculate,&QPushButton::clicked,this,[this] { refreshAfterEdit(); });
            insGrid->addWidget(calculate,0,column+1);
            auto* copy=makeBtn("Kopyala",BTN_W,CTRL_H,"Seçili denklemleri kopyala (Ctrl+C)");
            copy->setFocusPolicy(Qt::NoFocus);
            connect(copy,&QPushButton::clicked,this,[this]{ if (activeCanvas_) activeCanvas_->copyEquation(); });
            insGrid->addWidget(copy,0,4);
        }
        insGrid->addWidget(graphToggleBtn_, 0, 3);
        insGrid->setColumnStretch(4, 1);
        lay->addLayout(insGrid);

        // --- SEARCH + CATEGORY DROPDOWN + QUICK CATEGORY STRIP ---
        toolSearchEdit_ = new QLineEdit();
        toolSearchEdit_->setFixedHeight(CTRL_H);
        toolSearchEdit_->setPlaceholderText("Search math tools...");
        connect(toolSearchEdit_, &QLineEdit::textChanged, [this]() { rebuildToolGrid(); });


        auto* catRow = new QHBoxLayout();
        catRow->setSpacing(4);
        catCombo_ = new DatenburgCombo();
        catCombo_->setFixedSize(DROPDOWN_W, CTRL_H);
        if (equationsOnly_) catCombo_->setMinimumWidth(65);
        catCombo_->addItems({"Calculus", "Algebra", "Functions", "Matrices", "Symbols"});
        connect(catCombo_, QOverload<int>::of(&QComboBox::currentIndexChanged), [this](int idx) {
            currentCategory_ = idx;
            toolSearchEdit_->clear();
            updateQuickCatButtons();
            rebuildToolGrid();
        });
        catRow->addWidget(catCombo_);

        const char* quickIcons[5] = {"∫", "x/n", "sin", "[ ]", "π"};
        const char* quickTips[5] = {"Calculus", "Algebra", "Functions", "Matrices", "Symbols"};
        for (int i = 0; i < 5; ++i) {
            auto* qb = makeBtn(QString::fromUtf8(quickIcons[i]), 32, CTRL_H, quickTips[i]);
            connect(qb, &QPushButton::clicked, [this, i]() {
                currentCategory_ = i;
                catCombo_->setCurrentIndex(i);
                toolSearchEdit_->clear();
                updateQuickCatButtons();
                rebuildToolGrid();
            });
            if (equationsOnly_) qb->setMinimumWidth(21);
            quickCatBtns_.push_back(qb);
            catRow->addWidget(qb);
        }
        lay->addWidget(toolSearchEdit_);
        catRow->addStretch(1);
        lay->addLayout(catRow);
        updateQuickCatButtons();

        // --- FRAMED 4-COLUMN MATH NOTATION GRID (45px tall Qt 3D tiles) ---
        auto* gridFrame = new QFrame();
        gridFrame->setObjectName("ToolGridFrame");
        auto* gfLay = new QVBoxLayout(gridFrame);
        gfLay->setContentsMargins(5, 5, 5, 5);
        toolGridContainer_ = new QWidget();
        toolGridLayout_ = new QGridLayout(toolGridContainer_);
        toolGridLayout_->setSpacing(4);
        if (equationsOnly_) for (int col=0;col<4;++col) toolGridLayout_->setColumnStretch(col,1);
        toolGridLayout_->setContentsMargins(0, 0, 0, 0);
        gfLay->addWidget(toolGridContainer_);
        if (equationsOnly_) {
            precedingSection_=new worksheet_controls::SectionBody(gridFrame,settings_,"rustMath/sections/formulas/height",1200,216);
            lay->addWidget(precedingSection_);
        }
        else lay->addWidget(gridFrame);

        // --- AVAILABLE INPUTS (Variables: Numeric + Symbolic, strictly aligned!) ---
        auto* varsSecBody = new QWidget();
        auto* varsSecLay = new QVBoxLayout(varsSecBody);
        varsSecLay->setSizeConstraint(QLayout::SetMinimumSize);
        varsSecLay->setContentsMargins(0, 2, 0, 2);
        varsSecLay->setSpacing(4);

        // Inline Add Variable row (placed at top of Available inputs)
        auto* addVarRow = new QHBoxLayout();
        addVarRow->setSpacing(4);
        newVarNameEdit_ = new QLineEdit();
        newVarNameEdit_->setFixedSize(56, CTRL_H);
        newVarNameEdit_->setPlaceholderText("Ad (k)");
        newVarModeBtn_ = makeBtn("Num", 40, CTRL_H, "Sayısal / Sembolik değiştir");
        newVarModeBtn_->setObjectName("RustMathAddMode");
        connect(newVarModeBtn_, &QPushButton::clicked, [this]() {
            newVarSym_ = !newVarSym_;
            newVarModeBtn_->setText(newVarSym_ ? "Sym" : "Num");
            setBtnProp(newVarModeBtn_, "accent", newVarSym_);
            newVarValEdit_->setPlaceholderText(newVarSym_ ? "boş / ifade" : "Değer");
            if (newVarSym_ && newVarValEdit_->text() == "1") newVarValEdit_->clear();
        });
        newVarValEdit_ = new QLineEdit("1");
        newVarValEdit_->setFixedSize(STEPPER_W, CTRL_H);
        newVarValEdit_->setPlaceholderText("Değer");
        class AddVariableButton final : public QPushButton {
            void paintEvent(QPaintEvent* event) override {
                QPushButton::paintEvent(event);
                QPainter painter(this);
                painter.setRenderHint(QPainter::Antialiasing);
                painter.translate(QRectF(rect()).center());
                painter.setPen(QPen(Qt::white, 2.4, Qt::SolidLine, Qt::RoundCap));
                painter.drawLine(QPointF(-5, 0), QPointF(5, 0));
                painter.drawLine(QPointF(0, -5), QPointF(0, 5));
            }
        };
        auto* addVarBtn = equationsOnly_ ? new QPushButton() : new AddVariableButton();
        addVarBtn->setProperty("skipCustomButtonStyle", true);
        addVarBtn->setFixedSize(ICON_W, CTRL_H);
        addVarBtn->setToolTip("Yeni değişken ekle");
        addVarBtn->setAccessibleName(addVarBtn->toolTip());
        if (equationsOnly_) {
            addVarBtn->setObjectName("RustMathAddVariable");
            newVarValEdit_->setObjectName("RustMathVariableValue");
            newVarValEdit_->setMinimumWidth(70);
            newVarNameEdit_->setObjectName("RustMathVariableName");
            signIcon(addVarBtn,false,Qt::white);
            addVarBtn->setStyleSheet("QPushButton {padding:0;margin:0;}");
        } else applySubtleEmboss(addVarBtn);
        setBtnProp(addVarBtn, "green", true);
        connect(addVarBtn, &QPushButton::clicked, [this]() {
            QString nm = newVarNameEdit_->text().trimmed();
            if (nm.isEmpty()) return;
            QByteArray nb = nm.toUtf8();
            QByteArray vb = newVarValEdit_->text().trimmed().toUtf8();
            rm_var_add(engine_, nb.constData(), newVarSym_ ? 1 : 0, vb.constData());
            bool accepted = false;
            const int count = rm_var_count(engine_);
            for (int index = 0; index < count && !accepted; ++index)
                accepted = takeRustStr(rm_var_name(engine_, index)) == nm;
            if (!accepted) {
                newVarNameEdit_->setFocus();
                newVarNameEdit_->selectAll();
                QToolTip::showText(newVarNameEdit_->mapToGlobal(newVarNameEdit_->rect().bottomLeft()),
                    tr("'%1' matematiksel gösterim için ayrılmıştır. Başka bir ad seçin.").arg(nm),
                    newVarNameEdit_);
                return;
            }
            newVarNameEdit_->clear();
            if (newVarSym_) newVarValEdit_->clear();
            rebuildVariables();
            rebuildPaperRows();
        });
        auto* variableSymbols = makeBtn("θ", ICON_W, CTRL_H, "Değişken simgesi ekle");
        variableSymbols->setAccessibleName(variableSymbols->toolTip());
        auto* symbolMenu = new QMenu(variableSymbols);
        for (QChar symbol : QStringLiteral("αβγδεζηθικλμνξορσυφχψω")) {
            symbolMenu->addAction(QString(symbol), this, [this, symbol]() {
                newVarNameEdit_->selectAll();
                newVarNameEdit_->insert(QString(symbol));
                newVarNameEdit_->setFocus();
            });
        }
        connect(variableSymbols, &QPushButton::clicked, [variableSymbols, symbolMenu]() {
            symbolMenu->popup(variableSymbols->mapToGlobal(variableSymbols->rect().bottomLeft()));
        });
        addVarRow->addWidget(variableSymbols);
        addVarRow->addWidget(newVarNameEdit_);
        addVarRow->addWidget(newVarModeBtn_);
        addVarRow->addWidget(newVarValEdit_);
        addVarRow->addWidget(addVarBtn);
        addVarRow->addStretch(1);
        varsSecLay->addLayout(addVarRow);

        varsContainer_ = new QWidget();
        varsGridLayout_ = new QGridLayout(varsContainer_);
        varsGridLayout_->setSizeConstraint(QLayout::SetMinimumSize);
        varsGridLayout_->setContentsMargins(ICON_W + addVarRow->spacing(), 0, 0, 0);
        varsGridLayout_->setHorizontalSpacing(4);
        varsGridLayout_->setVerticalSpacing(4);
        varsSecLay->addWidget(varsContainer_);

        lay->addWidget(makeCollapsibleSection("Available inputs", true, varsSecBody));

        auto* engineering = new worksheet_controls::EngineeringPanel([this](const QString& formula) {
            rm_add_row_after(engine_,rm_active_row(engine_),formula.toUtf8().constData());
            clearCasBox();
            refreshAfterEdit();
        }, [] { return new DatenburgCombo(); });
        lay->addWidget(makeCollapsibleSection("Mühendislik", false, engineering));

        // --- PAPER (strict 2-col QGridLayout: Gap, Mode, Zoom) ---
        auto* paperSecBody = new QWidget();
        auto* pGrid = new QGridLayout(paperSecBody);
        pGrid->setContentsMargins(0, 2, 0, 2);
        pGrid->setHorizontalSpacing(8);
        pGrid->setVerticalSpacing(5);

        auto* gapLbl = new QLabel("Gap");
        gapLbl->setFixedWidth(50);
        gapLbl->setStyleSheet("color: #526378;");
        auto* gapCombo = new DatenburgCombo();
        gapCombo->setFixedSize(DROPDOWN_W, CTRL_H);
        gapCombo->addItems({"5 px", "10 px", "15 px"});
        connect(gapCombo, QOverload<int>::of(&QComboBox::currentIndexChanged), [this](int idx) {
            paperGap_ = (idx == 0) ? 5 : (idx == 1 ? 10 : 15);
            rebuildPaperRows();
        });

        auto* modeLbl = new QLabel("Mode");
        modeLbl->setFixedWidth(50);
        modeLbl->setStyleSheet("color: #526378;");
        auto* modeCombo = new DatenburgCombo();
        modeCombo->setFixedSize(DROPDOWN_W, CTRL_H);
        modeCombo->addItems({"Plain", "Grid"});
        if (equationsOnly_) {
            paperGrid_.pitch=18;
            paperGrid_.load(settings_,"rustMath/grid");
            gridMode_=settings_->value("rustMath/grid/enabled",false).toBool();
            modeCombo->setCurrentIndex(gridMode_ ? 1 : 0);
            auto* controls=worksheet_controls::gridControls(&paperGrid_,settings_,"rustMath/grid",
                [this]{ if (paperSurface_) updateGridRows(); });
            pGrid->addWidget(controls,4,0,1,3);
            controls->setVisible(gridMode_);
            connect(modeCombo,&QComboBox::currentIndexChanged,controls,[this,controls](int index){
                settings_->setValue("rustMath/grid/enabled",index==1);
                controls->setVisible(index==1);
            });
        }
        connect(modeCombo, QOverload<int>::of(&QComboBox::currentIndexChanged), [this](int idx) {
            gridMode_ = (idx == 1);
            paperSurface_->gridMode = gridMode_;
            updateGridRows();
        });

        auto* zoomLbl = new QLabel("Zoom");
        zoomLbl->setFixedWidth(50);
        zoomLbl->setStyleSheet("color: #526378;");
        auto* zoomStepper = new DatenburgStepper(STEPPER_W, 100.0, 10.0, 0, 70.0, 180.0, "%");
        zoomStepper->onChanged = [this](double pct) {
            zoom_ = static_cast<float>(pct / 100.0);
            refreshVariableNames();
            rebuildPaperRows();
        };

        pGrid->addWidget(gapLbl, 0, 0);
        pGrid->addWidget(gapCombo, 0, 1);
        pGrid->addWidget(modeLbl, 1, 0);
        pGrid->addWidget(modeCombo, 1, 1);
        pGrid->addWidget(zoomLbl, 2, 0);
        pGrid->addWidget(zoomStepper, 2, 1);
        if (equationsOnly_) {
            const QString key="rustMath/formulaPoints";
            formulaPoints_=qBound(6,settings_->value(key,18).toInt(),72);
            auto* points=new DatenburgStepper(STEPPER_W,formulaPoints_,1,0,6,72," pt");
            points->setAccessibleName("RustMath denklem puntosu");
            points->setToolTip(points->accessibleName());
            points->findChild<QLineEdit*>()->setAccessibleName(points->accessibleName());
            points->onChanged=[this,key](double size) {
                formulaPoints_=float(size);
                refreshVariableNames();
                settings_->setValue(key,qRound(size));
                rebuildPaperRows();
            };
            pGrid->addWidget(new QLabel("Punto"),3,0);
            pGrid->addWidget(points,3,1);
        }
        auto* digitsLbl = new QLabel("Basamak");
        digitsLbl->setStyleSheet("color: #526378;");
        auto* digitsCombo = new DatenburgCombo();
        digitsCombo->setFixedSize(DROPDOWN_W, CTRL_H);
        digitsCombo->addItem("Otomatik", 0);
        for (int digits : {3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 50})
            digitsCombo->addItem(QString::number(digits), digits);
        digitsCombo->setAccessibleName("Sonuç hassasiyeti");
        digitsCombo->setToolTip("Sonuçlarda gösterilen anlamlı basamak sayısı.\n"
                                "Yalnız gösterimi değiştirir; hesaplar tam değerle sürer.\n"
                                "15'ten fazlası yalnız kanıtlanabilen sonuçlarda gösterilir.");
        digitsCombo->setCurrentIndex(std::max(0, digitsCombo->findData(resultDigits())));
        connect(digitsCombo, &QComboBox::currentIndexChanged, this, [this, digitsCombo](int index) {
            const int digits = digitsCombo->itemData(index).toInt();
            preferences()->setValue("rustMath/resultDigits", digits);
            rm_set_result_digits(engine_, digits);
            refreshPaperContent();
        });
        pGrid->addWidget(digitsLbl, 5, 0);
        pGrid->addWidget(digitsCombo, 5, 1);
        pGrid->setColumnStretch(2, 1);
        lay->addWidget(makeCollapsibleSection("Paper", true, paperSecBody));

        // --- CAS (Symbolic) — collapsed by default ---
        auto* casBody = new QWidget();
        auto* casLay = new QVBoxLayout(casBody);
        casLay->setContentsMargins(0, 2, 0, 2);
        casLay->setSpacing(5);

        auto* casOpts = new QGridLayout();
        casOpts->setContentsMargins(0, 0, 0, 0);
        casOpts->setHorizontalSpacing(4);
        casOpts->setVerticalSpacing(4);
        casVarEdit_ = new QLineEdit("x");
        casVarEdit_->setFixedSize(44, CTRL_H);
        casVarEdit_->setToolTip("Hedef değişken (ör. x, t, y)");
        casPointEdit_ = new QLineEdit("0");
        casPointEdit_->setFixedSize(50, CTRL_H);
        casPointEdit_->setToolTip("Limit / Taylor / ODE başlangıç noktası (ör. 0, inf, -inf, pi)");
        auto* casOrderStepper = new DatenburgStepper(72, 5.0, 1.0, 0, 1.0, 12.0, "");
        casOrderStepper->setToolTip("Taylor / Laurent açılım derecesi");
        casOrderStepper->onChanged = [this](double v) { casOrder_ = std::clamp(qRound(v), 1, 12); };
        casAssumeCombo_ = new DatenburgCombo();
        casAssumeCombo_->setFixedSize(96, CTRL_H);
        casAssumeCombo_->setToolTip("Sembolik varsayım");
        casAssumeCombo_->addItems({"Varsayım yok", "x > 0", "x ≥ 0", "x ∈ ℝ", "n ∈ ℤ"});
        casOpts->addWidget(casVarEdit_, 0, 0);
        casOpts->addWidget(casPointEdit_, 0, 1);
        casOpts->addWidget(casOrderStepper, 0, 2);
        casOpts->addWidget(casAssumeCombo_, 0, 3);
        casOpts->setColumnStretch(4, 1);
        casLay->addLayout(casOpts);

        auto* casGrid = new QGridLayout();
        casGrid->setContentsMargins(0, 0, 0, 0);
        casGrid->setSpacing(4);
        struct CasAction { const char* label; int32_t id; };
        const CasAction casOps[] = {
            {"Simplify", 0}, {"d/dx", 1}, {"∫ dx", 2},
            {"Solve", 3}, {"Limit", 4}, {"Taylor", 5},
            {"Steps d/dx", 6}, {"Steps Simp", 7}, {"∇ Grad", 8},
            {"Roots", 9}, {"Factor", 10}, {"Expand", 11},
            {"Partial Frac", 12}, {"Verify Steps", 13}, {"Inequality", 14},
            {"Laurent", 15}, {"Hessian", 16}, {"Laplacian", 17},
            {"Matrix Info", 18}, {"ODE RK45", 19}, {"Interval", 20},
            {"Jacobian", 21}, {"Div / Curl", 22}, {"Ayrıştır", 23},
            {"İstatistik", 24},
            {"Tek Kesir", 25}, {"Dif. Denklem", 26}, {"Dif. Seri", 27},
            {"Kısmi Dif.", 28}, {"Laplace", 29}, {"Ters Laplace", 30},
            {"Fourier", 31}, {"Ters Fourier", 32}, {"Z", 33},
            {"Ters Z", 34}, {"Mellin", 35}, {"Hankel", 36},
            {"Kapalı Form", 37}, {"Matris", 38}, {"Küme", 39},
            {"30 Basamak", 40}, {"Otomatik", 41},
        };
        int ci = 0;
        for (const auto& op : casOps) {
            auto* b = makeBtn(QString::fromUtf8(op.label), STEPPER_W, CTRL_H);
            if (op.id == 41) {
                b->setObjectName("RustMathUniversalSolve");
                b->setToolTip("İşlemi otomatik seç, sonucu ve denetim adımlarını göster");
            }
            connect(b, &QPushButton::clicked, [this, id = op.id]() {
                char* outMath = nullptr;
                char* outSteps = nullptr;
                QByteArray vb = casVarEdit_ ? casVarEdit_->text().trimmed().toUtf8() : QByteArray("x");
                QByteArray pb = casPointEdit_ ? casPointEdit_->text().trimmed().toUtf8() : QByteArray("0");
                int assume = casAssumeCombo_ ? casAssumeCombo_->currentIndex() : 0;
                casTitle_ = takeRustStr(rm_cas_math_with_options(
                    engine_, id, vb.constData(), pb.constData(), casOrder_, assume, &outMath, &outSteps));
                casMath_ = takeRustStr(outMath);
                casSteps_ = takeRustStr(outSteps);
                rebuildPaperRows();
            });
            casGrid->addWidget(b, ci / 3, ci % 3);
            ++ci;
        }
        casLay->addLayout(casGrid);
        lay->addWidget(makeCollapsibleSection("CAS (Symbolic)", false, casBody));

        // --- CODE & EXPORT — collapsed by default ---
        auto* expBody = new QWidget();
        auto* expLay = new QVBoxLayout(expBody);
        expLay->setContentsMargins(0, 2, 0, 2);
        expLay->setSpacing(4);

        auto* expRow = new QHBoxLayout();
        expRow->setSpacing(4);
        exportLangCombo_ = new DatenburgCombo();
        exportLangCombo_->setObjectName("RustMathExportFormat");
        exportLangCombo_->setFixedSize(175, CTRL_H);
        exportLangCombo_->addItems({"Rust", "Python", "LaTeX", "Typst", "AsciiMath", "MathML", "OMML", "Word HTML", "MATLAB", "C++", "SymPy", "Excel"});
        // Preserve the engine's export IDs when a host omits a format.
        for (int i = 0; i < exportLangCombo_->count(); ++i)
            exportLangCombo_->setItemData(i, i);
        if (equationsOnly_) exportLangCombo_->removeItem(exportLangCombo_->findText("LaTeX"));
        connect(exportLangCombo_, QOverload<int>::of(&QComboBox::currentIndexChanged), [this]() { refreshExportPreview(); });
        auto* expCopyBtn = makeBtn("Copy", BTN_W, CTRL_H);
        setBtnProp(expCopyBtn, "accent", true);
        connect(expCopyBtn, &QPushButton::clicked, [this]() {
            QApplication::clipboard()->setText(exportPreviewEdit_->toPlainText());
            setStatus("Panoya kopyalandı");
        });
        expRow->addWidget(exportLangCombo_);
        expRow->addWidget(expCopyBtn);
        expRow->addStretch(1);
        expLay->addLayout(expRow);

        exportPreviewEdit_ = new QPlainTextEdit();
        exportPreviewEdit_->setObjectName("RustMathExportPreview");
        exportPreviewEdit_->setReadOnly(true);
        exportPreviewEdit_->setFixedHeight(64);
        expLay->addWidget(exportPreviewEdit_);

        auto* fileRow = new QHBoxLayout();
        fileRow->setSpacing(4);
        const char* fileLabels[3] = {"SVG", "PNG", "PDF"};
        for (int fk = 0; fk < 3; ++fk) {
            auto* fb = makeBtn(fileLabels[fk], BTN_W, CTRL_H);
            connect(fb, &QPushButton::clicked, [this, fk]() {
                const QString ext = QStringList{"svg", "png", "pdf"}.at(fk);
                QFileDialog picker(this, "Denklemi dışa aktar");
                picker.setAcceptMode(QFileDialog::AcceptSave);
                picker.setDefaultSuffix(ext);
                picker.setNameFilter(ext.toUpper() + " (*." + ext + ")");
                picker.selectFile("denklem." + ext);
                if (picker.exec() != QDialog::Accepted || picker.selectedFiles().isEmpty()) return;
                const auto path = picker.selectedFiles().first();
                QByteArray bytes;
                const auto error = takeRustStr(rm_render_export(engine_, fk,
                    [](void* target, const uint8_t* chunk, size_t size) {
                        static_cast<QByteArray*>(target)->append(reinterpret_cast<const char*>(chunk), size);
                    }, &bytes));
                if (!error.isEmpty() || bytes.isEmpty()) {
                    setStatus(error.isEmpty() ? QString("Denklem oluşturulamadı.") : error);
                    return;
                }
                QSaveFile file(path);
                if (!file.open(QIODevice::WriteOnly) || file.write(bytes) != bytes.size() || !file.commit()) {
                    setStatus(file.errorString());
                    return;
                }
                setStatus(QFileInfo(path).fileName() + " kaydedildi");
            });
            fileRow->addWidget(fb);
        }
        fileRow->addStretch(1);
        expLay->addLayout(fileRow);

        auto* nbRow = new QHBoxLayout();
        nbRow->setSpacing(4);
        auto* saveNbBtn = makeBtn("Kaydet", BTN_W, CTRL_H, "Defteri .rustmath olarak kaydet");
        connect(saveNbBtn, &QPushButton::clicked, [this]() {
            QString path = QFileDialog::getSaveFileName(this, "Defteri Kaydet", "", "RustMath Notebook (*.rustmath)");
            if (!path.isEmpty()) {
                QByteArray pb = path.toUtf8();
                setStatus(takeRustStr(rm_notebook_save_json(engine_, pb.constData())));
            }
        });
        auto* openNbBtn = makeBtn("Aç", BTN_W, CTRL_H, "Defter (.rustmath) yükle");
        connect(openNbBtn, &QPushButton::clicked, [this]() {
            QString path = QFileDialog::getOpenFileName(this, "Defter Aç", "", "RustMath Notebook (*.rustmath);;JSON (*.json)");
            if (!path.isEmpty()) {
                QByteArray pb = path.toUtf8();
                if (rm_notebook_load_json(engine_, pb.constData()) != 0) {
                    rebuildTabs();
                    rebuildVariables();
                    rebuildPaperRows();
                    setStatus("Defter yüklendi: " + path);
                } else {
                    setStatus("Defter yüklenemedi: dosya okunamıyor veya bir RustMath defteri değil.");
                }
            }
        });
        nbRow->addWidget(saveNbBtn);
        nbRow->addWidget(openNbBtn);
        nbRow->addStretch(1);
        expLay->addLayout(nbRow);

        lay->addWidget(makeCollapsibleSection("Code & Export", false, expBody));

        if (!equationsOnly_) {
            // --- LATEX SOURCE — collapsed by default ---
            auto* ltxBody = new QWidget();
            auto* ltxLay = new QVBoxLayout(ltxBody);
            ltxLay->setContentsMargins(0, 2, 0, 2);
            latexSourceEdit_ = new QPlainTextEdit();
            latexSourceEdit_->setObjectName("RustMathLatexSource");
            latexSourceEdit_->setFixedHeight(64);
            connect(latexSourceEdit_, &QPlainTextEdit::textChanged, [this]() {
                if (updatingLatexEdit_) return;
                QByteArray b = latexSourceEdit_->toPlainText().toUtf8();
                rm_set_row_latex(engine_, rm_active_row(engine_), b.constData());
                rebuildPaperRows(false);
                refreshExportPreview();
            });
            ltxLay->addWidget(latexSourceEdit_);
            lay->addWidget(makeCollapsibleSection("LaTeX Source", false, ltxBody));
        }

        lay->addStretch(1);
        scroll->setWidget(body);
        outerLay->addWidget(scroll, 1);
        return panel;
    }

    QScrollArea* buildPaperDesk() {
        auto* scroll = new QScrollArea();
        scroll->setObjectName("DeskScroll");
        scroll->setWidgetResizable(true);
        scroll->setFrameShape(QFrame::NoFrame);

        auto* desk = new QWidget();
        desk->setObjectName("DeskContainer");
        auto* deskLay = new QVBoxLayout(desk);
        deskLay->setContentsMargins(18, 14, 18, 18);
        if (!equationsOnly_) deskLay->setAlignment(Qt::AlignTop | Qt::AlignLeft);

        paperSurface_ = new PaperSurface();
        if (equationsOnly_) {
            paperSurface_->grid=&paperGrid_;
            paperSurface_->gridMode=gridMode_;
        }
        paperSurface_->setMinimumWidth(520);
        paperSurface_->setMaximumWidth(920);
        paperSurface_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::MinimumExpanding);

        paperRowsLayout_ = new QVBoxLayout(paperSurface_);
        paperRowsLayout_->setContentsMargins(20, 16, 20, 20);
        paperRowsLayout_->setSpacing(0);
        paperRowsLayout_->setAlignment(Qt::AlignTop);

        deskLay->addWidget(paperSurface_,0,equationsOnly_ ? Qt::Alignment(Qt::AlignHCenter) : Qt::Alignment());
        scroll->setWidget(desk);
        return scroll;
    }

    QFrame* buildLeanPanel() {
        auto* panel = new QFrame();
        panel->setObjectName("LeanPanel");
        panel->setMinimumWidth(240);
        panel->setMaximumWidth(800);

        auto* lay = new QVBoxLayout(panel);
        lay->setContentsMargins(12, 10, 12, 10);
        lay->setSpacing(8);

        // Header: "Lean 4 Teorem & Doğrulama" + active row badge
        auto* hdr = new QHBoxLayout();
        hdr->setSpacing(6);
        auto* titleLbl = new QLabel("Lean 4 Teorem & Doğrulama");
        titleLbl->setStyleSheet("font-size: 10.5pt; font-weight: 600; color: #4F46E5; background: transparent;");
        hdr->addWidget(titleLbl);
        hdr->addStretch(1);
        leanRowBadgeLabel_ = new QLabel("Satır 1");
        leanRowBadgeLabel_->setStyleSheet("font-size: 8.5pt; color: #64748B; background: #EEF2FF; border: 1px solid #C7D2FE; border-radius: 3px; padding: 1px 6px;");
        hdr->addWidget(leanRowBadgeLabel_);
        lay->addLayout(hdr);

        // Action buttons right underneath the title in the right column
        leanRunBtn_ = makeBtn("▶ Lean ile Doğrula", 0, CTRL_H + 3, "Kodu yerel Lean 4 / Mathlib derleyicisiyle arka planda doğrula");
        leanRunBtn_->setMinimumWidth(140);
        leanRunBtn_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
        setBtnProp(leanRunBtn_, "accent", true);
        lay->addWidget(leanRunBtn_);

        auto* secBtnRow = new QHBoxLayout();
        secBtnRow->setSpacing(6);
        leanCalcBtn_ = makeBtn("Adım → calc", 0, CTRL_H, "Sembolik çözüm adımlarından Lean 4 calc ispatı üret");
        leanRefreshBtn_ = makeBtn("Yenile", 0, CTRL_H, "Denklemden Lean 4 kodunu yeniden üret");
        leanCopyBtn_ = makeBtn("Kopyala", 0, CTRL_H, "Lean 4 kodunu panoya kopyala");
        leanCalcBtn_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
        leanRefreshBtn_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
        leanCopyBtn_->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
        secBtnRow->addWidget(leanCalcBtn_);
        secBtnRow->addWidget(leanRefreshBtn_);
        secBtnRow->addWidget(leanCopyBtn_);
        lay->addLayout(secBtnRow);

        // Lean 4 code editor
        auto* codeLbl = new QLabel("Lean 4 Kodu");
        codeLbl->setStyleSheet("font-size: 9pt; color: #526378; background: transparent;");
        auto* codeRow = new QHBoxLayout();
        codeRow->addWidget(codeLbl,1);
        auto* fontButton = makeBtn("Aa", 36, CTRL_H, "Kod yazı tipi");
        codeRow->addWidget(fontButton);
        lay->addLayout(codeRow);

        leanCodeEdit_ = new QPlainTextEdit();
        leanCodeEdit_->setObjectName("RustMathLeanCode");
        leanCodeEdit_->setMinimumHeight(200);
        leanCodeEdit_->setStyleSheet(
            "QPlainTextEdit { "
            "background: #FFFFFF; color: #0F172A; border: 1px solid #CBD5E1; border-radius: 4px; padding: 6px; }");
        QFont codeFont("Consolas");
        codeFont.setPointSizeF(9.5);
        leanCodeEdit_->setFont(codeFont);
        lean_editor::install(leanCodeEdit_,fontButton,settings_,true);
        connect(leanCodeEdit_, &QPlainTextEdit::textChanged, [this]() {
            if (updatingLeanEdit_) return;
            int row = rm_active_row(engine_);
            QByteArray b = leanCodeEdit_->toPlainText().toUtf8();
            rm_set_row_lean_code(engine_, row, b.constData());
        });
        lay->addWidget(leanCodeEdit_, 3);

        // Verification output / diagnostics area
        auto* outHdr = new QLabel("Doğrulama Sonucu");
        outHdr->setStyleSheet("font-size: 9pt; color: #526378; background: transparent;");
        lay->addWidget(outHdr);

        auto* outScroll = new QScrollArea();
        outScroll->setWidgetResizable(true);
        outScroll->setFrameShape(QFrame::NoFrame);
        outScroll->setMinimumHeight(110);
        outScroll->setStyleSheet(
            "QScrollArea { background: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 4px; }");

        auto* outInner = new QWidget();
        outInner->setStyleSheet("background: #FFFFFF;");
        auto* outLay = new QVBoxLayout(outInner);
        outLay->setContentsMargins(8, 8, 8, 8);
        outLay->setAlignment(Qt::AlignTop);

        leanStatusLabel_ = new QLabel("Doğrulamak için '▶ Lean ile Doğrula' butonuna tıklayın.");
        leanStatusLabel_->setWordWrap(true);
        leanStatusLabel_->setTextInteractionFlags(Qt::TextSelectableByMouse);
        leanStatusLabel_->setStyleSheet("font-family: 'Consolas'; font-size: 9pt; color: #64748B; background: transparent;");
        outLay->addWidget(leanStatusLabel_);

        outScroll->setWidget(outInner);
        lay->addWidget(outScroll, 2);

        // Connect Lean 4 panel buttons
        connect(leanCopyBtn_, &QPushButton::clicked, [this]() {
            if (leanCodeEdit_) {
                QApplication::clipboard()->setText(leanCodeEdit_->toPlainText());
                setStatus("Lean 4 kodu kopyalandı");
            }
        });
        connect(leanRefreshBtn_, &QPushButton::clicked, [this]() {
            int row = rm_active_row(engine_);
            rm_refresh_row_lean_code(engine_, row);
            rebuildPaperRows(false);
        });
        connect(leanCalcBtn_, &QPushButton::clicked, [this]() {
            int row = rm_active_row(engine_);
            rm_row_lean_steps_calc(engine_, row);
            rebuildPaperRows(false);
        });
        connect(leanRunBtn_, &QPushButton::clicked, [this]() {
            int row = rm_active_row(engine_);
            if (rm_start_lean_verify(engine_, row) != 0) {
                if (leanPollTimer_ && !leanPollTimer_->isActive()) {
                    leanPollTimer_->start();
                }
                rebuildPaperRows(false);
            }
        });

        return panel;
    }

    void syncLeanPanel() {
        if (!leanPanel_ || equationsOnly_) return;
        bool isLeanSheet = rm_sheet_is_lean(engine_, rm_active_sheet(engine_)) != 0;
        bool wasVisible = leanPanel_->isVisible();
        leanPanel_->setVisible(isLeanSheet);

        if (isLeanSheet && !wasVisible && splitter_) {
            int total = std::max(900, splitter_->width());
            int toolsW = std::clamp(toolsPanel_ ? toolsPanel_->width() : 325, 240, 720);
            int leanW = std::clamp(lastLeanPanelWidth_, 240, 800);
            int paperW = std::max(260, total - toolsW - leanW);
            splitter_->setSizes(dockLeft_ ? QList<int>{toolsW, paperW, leanW}
                                          : QList<int>{paperW, toolsW, leanW});
        } else if (!isLeanSheet && wasVisible && splitter_) {
            if (leanPanel_->width() >= 240) {
                lastLeanPanelWidth_ = leanPanel_->width();
            }
            int total = std::max(900, splitter_->width());
            int toolsW = std::clamp(toolsPanel_ ? toolsPanel_->width() : 325, 240, 720);
            int paperW = std::max(300, total - toolsW);
            splitter_->setSizes(dockLeft_ ? QList<int>{toolsW, paperW, 0}
                                          : QList<int>{paperW, toolsW, 0});
        }

        if (!isLeanSheet) return;

        // Pre-warm the persistent Lean 4 / Mathlib LSP server in the background once
        rm_warmup_lean_server();

        int active = rm_active_row(engine_);
        bool isNote = rm_row_is_note(engine_, active) != 0;
        bool verifying = rm_is_lean_verifying(engine_) != 0;

        if (leanRowBadgeLabel_) {
            leanRowBadgeLabel_->setText(QString("Satır %1").arg(active + 1));
        }

        if (leanCodeEdit_) {
            QString desired = isNote ? QString() : takeRustStr(rm_row_lean_code(engine_, active));
            if (leanCodeEdit_->toPlainText() != desired) {
                updatingLeanEdit_ = true;
                leanCodeEdit_->setPlainText(desired);
                updatingLeanEdit_ = false;
            }
            leanCodeEdit_->setEnabled(!isNote);
        }

        if (leanRunBtn_) {
            leanRunBtn_->setEnabled(!isNote && !verifying);
            leanRunBtn_->setText(verifying ? "⏳ Doğrulanıyor..." : "▶ Lean ile Doğrula");
        }
        if (leanCalcBtn_) leanCalcBtn_->setEnabled(!isNote);
        if (leanRefreshBtn_) leanRefreshBtn_->setEnabled(!isNote);
        if (leanCopyBtn_) leanCopyBtn_->setEnabled(!isNote);

        if (leanStatusLabel_) {
            if (isNote) {
                leanStatusLabel_->setStyleSheet("font-family: 'Consolas'; font-size: 9pt; color: #64748B; background: transparent;");
                leanStatusLabel_->setText("Not satırı seçili. Lean 4 doğrulaması için bir denklem satırı seçin.");
            } else if (verifying) {
                leanStatusLabel_->setStyleSheet("font-family: 'Consolas'; font-size: 9pt; color: #4F46E5; background: transparent;");
                leanStatusLabel_->setText("⏳ Lean 4 / Mathlib ile doğrulanıyor...\n(Arayüz donmadan arka planda çalışıyor)");
            } else {
                int32_t st = 0;
                char* raw = rm_row_lean_result(engine_, active, &st);
                if (raw) {
                    QString msg = takeRustStr(raw);
                    QString col = (st == 1) ? "#166534" : (st == 2 ? "#DC2626" : "#2563EB");
                    leanStatusLabel_->setStyleSheet(QString("font-family: 'Consolas'; font-size: 9pt; color: %1; background: transparent;").arg(col));
                    leanStatusLabel_->setText(msg);
                } else {
                    leanStatusLabel_->setStyleSheet("font-family: 'Consolas'; font-size: 9pt; color: #64748B; background: transparent;");
                    leanStatusLabel_->setText("Doğrulamak için '▶ Lean ile Doğrula' butonuna tıklayın.");
                }
            }
        }
    }

    QWidget* buildBottomBar() {
        auto* bar = new QFrame();
        bar->setObjectName("BottomBar");
        bar->setFixedHeight(30);

        auto* lay = new QHBoxLayout(bar);
        lay->setContentsMargins(8, 2, 10, 2);
        lay->setSpacing(4);

        sheetTabBar_ = new QTabBar();
        sheetTabBar_->setDrawBase(false);
        sheetTabBar_->setExpanding(false);
        sheetTabBar_->setContextMenuPolicy(Qt::CustomContextMenu);
        connect(sheetTabBar_, &QTabBar::currentChanged, [this](int idx) {
            if (idx >= 0 && idx < rm_sheet_count(engine_) && idx != rm_active_sheet(engine_)) {
                rm_set_active_sheet(engine_, idx);
                clearCasBox();
                rebuildVariables();
                rebuildPaperRows();
            }
        });
        auto renameTab = [this](int idx) {
            if (idx < 0 || idx >= rm_sheet_count(engine_)) return;
            QString cur = takeRustStr(rm_sheet_name(engine_, idx));
            bool ok = false;
            QString next = QInputDialog::getText(this, "Sayfayı Yeniden Adlandır", "Sayfa adı:", QLineEdit::Normal, cur, &ok).trimmed();
            if (ok && !next.isEmpty()) {
                QByteArray nb = next.toUtf8();
                rm_set_sheet_name(engine_, idx, nb.constData());
                rebuildTabs();
            }
        };
        connect(sheetTabBar_, &QTabBar::tabBarDoubleClicked, renameTab);
        connect(sheetTabBar_, &QWidget::customContextMenuRequested, [this, renameTab](QPoint pos) {
            int idx = sheetTabBar_->tabAt(pos);
            if (idx < 0) return;
            QMenu menu(this);
            menu.addAction("Yeniden Adlandır", [renameTab, idx]() { renameTab(idx); });
            menu.addAction("Sayfayı Çoğalt", [this, idx]() {
                if (rm_duplicate_sheet(engine_, idx) >= 0) {
                    clearCasBox();
                    rebuildTabs();
                    rebuildVariables();
                    rebuildPaperRows();
                }
            });
            bool isLean = rm_sheet_is_lean(engine_, idx) != 0;
            if (!equationsOnly_) menu.addAction(isLean ? "Standart Calculus Moduna Geç" : "Lean 4 Moduna Geç", [this, idx, isLean]() {
                rm_set_sheet_lean(engine_, idx, isLean ? 0 : 1);
                rm_set_active_sheet(engine_, idx);
                rebuildTabs();
                rebuildPaperRows();
            });
            if (rm_sheet_count(engine_) > 1) {
                menu.addSeparator();
                menu.addAction("Sayfayı Sil", [this, idx]() {
                    const QString name = sheetTabBar_->tabText(idx);
                    if (QMessageBox::question(this, "Sayfayı Sil",
                            QString("\"%1\" sayfası ve içindeki her şey silinsin mi? Bu işlem geri alınamaz.").arg(name),
                            QMessageBox::Yes | QMessageBox::No, QMessageBox::No) != QMessageBox::Yes) return;
                    if (rm_delete_sheet(engine_, idx) != 0) {
                        clearCasBox();
                        rebuildTabs();
                        rebuildVariables();
                        rebuildPaperRows();
                    }
                });
            }
            menu.exec(sheetTabBar_->mapToGlobal(pos));
        });
        lay->addWidget(sheetTabBar_);

        auto* plusBtn = new QPushButton("+");
        plusBtn->setObjectName("PlusTabBtn");
        plusBtn->setProperty("skipCustomButtonStyle", true);
        plusBtn->setFixedSize(22, 22);
        plusBtn->setToolTip("Yeni sayfa ekle");
        signIcon(plusBtn,false);
        connect(plusBtn, &QPushButton::clicked, [this]() {
            rm_add_sheet(engine_, 0);
            clearCasBox();
            rebuildTabs();
            rebuildVariables();
            rebuildPaperRows();
        });
        lay->addWidget(plusBtn);

        auto* plusLeanBtn = makeBtn("+ Lean", 50, 22, "Yeni Lean 4 teorem sayfası ekle");
        connect(plusLeanBtn, &QPushButton::clicked, [this]() {
            rm_add_sheet(engine_, 1);
            clearCasBox();
            rebuildTabs();
            rebuildVariables();
            rebuildPaperRows();
        });
        plusLeanBtn->setHidden(equationsOnly_);
        lay->addWidget(plusLeanBtn);

        lay->addStretch(1);
        statusLabel_ = new QLabel("");
        statusLabel_->setStyleSheet("color: #166534; font-size: 9pt;");
        lay->addWidget(statusLabel_);
        return bar;
    }

    void setStatus(const QString& msg) {
        if (!statusLabel_) return;
        statusLabel_->setText(msg);
        QTimer::singleShot(3000, this, [this, msg]() {
            if (statusLabel_ && statusLabel_->text() == msg) statusLabel_->clear();
        });
    }

    void clearCasBox() {
        casTitle_.clear();
        casMath_.clear();
        casSteps_.clear();
    }

    void updateQuickCatButtons() {
        for (int i = 0; i < static_cast<int>(quickCatBtns_.size()); ++i) {
            bool sel = (i == currentCategory_) && toolSearchEdit_->text().trimmed().isEmpty();
            quickCatBtns_[i]->setProperty("accent", sel);
            quickCatBtns_[i]->style()->unpolish(quickCatBtns_[i]);
            quickCatBtns_[i]->style()->polish(quickCatBtns_[i]);
        }
    }

    void rebuildTabs() {
        sheetTabBar_->blockSignals(true);
        while (sheetTabBar_->count() > 0) sheetTabBar_->removeTab(0);
        int n = rm_sheet_count(engine_);
        for (int i = 0; i < n; ++i) {
            sheetTabBar_->addTab(takeRustStr(rm_sheet_name(engine_, i)));
        }
        sheetTabBar_->setCurrentIndex(rm_active_sheet(engine_));
        sheetTabBar_->blockSignals(false);
    }

    void rebuildToolGrid() {
        while (QLayoutItem* item = toolGridLayout_->takeAt(0)) {
            if (QWidget* w = item->widget()) {
                w->hide();
                w->deleteLater();
            }
            delete item;
        }

        QString q = toolSearchEdit_->text().trimmed().toLower();
        std::vector<const ToolDef*> items;
        if (q.isEmpty()) {
            for (const auto& t : categoryTools(currentCategory_)) items.push_back(&t);
        } else {
            for (int c = 0; c < 5; ++c) {
                for (const auto& t : categoryTools(c)) {
                    if (QString::fromUtf8(t.tip).toLower().contains(q) ||
                        QString::fromUtf8(t.keywords).toLower().contains(q)) {
                        items.push_back(&t);
                    }
                }
            }
        }

        qreal dpr = std::max<qreal>(1.0, devicePixelRatioF());
        float renderScale = static_cast<float>(std::clamp(dpr * 2.0, 2.0, 4.0));

        const int cols = 4;
        for (int i = 0; i < static_cast<int>(items.size()); ++i) {
            const ToolDef* spec = items[i];
            auto* tile = new QPushButton();
            tile->setProperty("skipCustomButtonStyle", true);
            tile->setFixedHeight(TILE_H);
            tile->setMinimumWidth(equationsOnly_ ? 40 : 56);
            tile->setToolTip(QString::fromUtf8(spec->tip));
            applySubtleEmboss(tile);

            RmImage img = rm_render_math_tile(spec->preview, spec->font_px, 58.0f, 42.5f, renderScale, darkMode_ ? 1 : 0);
            QPixmap pm = imageToPixmap(img, renderScale);
            if (!pm.isNull()) {
                tile->setIcon(QIcon(pm));
                tile->setIconSize(QSize(static_cast<int>(std::ceil(img.logical_w)),
                                        static_cast<int>(std::ceil(img.logical_h))));
            }
            rm_free_image(img);

            connect(tile, &QPushButton::clicked, [this, spec]() {
                rm_insert_tool(engine_, spec->kind, spec->arg, spec->p1, spec->p2);
                refreshAfterEdit();
            });
            toolGridLayout_->addWidget(tile, i / cols, i % cols);
        }
    }

    float paperFontPx() const {
        return equationsOnly_ ? formulaPoints_ * (96.f/72.f) * zoom_
                              : std::clamp(rustmath_ui::FormulaFontPx * zoom_, 15.0f, 44.0f);
    }

    void refreshVariableNames() {
        const float scale = std::clamp(float(devicePixelRatioF() * 2), 2.f, 4.f);
        for (int i = 0; i < varsGridLayout_->count(); ++i) {
            auto* button = qobject_cast<QPushButton*>(varsGridLayout_->itemAt(i)->widget());
            if (!button || button->objectName() != "RustMathInsertVariable") continue;
            const QString name = button->property("variableName").toString();
            auto img = rm_render_input_name(engine_, name.toUtf8().constData(), paperFontPx(),
                                            button->width()-5, CTRL_H-5, scale, darkMode_);
            auto pm = imageToPixmap(img, scale);
            rm_free_image(img);
            if (!pm.isNull() && button->property("symbolic").toBool()) {
                QPainter painter(&pm);
                painter.setCompositionMode(QPainter::CompositionMode_SourceIn);
                painter.fillRect(pm.rect(), QColor("#2563EB"));
            }
            button->setText(pm.isNull() ? name : QString());
            button->setIcon(QIcon(pm));
            button->setIconSize(pm.deviceIndependentSize().toSize());
        }
    }

    void rebuildVariables() {
        while (QLayoutItem* item = varsGridLayout_->takeAt(0)) {
            if (QWidget* w = item->widget()) {
                w->hide();
                w->deleteLater();
            }
            delete item;
        }

        int count = rm_var_count(engine_);
        int gridRow = 0;
        for (int i = 0; i < count; ++i) {
            QString name = takeRustStr(rm_var_name(engine_, i));
            QByteArray nb = name.toUtf8();
            bool isSym = rm_var_is_symbolic(engine_, nb.constData()) != 0;

            auto* nameButton = new QPushButton(name);
            nameButton->setProperty("variableName", name);
            nameButton->setProperty("symbolic", isSym);
            nameButton->setObjectName("RustMathInsertVariable");
            nameButton->setProperty("skipCustomButtonStyle", true);
            nameButton->setFixedSize(newVarNameEdit_->width(), CTRL_H);
            nameButton->setCursor(Qt::PointingHandCursor);
            nameButton->setToolTip(QString("%1 değişkenini denkleme ekle").arg(name));
            nameButton->setAccessibleName(nameButton->toolTip());
            nameButton->setStyleSheet(QStringLiteral(
                "QPushButton { color: %1; text-align: left; padding: 0; background: transparent; "
                "border: 1px solid transparent; border-radius: 3px; }"
                "QPushButton:hover { background: #DBEAFE; }"
                "QPushButton:focus { border-color: #2E66B8; }"
                "QPushButton:pressed { background: #BFDBFE; }").arg(isSym ? "#2563EB" : "#102A43"));
            connect(nameButton, &QPushButton::clicked, this, [this, nb]() {
                rm_insert_var_name(engine_, nb.constData());
                refreshAfterEdit();
            });

            auto* modeBtn = makeBtn(isSym ? "Sym" : "Num", 40, CTRL_H, "Sayısal / Sembolik değiştir");
            modeBtn->setObjectName("RustMathVariableMode");
            modeBtn->setProperty("variableName", name);
            setBtnProp(modeBtn, "accent", isSym);
            connect(modeBtn, &QPushButton::clicked, [this, name]() {
                QByteArray b = name.toUtf8();
                rm_var_toggle_mode(engine_, b.constData());
                rebuildVariables();
                rebuildPaperRows();
            });

            QWidget* valWidget = nullptr;
            QSlider* numSlider = nullptr;
            if (isSym) {
                auto* le = new QLineEdit(takeRustStr(rm_var_symbolic_expr(engine_, nb.constData())));
                le->setFixedSize(STEPPER_W, CTRL_H);
                le->setPlaceholderText("sembol");
                connect(le, &QLineEdit::editingFinished, [this, name, le]() {
                    QByteArray kb = name.toUtf8();
                    QByteArray vb = le->text().toUtf8();
                    // Hiding the old editor can emit editingFinished after the mode changed.
                    if (!rm_var_is_symbolic(engine_, kb.constData())) return;
                    rm_var_set_symbolic(engine_, kb.constData(), vb.constData());
                    rebuildPaperRows(false);
                });
                valWidget = le;
            } else {
                double curVal = rm_var_numeric(engine_, nb.constData());
                auto* sb = new DatenburgStepper(
                    STEPPER_W, curVal, 0.5, 2, -1e9, 1e9);
                double sMin = std::min(-10.0, curVal - 10.0);
                double sMax = std::max(10.0, curVal + 10.0);
                numSlider = new QSlider(Qt::Horizontal);
                numSlider->setRange(static_cast<int>(std::round(sMin * 10.0)), static_cast<int>(std::round(sMax * 10.0)));
                numSlider->setValue(static_cast<int>(std::round(curVal * 10.0)));
                numSlider->setFixedHeight(16);
                sb->onChanged = [this, name, numSlider](double v) {
                    QByteArray kb = name.toUtf8();
                    if (rm_var_is_symbolic(engine_, kb.constData())) return;
                    rm_var_set_numeric(engine_, kb.constData(), v);
                    int iv = static_cast<int>(std::round(v * 10.0));
                    if (iv >= numSlider->minimum() && iv <= numSlider->maximum()) {
                        numSlider->blockSignals(true);
                        numSlider->setValue(iv);
                        numSlider->blockSignals(false);
                    }
                    rebuildPaperRows(false);
                };
                connect(numSlider, &QSlider::valueChanged, [this, name, sb](int iv) {
                    double v = static_cast<double>(iv) / 10.0;
                    sb->setValue(v);
                    QByteArray kb = name.toUtf8();
                    if (rm_var_is_symbolic(engine_, kb.constData())) return;
                    rm_var_set_numeric(engine_, kb.constData(), v);
                    rebuildPaperRows(false);
                });
                valWidget = sb;
            }

            bool canRemove = (name != "x");
            auto* delBtn = makeBtn("×", ICON_W, CTRL_H, canRemove ? "Değişkeni sil" : "x silinemez");
            const QString iconStyle = "QPushButton { font-size: 15px; font-weight: 600; padding: 0; }";
            delBtn->setStyleSheet(iconStyle);
            signIcon(delBtn,true);
            delBtn->setEnabled(canRemove);
            connect(delBtn, &QPushButton::clicked, [this, name]() {
                if (!worksheet_controls::confirmDeletion(this, "Değişkeni sil",
                        QString("“%1” değişkenini silmek istiyor musunuz?").arg(name))) return;
                QByteArray kb = name.toUtf8();
                rm_var_remove(engine_, kb.constData());
                rebuildVariables();
                rebuildPaperRows();
            });

            // Keep the mode column aligned with the input row above.
            varsGridLayout_->addWidget(nameButton, gridRow, 0);
            varsGridLayout_->addWidget(modeBtn, gridRow, 1);
            varsGridLayout_->addWidget(valWidget, gridRow, 2);
            varsGridLayout_->addWidget(delBtn, gridRow, 3);
            ++gridRow;
            if (numSlider) {
                varsGridLayout_->addWidget(numSlider, gridRow, 0, 1, 4);
                ++gridRow;
            }
        }
        varsGridLayout_->setColumnStretch(4, 1);
        refreshVariableNames();
    }

    void refreshExportPreview() {
        if (!exportPreviewEdit_ || !exportLangCombo_) return;
        QString code = takeRustStr(rm_export_code(engine_, exportLangCombo_->currentData().toInt()));
        exportPreviewEdit_->setPlainText(code);
    }

    void refreshLatexSource() {
        if (!latexSourceEdit_) return;
        updatingLatexEdit_ = true;
        latexSourceEdit_->setPlainText(takeRustStr(rm_row_latex(engine_, rm_active_row(engine_))));
        updatingLatexEdit_ = false;
    }

    void refreshAfterEdit() {
        syncUndoRedoButtons();
        rebuildPaperRows(true);
    }

    void updateGridRows() {
        paperSurface_->update();
        for (auto* field : paperSurface_->findChildren<QWidget*>("RustMathGridFormula"))
            static_cast<MathCanvasWidget*>(field)->setPaperGrid(gridMode_ ? paperGrid_.pitch : 0,paperGrid_.gap);
    }

    void rebuildPaperRows(bool focusActive = true) {
        const auto revision = rm_formula_font_revision(engine_);
        if (revision != paperFontRevision_) {
            paperFontRevision_ = revision;
            refreshVariableNames();
        }
        paperRows_.clear();
        inlineCas_ = nullptr;
        activeCanvas_ = nullptr;
        while (QLayoutItem* item = paperRowsLayout_->takeAt(0)) {
            if (QWidget* w = item->widget()) {
                w->hide();
                w->deleteLater();
            }
            delete item;
        }

        int n = rm_row_count(engine_);
        int active = rm_active_row(engine_);
        bool isLeanSheet = rm_sheet_is_lean(engine_, rm_active_sheet(engine_)) != 0;
        const float fontPx = paperFontPx();

        syncUndoRedoButtons();

        for (int idx = 0; idx < n; ++idx) {
            bool isAct = (idx == active);
            bool isNote = rm_row_is_note(engine_, idx) != 0;
            if (equationsOnly_ && isNote) continue;

            QFrame* rowBox = equationsOnly_ ? new worksheet_controls::EquationRow() : new QFrame();
            rowBox->setObjectName("EqRowBox");
            if (equationsOnly_) rowBox->setCursor(Qt::IBeamCursor);
            auto* rowLay = new QHBoxLayout(rowBox);
            rowLay->setContentsMargins(6, 6, 12, 6);
            rowLay->setSpacing(8);

            // 3-tier left gutter right next to blue bar: Top `+` (insert variable/constant), Middle number (drag), Bottom `×`
            auto* gutter = new QWidget();
            gutter->setFixedWidth(24);
            if (equationsOnly_) gutter->setCursor(Qt::ArrowCursor);
            gutter->setMinimumHeight(68);
            gutter->setSizePolicy(QSizePolicy::Fixed, QSizePolicy::Expanding);
            gutter->setStyleSheet("background: transparent; border: none;");
            auto* gLay = new QVBoxLayout(gutter);

            QPushButton* addBtn = nullptr;
            if (!isNote) {
                addBtn = new QPushButton("+");
                addBtn->setObjectName("RowMiniBtn");
                addBtn->setProperty("skipCustomButtonStyle", true);
                addBtn->setFixedSize(18, 18);
                addBtn->setToolTip("Tanımlı değişken veya sabit ekle");
                signIcon(addBtn,false);
                connect(addBtn, &QPushButton::clicked, [this, addBtn, idx]() {
                    QMenu menu(this);
                    QAction* hdrVars = menu.addAction("Tanımlı Değişkenler");
                    hdrVars->setEnabled(false);

                    int count = rm_var_count(engine_);
                    if (count == 0) {
                        QAction* emptyAct = menu.addAction("  (Tanımlı değişken yok)");
                        emptyAct->setEnabled(false);
                    } else {
                        for (int i = 0; i < count; ++i) {
                            QString vname = takeRustStr(rm_var_name(engine_, i));
                            QByteArray nb = vname.toUtf8();
                            bool isSym = rm_var_is_symbolic(engine_, nb.constData()) != 0;
                            QString detail;
                            if (isSym) {
                                QString symExpr = takeRustStr(rm_var_symbolic_expr(engine_, nb.constData())).trimmed();
                                detail = symExpr.isEmpty() ? "Sym" : QString("= %1").arg(symExpr);
                            } else {
                                double val = rm_var_numeric(engine_, nb.constData());
                                detail = QString("= %1").arg(val, 0, 'f', 2);
                            }
                            QAction* act = menu.addAction(QString("%1   (%2)").arg(vname, detail));
                            act->setData(vname);
                        }
                    }

                    menu.addSeparator();
                    QAction* hdrConst = menu.addAction("Sabitler & Semboller");
                    hdrConst->setEnabled(false);
                    const struct { const char* label; const char* latex; } consts[] = {
                        { "π   (Pi)", "\\pi" },
                        { "e   (Euler)", "e" },
                        { "∞   (Sonsuz)", "\\infty" },
                        { "θ   (Theta)", "\\theta" },
                        { "α   (Alpha)", "\\alpha" },
                    };
                    for (const auto& c : consts) {
                        QAction* act = menu.addAction(QString::fromUtf8(c.label));
                        act->setData(QString::fromUtf8(c.latex));
                    }

                    QAction* chosen = menu.exec(addBtn->mapToGlobal(QPoint(0, addBtn->height())));
                    if (chosen) {
                        QString latex = chosen->data().toString();
                        if (!latex.isEmpty()) {
                            rm_set_active_row(engine_, idx);
                            QByteArray b = latex.toUtf8();
                            rm_insert_var_name(engine_, b.constData());
                            clearCasBox();
                            refreshAfterEdit();
                        }
                    }
                });
            }

            auto* numHandle = new RowDragHandle(idx, isAct);
            if (equationsOnly_) {
                numHandle->setProperty("equationNumber",true);
                auto* row=static_cast<worksheet_controls::EquationRow*>(rowBox);
                row->index=idx;
                row->preferredHeight=rm_row_height(engine_,idx);
                row->saveHeight=[this,idx](int h) { rm_set_row_height(engine_,idx,h); };
                row->moveTo=[this,idx](int to) {
                    if (to<0 || to>=rm_row_count(engine_)) return;
                    const int step=to>idx ? 1 : -1;
                    rm_set_active_row(engine_,idx);
                    for (int from=idx;from!=to;from+=step) rm_swap_rows(engine_,from,from+step);
                    clearCasBox();
                    rebuildPaperRows();
                };
            }
            numHandle->setContextMenuPolicy(Qt::ActionsContextMenu);
            numHandle->addAction("Satırı çoğalt", this, [this, idx]() {
                rm_duplicate_row(engine_, idx);
                clearCasBox();
                rebuildPaperRows();
            });
            numHandle->onActivate = [this](int r) {
                rm_set_active_row(engine_, r);
                clearCasBox();
                rebuildPaperRows();
            };
            numHandle->onDragStep = [this](int r, int delta) {
                int target = r + delta;
                if (target >= 0 && target < rm_row_count(engine_)) {
                    rm_swap_rows(engine_, r, target);
                    rebuildPaperRows(false);
                }
            };

            auto* delBtn = new QPushButton("×");
            delBtn->setObjectName("RowMiniDelBtn");
            delBtn->setProperty("skipCustomButtonStyle", true);
            delBtn->setFixedSize(18, 18);
            delBtn->setToolTip("Satırı sil");
            signIcon(delBtn,true,QColor("#B54545"));
            connect(delBtn, &QPushButton::clicked, [this, idx]() {
                if (!worksheet_controls::confirmRowDeletion(this, idx + 1)) return;
                rm_delete_row(engine_, idx);
                clearCasBox();
                rebuildPaperRows();
            });

            worksheet_controls::arrangeRowControls(gLay, addBtn, numHandle, delBtn);
            rowLay->addWidget(gutter);

            paperRows_.append(PaperRow{idx,rowBox,numHandle});
            if (isNote) {
                auto* noteEdit = new QLineEdit(takeRustStr(rm_row_note_text(engine_, idx)));
                noteEdit->setStyleSheet("QLineEdit { background: transparent; border: none; font-size: 10pt; color: #334155; }");
                noteEdit->setPlaceholderText("Not yazın...");
                connect(noteEdit, &QLineEdit::textChanged, [this, idx](const QString& t) {
                    QByteArray b = t.toUtf8();
                    rm_set_row_note_text(engine_, idx, b.constData());
                });
                rowLay->addWidget(noteEdit, 1);
            } else {
                auto* canvas = new MathCanvasWidget(engine_, idx, fontPx, isAct, darkMode_);
                if (equationsOnly_) {
                    canvas->setObjectName("RustMathGridFormula");
                    static_cast<worksheet_controls::EquationRow*>(rowBox)->selectFormula=[canvas] {
                        canvas->selectEquation();
                    };
                    canvas->setPaperGrid(gridMode_ ? paperGrid_.pitch : 0,paperGrid_.gap);
                }
                canvas->onActivate = [this](int r) {
                    if (rm_active_row(engine_) != r) {
                        rm_set_active_row(engine_, r);
                        clearCasBox();
                        if (inlineCas_) inlineCas_->hide();
                        refreshPaperContent();
                    }
                };
                canvas->onModified = [this, canvas]() {
                    canvas->refreshImage();
                    syncUndoRedoButtons();
                    resultTimer_.start(120);
                };
                canvas->onRecalculate = [this]() { refreshAfterEdit(); };
                canvas->onSuggest = [this](MathCanvasWidget* w, int r) {
                    rm_set_active_row(engine_, r);
                    QMenu menu(this);
                    QAction* hdrV = menu.addAction("Değişkenler & Fonksiyonlar (Ctrl+Space)");
                    hdrV->setEnabled(false);
                    int32_t vc = rm_var_count(engine_);
                    for (int32_t vi = 0; vi < vc; ++vi) {
                        QString vn = takeRustStr(rm_var_name(engine_, vi));
                        if (!vn.isEmpty()) menu.addAction(vn)->setData(vn);
                    }
                    menu.addSeparator();
                    for (const QString& fn : {
                        "sin(", "cos(", "tan(", "exp(", "ln(", "sqrt(",
                        "det(", "inv(", "rref(", "eigen(", "solve(", "lu_l(", "qr_q(", "cholesky(", "svd_s(",
                        "normal_pdf(", "normal_cdf(", "normal_quantile(", "chi2_pdf(", "student_t_pdf(",
                        " -> m", " -> cm", " -> mm", " -> kN", " -> MPa", " -> km/h"
                    }) {
                        menu.addAction(fn)->setData(fn);
                    }
                    if (QAction* chosen = menu.exec(w->mapToGlobal(QPoint(12, w->height())))) {
                        QByteArray b = chosen->data().toString().toUtf8();
                        rm_row_paste(engine_, r, b.constData());
                        refreshAfterEdit();
                    }
                };
                canvas->setContextMenuPolicy(Qt::CustomContextMenu);
                connect(canvas, &QWidget::customContextMenuRequested, canvas, [this,canvas,idx](QPoint pos) {
                    auto* menu = new QMenu(this);
                    menu->setAttribute(Qt::WA_DeleteOnClose);
                    canvas->addEquationActions(menu);
                    auto addInline = [&](QString title, int32_t mode) {
                        menu->addAction(title, this, [this, idx, mode]() {
                            rm_set_active_row(engine_, idx);
                            if (rm_row_inline_cas(engine_, idx, mode) != 0) {
                                clearCasBox();
                                refreshAfterEdit();
                            }
                        });
                    };
                    addInline("Satır içi hesapla (=)", 0);
                    addInline("Satır içi sadeleştir", 1);
                    addInline("Satır içi genişlet", 2);
                    addInline("Satır içi çarpanlara ayır", 3);
                    if (transfer) {
                        menu->addSeparator();
                        const auto source = QString::fromUtf8(QJsonDocument(canvas->mathPayload()["math"].toObject()).toJson(QJsonDocument::Compact));
                        const auto lean = takeRustStr(rm_row_lean_code(engine_,idx));
                        auto add = [&](QString title, QString target, QString text) {
                            auto* action = menu->addAction(title, this, [this,target,text]() { transfer(target,text); });
                            action->setEnabled(!text.trimmed().isEmpty());
                        };
                        add("MathSheet’e yeni satır ekle", "sheet", source);
                        add("Calculus’a yeni adım ekle", "calculus", source);
                        add("LEAN’e taslak gönder", "lean", lean);
                        if (idx == rm_active_row(engine_)) {
                            const auto plot = takeRustStr(rm_plot_input(engine_));
                            add("Maßburg’da aç", "massburg", plot);
                            add("Enderun’da aç", "enderun", plot);
                        }
                    }
                    menu->popup(canvas->mapToGlobal(pos));
                });
                if (isAct) activeCanvas_ = canvas;
                rowLay->addWidget(canvas, 1);
                auto* result = new QLabel();
                rowLay->addWidget(result, 0, Qt::AlignRight | Qt::AlignVCenter);
                paperRows_.last().canvas = canvas;
                paperRows_.last().result = result;

            }

            paperRowsLayout_->addWidget(rowBox);

            // Inline CAS result callout beneath active row
            if (isAct && !isLeanSheet && !casTitle_.isEmpty()) {
                auto* casBox = new QFrame();
                casBox->setStyleSheet("QFrame { background: #F8FAFC; border: 1px solid #CBD5E1; border-radius: 4px; }");
                auto* cLay = new QVBoxLayout(casBox);
                cLay->setContentsMargins(10, 6, 10, 6);
                cLay->setSpacing(4);

                auto* cHdr = new QHBoxLayout();
                auto* cTitle = new QLabel(casTitle_);
                cTitle->setStyleSheet("color: #2563EB; background: transparent;");
                cHdr->addWidget(cTitle);
                cHdr->addStretch(1);

                if (!casMath_.isEmpty()) {
                    auto* addLineBtn = makeBtn("+ Satıra Ekle", 90, CTRL_H);
                    connect(addLineBtn, &QPushButton::clicked, [this]() {
                        QByteArray b = casMath_.toUtf8();
                        rm_add_row_after(engine_, rm_active_row(engine_), b.constData());
                        clearCasBox();
                        rebuildPaperRows();
                    });
                    cHdr->addWidget(addLineBtn);
                    if (transfer) {
                        for (const auto& target : {QString("MathSheet"), QString("Calculus")}) {
                            auto* send = makeBtn("+ " + target, 100, CTRL_H);
                            send->setToolTip("CAS sonucunu yeni denklem olarak ekle");
                            connect(send, &QPushButton::clicked, send, [this,target,result=casMath_]() {
                                transfer(target == "MathSheet" ? "sheet" : "calculus", result);
                            });
                            cHdr->addWidget(send);
                        }
                    }
                }
                auto* closeBtn = makeBtn("×", ICON_W, CTRL_H);
                if (equationsOnly_) closeBtn->setToolTip("Kapat");
                signIcon(closeBtn,true);
                connect(closeBtn, &QPushButton::clicked, [this]() {
                    clearCasBox();
                    rebuildPaperRows();
                });
                cHdr->addWidget(closeBtn);
                cLay->addLayout(cHdr);

                if (!casMath_.isEmpty()) {
                    qreal dpr = std::max<qreal>(1.0, devicePixelRatioF());
                    float rScale = static_cast<float>(std::clamp(dpr * 2.0, 2.0, 4.0));
                    QByteArray lb = casMath_.toUtf8();
                    RmImage cImg = rm_render_math_tile(lb.constData(), std::clamp(fontPx * 0.88f, 15.0f, 30.0f), 640.0f, 160.0f, rScale, darkMode_ ? 1 : 0);
                    QPixmap cPm = imageToPixmap(cImg, rScale);
                    rm_free_image(cImg);
                    if (!cPm.isNull()) {
                        auto* mathLbl = new QLabel();
                        mathLbl->setPixmap(cPm);
                        mathLbl->setAccessibleName(takeRustStr(rm_math_text(lb.constData())));
                        mathLbl->setStyleSheet("background: transparent; padding: 2px 0px;");
                        cLay->addWidget(mathLbl);
                    }
                    if (!equationsOnly_) {
                        auto* ltxLbl = new QLabel(takeRustStr(rm_math_text(lb.constData())));
                        ltxLbl->setTextInteractionFlags(Qt::TextSelectableByMouse);
                        ltxLbl->setWordWrap(true);
                        ltxLbl->setStyleSheet("font-family: 'Consolas'; font-size: 8.5pt; color: #526378; background: transparent;");
                        cLay->addWidget(ltxLbl);
                    }
                }
                if (!casSteps_.isEmpty()) {
                    auto* stLbl = new QLabel(casSteps_);
                    stLbl->setTextFormat(Qt::PlainText);
                    stLbl->setTextInteractionFlags(Qt::TextSelectableByMouse | Qt::TextSelectableByKeyboard);
                    stLbl->setWordWrap(true);
                    stLbl->setStyleSheet("font-size: 9pt; color: #526378; background: transparent;");
                    cLay->addWidget(stLbl);
                }
                paperRowsLayout_->addSpacing(4);
                inlineCas_ = casBox;
                paperRowsLayout_->addWidget(casBox);
            }

            if (paperGap_ > 0) paperRowsLayout_->addSpacing(paperGap_);
        }

        // Bottom unified clickable mini `+ Yeni satır ekle` strip
        paperRowsLayout_->addSpacing(6);
        auto* addStrip = new QPushButton("  +   Yeni satır ekle");
        addStrip->setObjectName("AddRowStrip");
        addStrip->setProperty("skipCustomButtonStyle", true);
        addStrip->setFixedSize(150, 24);
        if (equationsOnly_) {
            addStrip->setToolTip("Yeni satır ekle");
            signIcon(addStrip,false,QColor("#64748B"));
            addStrip->setText("Yeni satır ekle");
        } else addStrip->setCursor(Qt::PointingHandCursor);
        connect(addStrip, &QPushButton::clicked, [this]() {
            rm_add_row_after(engine_, -1, "");
            clearCasBox();
            rebuildPaperRows();
        });
        paperRowsLayout_->addWidget(addStrip, 0, Qt::AlignLeft);

        paperRowsLayout_->addStretch(1);
        refreshPaperContent();

        if (focusActive && activeCanvas_) {
            activeCanvas_->setFocus(Qt::OtherFocusReason);
        }
    }

    struct PaperRow {
        int idx;
        QFrame* box;
        RowDragHandle* handle;
        MathCanvasWidget* canvas = nullptr;
        QLabel* result = nullptr;
    };
    QList<PaperRow> paperRows_;
    QFrame* inlineCas_ = nullptr;
    QTimer resultTimer_;

    // Keep keyboard focus, mouse capture and scroll position across formula edits.
    void refreshPaperContent() {
        resultTimer_.stop();
        const int n = rm_row_count(engine_);
        const int active = rm_active_row(engine_);
        const bool isLeanSheet = rm_sheet_is_lean(engine_, rm_active_sheet(engine_)) != 0;
        const auto badges = isLeanSheet ? QJsonArray{} :
            QJsonDocument::fromJson(takeRustStr(rm_sheet_badges(engine_)).toUtf8()).array();
        QSet<int> depRows;
        if (!isLeanSheet && active >= 0 && active < n) {
            const auto deps = QJsonDocument::fromJson(takeRustStr(rm_row_dependencies(engine_, active)).toUtf8()).array();
            for (const auto& d : deps) depRows.insert(d.toInt(-1));
        }
        activeCanvas_ = nullptr;
        for (const auto& [idx, rowBox, numHandle, canvas, resLbl] : paperRows_) {
            const bool isAct = idx == active;
            const bool isDep = !isAct && depRows.contains(idx);
            rowBox->setStyleSheet(isAct
                ? "QFrame#EqRowBox { background: rgba(219,232,255,145); border-left: 3px solid #2563EB; border-bottom: 1px solid #E5E7EB; }"
                : (isDep
                    ? "QFrame#EqRowBox { background: #FFFBEB; border-left: 3px solid #D97706; border-bottom: 1px solid #E5E7EB; }"
                    : "QFrame#EqRowBox { background: transparent; border-left: 3px solid transparent; border-bottom: 1px solid #E5E7EB; }"));

            if (isDep) {
                numHandle->setStyleSheet("QLabel { color: #B45309; background: #FEF3C7; border-radius: 3px; font-size: 12px; }");
                numHandle->setToolTip("Seçili satır bu satırdaki tanıma bağlıdır (sürükleyerek taşıyabilirsiniz)");
            } else {
                numHandle->setToolTip("Yukarı/aşağı taşımak için sürükleyin");
                numHandle->setStyleSheet(isAct ? "QLabel { color: #2563EB; background: transparent; border: none; font-size: 12px; }"
                                              : "QLabel { color: #64748B; background: transparent; border: none; font-size: 12px; }");
            }
            if (equationsOnly_) numHandle->setToolTip("Denklemi seç · Satırı sol çizgiden taşı\nAlt kenarı sürükle veya çift tıkla · Shift ile tüm satırlar · Sağ tıkla yükseklik menüsü");
            if (!canvas) continue;
            if (isAct) activeCanvas_ = canvas;
            if (canvas->isActive != isAct) {
                canvas->isActive = isAct;
                canvas->refreshImage();
            }
            const auto fontPx = canvas->fontPx;
            // Right-aligned live result badge (matches left equation math font & pixel size, blue color)
            const auto entry = badges.at(idx).toObject();
            int32_t isSymRes = entry["status"].toInt();
            QString badge = isLeanSheet ? takeRustStr(rm_row_eval_badge(engine_, idx, &isSymRes))
                                        : entry["value"].toString();
            resLbl->setVisible(!badge.isEmpty());
            if (!badge.isEmpty()) {
                resLbl->setText(badge);
                resLbl->setToolTip({});
                resLbl->setObjectName("RustMathRowResult");
                if (entry["approximate"].isString()) resLbl->setToolTip("≈ " + entry["approximate"].toString());
                QString col = (isSymRes == 2) ? "#DC2626" : (isSymRes == 1 ? "#4F46E5" : "#2563EB");
                int resPx = std::max(14, qRound(fontPx));
                resLbl->setStyleSheet(
                    QString("QLabel { font-family: \"Cambria Math\", \"STIX Two Math\", serif; "
                            "font-size: %1px; font-weight: normal; color: %2; "
                            "background: transparent; border: none; }")
                        .arg(resPx)
                        .arg(col));
                resLbl->setTextFormat(Qt::PlainText);
                resLbl->setAccessibleName(badge);
                const auto math = entry["math"].toString().toUtf8();
                if (!isLeanSheet && !math.isEmpty()) {
                    const float scale = std::clamp(float(devicePixelRatioF()) * 2.f, 2.f, 4.f);
                    auto img = rm_render_math_tile(math.constData(), fontPx, 360.f, 160.f, scale, darkMode_);
                    auto pm = imageToPixmap(img, scale);
                    rm_free_image(img);
                    if (!pm.isNull()) {
                        QPainter tint(&pm);
                        tint.setCompositionMode(QPainter::CompositionMode_SourceIn);
                        tint.fillRect(pm.rect(), QColor(col));
                        tint.end();
                        resLbl->setPixmap(pm);
                    }
                }
            }
        }
        if (graphWindow_) graphWindow_->refresh(darkMode_);
        if (embeddedPlot_) {
            embeddedPlot_->darkMode = darkMode_;
            embeddedPlot_->update();
        }
        refreshLatexSource();
        refreshExportPreview();
        syncLeanPanel();
    }

public:
    void captureWithOpenCombo(const QString& path) {
        this->activateWindow();
        this->raise();
        QApplication::processEvents();
        catCombo_->setCurrentIndex(2);
        catCombo_->showPopup();
        QWidget* popup = catCombo_->view() ? catCombo_->view()->window() : nullptr;
        bool vis = popup && popup != this && popup->isVisible();
        QPixmap popPm;
        QPoint rel;
        if (vis) {
            popPm = popup->grab();
            rel = popup->mapToGlobal(QPoint(0, 0)) - this->mapToGlobal(QPoint(0, 0));
        }
        QPixmap base = this->grab();
        if (popup && popup != this) {
            if (!vis) {
                // In background CLI run activeWin==nullptr closes Qt::Popup; render popup directly at its computed geometry!
                popPm = QPixmap(popup->size() * devicePixelRatioF());
                popPm.setDevicePixelRatio(devicePixelRatioF());
                popup->render(&popPm);
                rel = popup->geometry().topLeft() - this->mapToGlobal(QPoint(0, 0));
            }
            if (!popPm.isNull()) {
                QPainter p(&base);
                p.drawPixmap(rel, popPm);
            }
        }
        base.save(path);
        catCombo_->hidePopup();
    }
};

} // namespace

extern "C" void* rustmath_qt_create_studio(RustMathEngine* engine, void* parent, void* settings) {
    auto* studio = new RustMathMainWindow(engine, static_cast<QWidget*>(parent), static_cast<QSettings*>(settings));
    QObject::connect(studio, &QObject::destroyed, [engine]() { rm_drop_studio_engine(engine); });
    return static_cast<QWidget*>(studio);
}

void rustmathSetTransfer(QWidget* studio, std::function<void(QString,QString)> transfer) {
    static_cast<RustMathMainWindow*>(studio)->transfer = std::move(transfer);
}

extern "C" RustMathEngine* rustmath_qt_engine(void* studio) {
    return static_cast<RustMathMainWindow*>(static_cast<QWidget*>(studio))->engine();
}

extern "C" bool rustmath_qt_load_workbook(void* studio, const char* json) {
    return static_cast<RustMathMainWindow*>(static_cast<QWidget*>(studio))->loadWorkbook(json);
}

extern "C" void rustmath_qt_save_studio(void* studio) {
    static_cast<RustMathMainWindow*>(static_cast<QWidget*>(studio))->saveSession();
}

extern "C" int rustmath_qt_run_app(RustMathEngine* engine) {
    int argc = 0;
    char* argv[] = {nullptr};
    QApplication app(argc, argv);
    app.setOrganizationName("RustMath");
    app.setApplicationName("Studio");
    app.setStyle("Fusion");
    QApplication::setEffectEnabled(Qt::UI_AnimateCombo, false);

    RustMathMainWindow win(engine);
    win.show();

    QByteArray capPath = qgetenv("RUSTMATH_CAPTURE_PNG");
    if (!capPath.isEmpty()) {
        bool openCombo = !qgetenv("RUSTMATH_CAPTURE_COMBO").isEmpty();
        QTimer::singleShot(180, [&win, &app, capPath, openCombo]() {
            if (openCombo) {
                win.captureWithOpenCombo(QString::fromUtf8(capPath));
            } else {
                win.grab().save(QString::fromUtf8(capPath));
            }
            app.quit();
        });
    }
    return app.exec();
}
