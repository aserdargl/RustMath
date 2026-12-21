#pragma once

#include "rustmath_ffi.h"
#include <QApplication>
#include <QClipboard>
#include <QInputMethodEvent>
#include <QKeyEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QWidget>
#include <algorithm>
#include <cmath>
#include <functional>

namespace rustmath_ui {
inline constexpr float FormulaFontPx = 24.f;
inline QPixmap imageToPixmap(const RmImage& img, qreal dpr) {
    if (!img.rgba || img.px_w == 0 || img.px_h == 0) return {};
    QImage qimg(img.rgba, static_cast<int>(img.px_w), static_cast<int>(img.px_h),
                static_cast<int>(img.px_w * 4), QImage::Format_RGBA8888);
    QPixmap pm = QPixmap::fromImage(qimg.copy());
    pm.setDevicePixelRatio(dpr);
    return pm;
}

class MathCanvasWidget : public QWidget {
public:
    RustMathEngine* engine;
    int rowIndex;
    float fontPx;
    bool isActive;
    bool darkMode;
    bool caretVisible = true;
    std::function<void(int)> onActivate;
    std::function<void()> onModified;
    std::function<void()> onRecalculate;
    std::function<void(MathCanvasWidget*, int)> onSuggest;

    MathCanvasWidget(RustMathEngine* eng, int row, float font_px, bool active, bool dark, QWidget* parent = nullptr)
        : QWidget(parent), engine(eng), rowIndex(row), fontPx(font_px), isActive(active), darkMode(dark) {
        setFocusPolicy(Qt::StrongFocus);
        setAttribute(Qt::WA_InputMethodEnabled, true);
        setCursor(Qt::IBeamCursor);
        setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Minimum);
        refreshImage();
    }

    void setPaperGrid(int pitch,int gap) {
        setProperty("gridPitch",pitch);
        setProperty("gridGap",qBound(0,gap,qMax(0,pitch-1)));
        updateRowHeight();
        update();
    }

    void updateRowHeight() {
        setMinimumHeight(std::max(46,int(std::ceil(logicalH_))+12+property("gridPitch").toInt()));
    }

    int formulaTop() const {
        int top=std::max(4,(height()-int(std::ceil(logicalH_)))/2);
        const int pitch=property("gridPitch").toInt();
        if (!pitch) return top;
        auto* paper=parentWidget();
        while (paper && paper->objectName()!="PaperSurface" && paper->objectName()!="NativeWorksheetPaper")
            paper=paper->parentWidget();
        if (!paper) return top;
        const int line=mapTo(paper,QPoint()).y()+top+qRound(logicalH_-pad_)+property("gridGap").toInt();
        return top+qRound(double(line)/pitch)*pitch-line;
    }

    void refreshImage() {
        qreal dpr = std::max<qreal>(1.0, devicePixelRatioF());
        float renderScale = static_cast<float>(std::clamp(dpr * 2.0, 2.0, 4.0));
        RmImage img = rm_render_row_image(engine, rowIndex, fontPx, renderScale, darkMode ? 1 : 0, isActive ? 1 : 0);
        pixmap_ = imageToPixmap(img, renderScale);
        logicalW_ = img.logical_w;
        logicalH_ = img.logical_h;
        pad_ = img.pad;
        caretX_ = img.caret_x;
        caretY_ = img.caret_y;
        caretH_ = img.caret_h;
        hasCaret_ = img.has_caret != 0;
        rm_free_image(img);

        updateRowHeight();
        updateGeometry();
        update();
    }

    void setCaretBlink(bool on) {
        if (caretVisible != on) {
            caretVisible = on;
            if (isActive) update();
        }
    }

protected:
    void paintEvent(QPaintEvent*) override {
        QPainter p(this);
        p.setRenderHint(QPainter::SmoothPixmapTransform, true);
        p.setRenderHint(QPainter::Antialiasing, true);

        int ox = 6;
        int oy = formulaTop();

        if (!pixmap_.isNull()) {
            p.drawPixmap(QRectF(ox, oy, logicalW_, logicalH_), pixmap_, pixmap_.rect());
        } else {
            p.setPen(QColor(148, 163, 184));
            p.setFont(QFont("Segoe UI", 10));
            p.drawText(QRect(ox + 2, 0, width() - ox, height()), Qt::AlignVCenter | Qt::AlignLeft,
                       "Formül yazın... (ör: x^2/2, sqrt, sin, \\int)");
        }

        if (isActive && hasCaret_ && caretVisible) {
            p.setPen(QPen(QColor(37, 99, 235), 1.6));
            qreal cx = ox + pad_ + caretX_;
            qreal cy = oy + pad_ + caretY_;
            p.drawLine(QPointF(cx, cy), QPointF(cx, cy + caretH_));
        }
    }

    void mousePressEvent(QMouseEvent* ev) override {
        if (onActivate) onActivate(rowIndex);
        setFocus(Qt::MouseFocusReason);
        int ox = 6;
        int oy = formulaTop();
        float lx = static_cast<float>(ev->position().x() - ox - pad_);
        float ly = static_cast<float>(ev->position().y() - oy - pad_);
        bool shift = (ev->modifiers() & Qt::ShiftModifier) != 0;
        rm_row_click(engine, rowIndex, lx, ly, fontPx, shift ? 1 : 0);
        caretVisible = true;
        refreshImage();
    }

    void keyPressEvent(QKeyEvent* ev) override {
        bool ctrl = (ev->modifiers() & Qt::ControlModifier) != 0;
        bool shift = (ev->modifiers() & Qt::ShiftModifier) != 0;

        if (ev->matches(QKeySequence::SelectAll)) {
            rm_row_select_all(engine, rowIndex);
            refreshImage();
            return;
        }
        if (ev->matches(QKeySequence::Copy) || ev->matches(QKeySequence::Cut)) {
            const bool cut = ev->matches(QKeySequence::Cut);
            auto* latex = rm_row_copy(engine, rowIndex, cut);
            if (latex) QApplication::clipboard()->setText(QString::fromUtf8(latex));
            rm_free_str(latex);
            if (cut && onModified) onModified();
            return;
        }
        if (ev->matches(QKeySequence::Paste)) {
            rm_row_paste(engine, rowIndex, QApplication::clipboard()->text().toUtf8().constData());
            if (onModified) onModified();
            return;
        }
        if (ctrl && ev->key() == Qt::Key_Z) {
            rm_undo(engine);
            if (onModified) onModified();
            return;
        }
        if (ctrl && (ev->key() == Qt::Key_Return || ev->key() == Qt::Key_Enter)) {
            if (onRecalculate) onRecalculate();
            else if (onModified) onModified();
            return;
        }
        if (ctrl && ev->key() == Qt::Key_Space) {
            if (onSuggest) onSuggest(this, rowIndex);
            return;
        }
        if (ctrl && ev->key() == Qt::Key_Y) {
            rm_redo(engine);
            if (onModified) onModified();
            return;
        }
        if (ctrl && ev->key() == Qt::Key_Equal) {
            if (rm_row_inline_cas(engine, rowIndex, 0) && onModified) onModified();
            return;
        }
        if (ctrl && shift && ev->key() == Qt::Key_S) {
            if (rm_row_inline_cas(engine, rowIndex, 1) && onModified) onModified();
            return;
        }
        if (ctrl && shift && ev->key() == Qt::Key_E) {
            if (rm_row_inline_cas(engine, rowIndex, 2) && onModified) onModified();
            return;
        }
        if (ctrl && shift && ev->key() == Qt::Key_F) {
            if (rm_row_inline_cas(engine, rowIndex, 3) && onModified) onModified();
            return;
        }

        int code = 0;
        switch (ev->key()) {
            case Qt::Key_Backspace: code = 1; break;
            case Qt::Key_Delete:    code = 2; break;
            case Qt::Key_Left:      code = 3; break;
            case Qt::Key_Right:     code = 4; break;
            case Qt::Key_Up:        code = 5; break;
            case Qt::Key_Down:      code = 6; break;
            case Qt::Key_Home:      code = 7; break;
            case Qt::Key_End:       code = 8; break;
            case Qt::Key_Tab:       code = 9; break;
            case Qt::Key_Backtab:   code = 10; break;
            case Qt::Key_Return:
            case Qt::Key_Enter:     code = 11; break;
            case Qt::Key_Escape:    code = 12; break;
            default: break;
        }
        if (code != 0) {
            rm_row_key(engine, rowIndex, code, shift ? 1 : 0);
            if (onModified) onModified();
            return;
        }
        QString txt = ev->text();
        bool pureCtrl = ctrl && !(ev->modifiers() & Qt::AltModifier);
        if (!txt.isEmpty() && !pureCtrl && txt.at(0).isPrint()) {
            QByteArray utf8 = txt.toUtf8();
            rm_row_insert_text(engine, rowIndex, utf8.constData());
            if (onModified) onModified();
            return;
        }
        QWidget::keyPressEvent(ev);
    }

    void inputMethodEvent(QInputMethodEvent* ev) override {
        const QString commit = ev ? ev->commitString() : QString();
        if (!commit.isEmpty()) {
            QByteArray utf8 = commit.toUtf8();
            rm_row_insert_text(engine, rowIndex, utf8.constData());
            if (onModified) onModified();
            ev->accept();
            return;
        }
        QWidget::inputMethodEvent(ev);
    }

private:
    QPixmap pixmap_;
    float logicalW_ = 0.0f;
    float logicalH_ = 0.0f;
    float pad_ = 4.0f;
    float caretX_ = 0.0f;
    float caretY_ = 0.0f;
    float caretH_ = 20.0f;
    bool hasCaret_ = false;
};
} // namespace rustmath_ui
