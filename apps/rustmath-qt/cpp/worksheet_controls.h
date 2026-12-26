#pragma once
#include <QWheelEvent>
#include <QtWidgets>
#include <functional>

namespace worksheet_controls {
inline void arrangeRowControls(QVBoxLayout* layout, QWidget* add, QLabel* number, QWidget* remove) {
    layout->setContentsMargins(0, 2, 0, 2);
    layout->setSpacing(0);
    if (add) layout->addWidget(add, 0, Qt::AlignHCenter);
    else layout->addSpacing(remove->height());
    layout->addStretch();
    layout->addWidget(number, 0, Qt::AlignHCenter);
    layout->addStretch();
    layout->addWidget(remove, 0, Qt::AlignHCenter);
}

inline bool confirmDeletion(QWidget* parent, const QString& title, const QString& question) {
    QMessageBox box(QMessageBox::Question, title, question, QMessageBox::Yes | QMessageBox::No, parent);
    box.setTextFormat(Qt::PlainText);
    box.button(QMessageBox::Yes)->setText("Evet");
    box.button(QMessageBox::No)->setText("Hayır");
    box.setDefaultButton(QMessageBox::No);
    box.setEscapeButton(QMessageBox::No);
    return box.exec() == QMessageBox::Yes;
}

inline bool confirmRowDeletion(QWidget* parent, int number) {
    return confirmDeletion(parent, "Satırı sil", QString("%1. satırı silmek istiyor musunuz?").arg(number));
}


// Let tall equations and plots keep their intrinsic size above the preferred row height.
class EquationRow final : public QFrame {
    QSize withHeight(QSize hint) const {
        const int preferred=preferredHeight<0 && parentWidget()
            ? parentWidget()->property("equationRowHeight").toInt() : preferredHeight;
        hint.setHeight(qMax(hint.height(),preferred));
        return hint;
    }
public:
    explicit EquationRow(QWidget* parent=nullptr) : QFrame(parent) { setMouseTracking(true); }
    int preferredHeight = -1;
    std::function<void(int)> saveHeight;
    int index = -1;
    QRubberBand* highlight = nullptr;
    void mark(bool on) {
        if (on && !highlight) {
            highlight=new QRubberBand(QRubberBand::Rectangle,this);
            highlight->setAttribute(Qt::WA_TransparentForMouseEvents);
        }
        if (highlight) {
            highlight->setGeometry(rect());
            highlight->setVisible(on);
        }
    }
    void resizeEvent(QResizeEvent* event) override {
        QFrame::resizeEvent(event);
        if (highlight) highlight->setGeometry(rect());
    }
    std::function<void(int)> moveTo;
    std::function<void()> selectFormula;
    QSize minimumSizeHint() const override { return withHeight(QFrame::minimumSizeHint()); }
    QSize sizeHint() const override { return withHeight(QFrame::sizeHint()); }
};

class Grip final : public QWidget {
    bool vertical_;
    QPoint origin_;
    int start_=0;
    std::function<int()> read_;
    std::function<void(int)> write_;
    int sign_;
public:
    Grip(QWidget* parent,QString label,bool vertical,int sign,
         std::function<int()> read,std::function<void(int)> write)
        : QWidget(parent),vertical_(vertical),read_(read),write_(write),sign_(sign) {
        setAccessibleName(label);
        setToolTip(label+" · Sürükleyin veya ok tuşlarını kullanın");
        setFocusPolicy(Qt::StrongFocus);
        setProperty("skipCustomButtonStyle",true);
        setCursor(vertical ? Qt::SizeVerCursor : Qt::SizeHorCursor);
        if (vertical) setFixedHeight(5); else setFixedWidth(6);
    }
    void paintEvent(QPaintEvent*) override {
        QPainter p(this);
        if (vertical_) {
            if (underMouse() || hasFocus())
                p.fillRect(0,property("onHeader").toBool() ? 0 : height()-2,width(),2,QColor("#2563eb"));
            return;
        }
        p.setPen(QPen(underMouse() || hasFocus() ? QColor("#2563eb") : QColor("#aebed0"),2,Qt::SolidLine,Qt::RoundCap));
        QPoint d=vertical_ ? QPoint(14,0) : QPoint(0,18);
        p.drawLine(rect().center()-d,rect().center()+d);
    }
    void enterEvent(QEnterEvent*) override { update(); }
    void leaveEvent(QEvent*) override { update(); }
    void mousePressEvent(QMouseEvent* e) override {
        if (e->button()!=Qt::LeftButton) return;
        origin_=e->globalPosition().toPoint();
        start_=read_();
    }
    void mouseMoveEvent(QMouseEvent* e) override {
        if (!(e->buttons()&Qt::LeftButton)) return;
        auto delta=e->globalPosition().toPoint()-origin_;
        write_(start_+sign_*(vertical_ ? delta.y() : delta.x()));
    }
    void keyPressEvent(QKeyEvent* e) override {
        if (e->key()==(vertical_ ? Qt::Key_Up : Qt::Key_Left)) write_(read_()-sign_*4);
        else if (e->key()==(vertical_ ? Qt::Key_Down : Qt::Key_Right)) write_(read_()+sign_*4);
        else if (e->key()==Qt::Key_Home) write_(0);
        else QWidget::keyPressEvent(e);
    }
};

class Margins final : public QObject {
    QWidget* host_;
    QSettings* settings_;
    QString prefix_;
    Grip* edges_[2]{};
    int sizes_[2]{};
    QMargins initial_;
    void arrange() {
        auto m=initial_;
        for (int i=0;i<2;++i) {
            int w=qMin(sizes_[i],host_->width()/6);
            if (i) m.setRight(w); else m.setLeft(w);
            const int x=qMax(0,w-6);
            // Keep both grips reachable even when adjacent margins are zero.
            const int y=host_->height()*(prefix_.endsWith("toolsMargins") ? 2 : 1)/3;
            edges_[i]->setGeometry(i ? host_->width()-6-x : x,y-28,6,56);
            edges_[i]->raise();
        }
        if (host_->layout()->contentsMargins()!=m) host_->layout()->setContentsMargins(m);
    }
public:
    Margins(QWidget* host,QSettings* settings,QString prefix,int initial=16)
        : QObject(host),host_(host),settings_(settings),prefix_(prefix),initial_(host->layout()->contentsMargins()) {
        for (int i=0;i<2;++i) {
            const auto key=prefix_+(i ? "/right" : "/left");
            sizes_[i]=qBound(0,settings_->value(key,initial).toInt(),300);
            edges_[i]=new Grip(host,i ? "Sağ boşluk" : "Sol boşluk",false,i ? -1 : 1,
                [this,i]{return qMin(sizes_[i],host_->width()/6);},
                [this,i,key](int n){
                    sizes_[i]=qBound(0,n,qMin(300,host_->width()/6));
                    settings_->setValue(key,sizes_[i]);
                    arrange();
                });
            edges_[i]->setObjectName(key);
        }
        host->installEventFilter(this);
        arrange();
    }
    bool eventFilter(QObject*,QEvent* e) override {
        if (e->type()==QEvent::Resize || e->type()==QEvent::Show) arrange();
        return false;
    }
};

class SectionBody final : public QWidget {
    QScrollArea* area_;
    int defaultHeight_;
    QPointer<Grip> grip_;
    QPointer<QWidget> header_;
    void placeGrip() {
        if (!grip_) return;
        const bool top=header_ && !header_->isHidden() && !isHidden();
        QWidget* host=top ? header_.data() : this;
        if (grip_->parentWidget()!=host) {
            grip_->setParent(host);
            grip_->setProperty("onHeader",top);
            grip_->show();
        }
        grip_->move(0,top ? 0 : height()-grip_->height());
        grip_->resize(host->width(),grip_->height());
        grip_->raise();
    }
    void resizeEvent(QResizeEvent* event) override {
        QWidget::resizeEvent(event);
        placeGrip();
    }
    void showEvent(QShowEvent* event) override {
        QWidget::showEvent(event);
        placeGrip();
    }
    void hideEvent(QHideEvent* event) override {
        QWidget::hideEvent(event);
        if (isHidden()) placeGrip();
    }
    bool eventFilter(QObject* object,QEvent* event) override {
        if (object==header_ && (event->type()==QEvent::Resize || event->type()==QEvent::Show
            || event->type()==QEvent::Hide)) placeGrip();
        return QWidget::eventFilter(object,event);
    }
    void resizeBody(int height) {
        area_->setFixedHeight(height);
        setFixedHeight(height);
    }
public:
    // A section ends at the next title. Without a visible title use its own lower edge.
    void resizeAt(QWidget* header) {
        header_=header;
        header->installEventFilter(this);
        placeGrip();
    }
    ~SectionBody() override {
        if (header_) header_->removeEventFilter(this);
        delete grip_.data();
    }
    void setExpanded(bool open) { area_->setVisible(open); }

    SectionBody(QWidget* body,QSettings* prefs,QString key,int maximum=1200,int initial=0)
        : area_(new QScrollArea(this)) {
        auto* box=new QVBoxLayout(this);
        box->setContentsMargins(0,0,0,0);
        box->setSpacing(0);
        area_->setObjectName(key+"/viewport");
        area_->setFrameShape(QFrame::NoFrame);
        area_->setWidgetResizable(true);
        // Let the viewport grow, but keep controls at their natural row spacing.
        auto* host=new QWidget();
        auto* contents=new QVBoxLayout(host);
        contents->setContentsMargins(0,0,0,0);
        contents->setSpacing(0);
        contents->addWidget(body,0,Qt::AlignTop);
        contents->addStretch(1);
        area_->setWidget(host);
        host->setAutoFillBackground(false);
        area_->viewport()->setAutoFillBackground(false);
        body->setAutoFillBackground(false);
        QSizePolicy policy(QSizePolicy::Ignored,QSizePolicy::Fixed);
        policy.setRetainSizeWhenHidden(true);
        area_->setSizePolicy(policy);
        area_->verticalScrollBar()->setFixedWidth(6);
        box->addWidget(area_);
        auto* grip=new Grip(this,"Bölüm yüksekliği",true,1,[this]{return area_->height();},
            [this,prefs,key,maximum](int n){
                const int height=n==0 ? defaultHeight_ : qBound(24,n,maximum);
                resizeBody(height);
                prefs->setValue(key,height);
            });
        grip->setObjectName(key);
        grip_=grip;
        setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);
        body->ensurePolished();
        defaultHeight_=qBound(24,initial ? initial : body->sizeHint().height(),qMin(460,maximum));
        const int saved=prefs->value(key,0).toInt();
        resizeBody(saved>0 ? qBound(24,saved,maximum) : defaultHeight_);
    }
};

// Scrolling over a list must never change its value.
class StillCombo : public QComboBox {
protected:
    void wheelEvent(QWheelEvent* event) override { event->ignore(); }
};

struct Grid {
    int pitch=20, opacity=35, gap=0;
    QColor color=QColor("#93afd2");
    QColor ink() const {
        auto c=color;
        c.setAlphaF(opacity/100.);
        return c;
    }
    void load(QSettings* prefs,const QString& prefix) {
        pitch=qBound(4,prefs->value(prefix+"/pitch",pitch).toInt(),120);
        opacity=qBound(0,prefs->value(prefix+"/opacity",35).toInt(),100);
        gap=qBound(0,prefs->value(prefix+"/gap",0).toInt(),60);
        color=QColor(prefs->value(prefix+"/color","#93afd2").toString());
    }
};

inline QWidget* gridControls(Grid* grid,QSettings* prefs,QString prefix,
                               std::function<void()> refresh,bool density=true,bool baseline=true) {
    auto* box=new QWidget();
    box->setObjectName(prefix);
    auto* form=new QGridLayout(box);
    form->setContentsMargins(4,2,4,2);
    form->setSpacing(4);
    auto number=[=](int row,QString label,QString name,int* value,int min,int max,QString unit){
        auto* combo=new StillCombo();
        combo->setObjectName(prefix+"/"+name);
        combo->setAccessibleName(label);
        combo->setEditable(true);
        combo->setInsertPolicy(QComboBox::NoInsert);
        combo->setCompleter(nullptr);
        combo->setFixedSize(82,25);
        for (int n=min;n<=max;++n) combo->addItem(QString::number(n)+unit,n);
        combo->setCurrentIndex(*value-min);
        auto apply=[=] {
            QString text=combo->currentText().trimmed();
            if (text.endsWith(unit.trimmed())) text.chop(unit.trimmed().size());
            bool valid=false;
            int n=text.trimmed().toInt(&valid);
            if (valid) *value=qBound(min,n,max);
            combo->setCurrentIndex(*value-min);
            combo->setEditText(combo->currentData().toString()+unit);
            if (prefs->value(combo->objectName(),-1).toInt()==*value) return;
            prefs->setValue(combo->objectName(),*value);
            refresh();
        };
        QObject::connect(combo,&QComboBox::activated,box,apply);
        QObject::connect(combo->lineEdit(),&QLineEdit::editingFinished,box,apply);
        form->addWidget(new QLabel(label),row,0);
        form->addWidget(combo,row,1);
    };
    if (density) number(0,"Grid aralığı","pitch",&grid->pitch,4,120," px");
    number(1,"Opaklık","opacity",&grid->opacity,0,100," %");
    if (baseline) number(2,"Yazı–çizgi aralığı","gap",&grid->gap,0,60," px");
    auto* color=new QPushButton();
    color->setAccessibleName("Grid rengi");
    color->setObjectName(prefix+"/color");
    color->setFixedSize(25,25);
    auto show=[=]{
        color->setToolTip(grid->color.name());
        color->setAccessibleDescription(grid->color.name());
        color->setStyleSheet(QString(
            "QPushButton {background:%1;border:1px solid #8494AA;border-radius:3px;padding:0;}"
            "QPushButton:hover,QPushButton:focus {border:2px solid #4583DA;}"
            "QPushButton::menu-indicator {image:none;width:0;}").arg(grid->color.name()));
    };
    show();
    auto choose=[=](QColor value) {
        if (!value.isValid() || grid->color==value) return;
        grid->color=value;
        prefs->setValue(prefix+"/color",value.name());
        show();
        refresh();
    };
    auto* menu=new QMenu(color);
    color->setMenu(menu);
    menu->addAction("Palet",color,[=]{
        QColorDialog picker(grid->color,box);
        picker.setOption(QColorDialog::DontUseNativeDialog);
        picker.setWindowFlags(Qt::Popup);
        if (picker.exec()==QDialog::Accepted) choose(picker.selectedColor());
    });
    menu->addSeparator();
    for (auto name : {"#93AFD2","#CBD5E1","#64748B","#000000","#FFFFFF","#2563EB",
                      "#0E7490","#047857","#D97706","#B91C1C","#7E22CE","#DB2777"}) {
        QColor value(name);
        QPixmap sample(16,16);
        sample.fill(value);
        menu->addAction(QIcon(sample),name,color,[=]{ choose(value); });
    }
    form->addWidget(new QLabel("Grid rengi"),3,0);
    form->addWidget(color,3,1);
    form->setColumnStretch(2,1);
    return box;
}
}
