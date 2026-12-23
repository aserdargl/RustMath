#pragma once

#include "rustmath_ffi.h"
#include "worksheet_controls.h"
#include <QFutureWatcher>
#include <QPromise>
#include <QThreadPool>

namespace worksheet_controls {

// Both editors use the same field definitions and result serialization.
class EngineeringPanel final : public QWidget {
    QJsonArray catalog_, operations_, results_;
    QHash<QString,QStringList> drafts_;
    QString id_;
    QVBoxLayout* fields_;
    QWidget* form_;
    std::function<QComboBox*()> newCombo_;
    QComboBox *group_, *operation_, *output_;
    QPushButton *run_, *insert_, *copy_;
    QPlainTextEdit* preview_;
    std::function<void(QString)> append_;
    QVector<std::function<QString()>> readers_;

    static QJsonDocument request(const char* input) {
        char* raw=rm_engineering(input);
        const auto doc=QJsonDocument::fromJson(QByteArray(raw));
        rm_free_str(raw);
        return doc;
    }

    QComboBox* choice(const char* name, const QString& label) {
        auto* box=newCombo_();
        box->setObjectName(name);
        box->setAccessibleName(label);
        box->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
        box->setMinimumContentsLength(4);
        box->setSizePolicy(QSizePolicy::Expanding,QSizePolicy::Fixed);
        box->setFixedHeight(25);
        return box;
    }

    QStringList values() const {
        QStringList data;
        for (const auto& read : readers_) data.append(read());
        return data;
    }

    void clearResults() {
        results_=QJsonArray();
        output_->clear();
        output_->hide();
        preview_->clear();
        preview_->hide();
        insert_->setEnabled(false);
        copy_->setEnabled(false);
    }

    void display(int index) {
        if (index<0 || index>=results_.size()) return;
        const auto value=results_[index].toObject();
        preview_->setPlainText(value["text"].toString());
        const bool fits=!value["latex"].toString().isEmpty();
        insert_->setEnabled(fits);
        insert_->setToolTip(fits ? "Seçili sonucu yeni denklem satırına ekle"
                                 : "256 elemandan büyük sonuçları kopyalayabilirsiniz.");
        copy_->setEnabled(true);
    }

    void loadFields(int index,bool reset=false) {
        if (index<0 || index>=operations_.size()) return;
        if (!id_.isEmpty()) drafts_[id_]=values();
        const auto op=operations_[index].toArray();
        id_=op[0].toString();
        if (reset) drafts_.remove(id_);
        readers_.clear();
        while (auto* item=fields_->takeAt(0)) {
            delete item->widget();
            delete item;
        }
        clearResults();
        const auto draft=drafts_.value(id_);
        for (const auto& entry : op[2].toArray()) {
            const auto spec=entry.toArray();
            const auto label=spec[0].toString();
            const auto initial=draft.value(readers_.size(),spec[1].toString());
            auto* caption=new QLabel(label);
            caption->setWordWrap(true);
            caption->setTextFormat(Qt::PlainText);
            fields_->addWidget(caption);
            QWidget* input=nullptr;
            if (spec.size()>2) {
                auto* combo=choice("EngineeringChoice",label);
                for (const auto& v : spec[2].toArray()) combo->addItem(v.toString());
                combo->setCurrentText(initial);
                connect(combo,&QComboBox::currentIndexChanged,this,[this]{clearResults();});
                readers_.append([combo]{return combo->currentText();});
                input=combo;
            } else if (spec[1].toString().contains(';')) {
                auto* edit=new QPlainTextEdit(initial);
                edit->setTabChangesFocus(true);
                edit->setFixedHeight(48);
                edit->setToolTip("Satırları noktalı virgülle veya Enter ile ayırın.");
                connect(edit,&QPlainTextEdit::textChanged,this,[this]{clearResults();});
                readers_.append([edit]{return edit->toPlainText();});
                input=edit;
            } else {
                auto* edit=new QLineEdit(initial);
                edit->setFixedHeight(25);
                connect(edit,&QLineEdit::textChanged,this,[this]{clearResults();});
                connect(edit,&QLineEdit::returnPressed,run_,&QPushButton::click);
                readers_.append([edit]{return edit->text();});
                input=edit;
            }
            input->setObjectName(QString("EngineeringField%1").arg(readers_.size()));
            input->setAccessibleName(label);
            caption->setBuddy(input);
            fields_->addWidget(input);
        }
    }

    void selectGroup(int index) {
        if (index<0) return;
        operations_=catalog_[index].toArray()[1].toArray();
        QSignalBlocker block(operation_);
        operation_->clear();
        for (const auto& op : operations_) operation_->addItem(op.toArray()[1].toString(),op.toArray()[0].toString());
        loadFields(0);
    }

    void calculate() {
        clearResults();
        const auto data=QJsonDocument(QJsonArray{id_,QJsonArray::fromStringList(values())}).toJson(QJsonDocument::Compact);
        form_->setEnabled(false);
        run_->setEnabled(false);
        run_->setText("Hesaplanıyor…");
        // Workers own only a copy of the input. Closing a workbook disconnects its watcher.
        auto* watcher=new QFutureWatcher<QJsonObject>(this);
        connect(watcher,&QFutureWatcher<QJsonObject>::finished,this,[this,watcher] {
            const auto response=watcher->result();
            watcher->deleteLater();
            form_->setEnabled(true);
            run_->setEnabled(true);
            run_->setText("Hesapla");
            results_=response["results"].toArray();
            preview_->show();
            if (results_.isEmpty()) {
                preview_->setPlainText(response["error"].toString("Sonuç alınamadı."));
                return;
            }
            for (const auto& entry : results_) output_->addItem(entry.toObject()["name"].toString());
            output_->show();
            display(0);
            for (QWidget* host=parentWidget();host;host=host->parentWidget()) {
                if (auto* area=qobject_cast<QScrollArea*>(host))
                    area->ensureWidgetVisible(insert_,4,6);
            }
        });
        QPromise<QJsonObject> promise;
        watcher->setFuture(promise.future());
        QThreadPool::globalInstance()->start([data,p=std::move(promise)]() mutable {
            p.start();
            p.addResult(request(data.constData()).object());
            p.finish();
        });
    }

public:
    explicit EngineeringPanel(std::function<void(QString)> append,
                              std::function<QComboBox*()> newCombo=[] {return new StillCombo();})
        :newCombo_(std::move(newCombo)),append_(std::move(append)) {
        setObjectName("EngineeringPanel");
        setStyleSheet("QPlainTextEdit {background:white; color:#334155; border:1px solid #C6D1DE;"
                      " border-radius:5px; font:9.5pt 'Segoe UI'; padding:0 2px;}"
                      "QPlainTextEdit:focus {border-color:#3470C4;}");
        catalog_=request(nullptr).array();
        auto* main=new QVBoxLayout(this);
        main->setContentsMargins(3,3,3,6);
        main->setSpacing(5);
        form_=new QWidget();
        auto* inputs=new QVBoxLayout(form_);
        inputs->setContentsMargins(0,0,0,0);
        inputs->setSpacing(4);
        auto* line=new QHBoxLayout();
        group_=choice("EngineeringGroup","Mühendislik alanı");
        for (const auto& group : catalog_) group_->addItem(group.toArray()[0].toString());
        line->addWidget(group_,1);
        auto* reset=new QPushButton("Örnek");
        reset->setFixedSize(58,25);
        reset->setToolTip("Seçili işlemin örnek değerlerini geri yükle");
        line->addWidget(reset);
        inputs->addLayout(line);
        operation_=choice("EngineeringOperation","İşlem");
        inputs->addWidget(operation_);
        auto* hint=new QLabel("Değerleri boşlukla, satırları ; ile ayırın.");
        hint->setWordWrap(true);
        hint->setStyleSheet("color:#526378; font-size:11px;");
        inputs->addWidget(hint);
        fields_=new QVBoxLayout();
        fields_->setSpacing(3);
        inputs->addLayout(fields_);
        main->addWidget(form_);
        run_=new QPushButton("Hesapla");
        run_->setObjectName("EngineeringRun");
        run_->setFixedHeight(25);
        main->addWidget(run_);
        output_=choice("EngineeringOutput","Sonuç");
        main->addWidget(output_);
        preview_=new QPlainTextEdit();
        preview_->setObjectName("EngineeringPreview");
        preview_->setReadOnly(true);
        preview_->setAccessibleName("Hesaplama sonucu");
        preview_->setFixedHeight(64);
        preview_->setTabChangesFocus(true);
        main->addWidget(preview_);
        auto* actions=new QHBoxLayout();
        copy_=new QPushButton("Kopyala");
        insert_=new QPushButton("Yeni satıra ekle");
        insert_->setObjectName("EngineeringInsert");
        for (auto* b : {copy_,insert_}) {
            b->setFixedHeight(25);
            actions->addWidget(b);
        }
        main->addLayout(actions);
        connect(group_,&QComboBox::currentIndexChanged,this,[this](int i){selectGroup(i);});
        connect(operation_,&QComboBox::currentIndexChanged,this,[this](int i){loadFields(i);});
        connect(reset,&QPushButton::clicked,this,[this]{loadFields(operation_->currentIndex(),true);});
        connect(run_,&QPushButton::clicked,this,&EngineeringPanel::calculate);
        connect(output_,&QComboBox::currentIndexChanged,this,&EngineeringPanel::display);
        connect(copy_,&QPushButton::clicked,this,[this]{QApplication::clipboard()->setText(preview_->toPlainText());});
        connect(insert_,&QPushButton::clicked,this,[this]{
            const int i=output_->currentIndex();
            if (i>=0) append_(results_[i].toObject()["latex"].toString());
        });
        selectGroup(0);
    }
};
} // namespace worksheet_controls
