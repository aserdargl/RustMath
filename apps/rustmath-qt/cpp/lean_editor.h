#pragma once
#include <QFontDatabase>
#include <QMenu>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QRegularExpression>
#include <QSettings>
#include <QSyntaxHighlighter>

namespace lean_editor {
class Highlighter final : public QSyntaxHighlighter {
public:
    explicit Highlighter(QTextDocument *doc) : QSyntaxHighlighter(doc) {}
private:
    void highlightBlock(const QString &text) override {
        static const QRegularExpression tokens(QStringLiteral(
            R"rx((?<comment>--.*)|(?<opening>/-)|(?<string>"(?:[^"\\]|\\.)*(?:"|$)|'(?:[^'\\]|\\.)')|(?<command>#[\w!?]+)|(?<keyword>\b(?:abbrev|axiom|by|class|def|deriving|do|else|end|example|export|for|fun|have|if|import|in|inductive|instance|let|match|namespace|noncomputable|opaque|open|partial|private|protected|return|section|set_option|structure|theorem|lemma|then|universe|unsafe|variable|variables|where|with|mutual|notation|macro|syntax|local|scoped|infix|prefix|postfix|show|from|suffices)\b)|(?<tactic>\b(?:intro|intros|apply|exact|refine|rw|rwa|rewrite|simp|simpa|simp_all|dsimp|rfl|trivial|assumption|constructor|cases|rcases|obtain|induction|contradiction|use|ext|calc|ring|ring_nf|linarith|nlinarith|norm_num|omega|decide|native_decide|aesop|unfold|change|specialize|revert|clear|congr|convert|field_simp|positivity|funext|sorry|admit|split|first|repeat|all_goals|focus|case)\b)|(?<type>\b(?:Nat|Int|Real|Rat|Float|Bool|String|Char|List|Array|Option|Prop|Type|Sort|Set|Fin|Unit|True|False|Complex|Matrix|Vector|Finset|Prod|Sum)\b|[ℕℤℚℝℂ])|(?<number>\b(?:0[xX][\da-fA-F_]+|0[bB][01_]+|\d[\d_]*(?:\.\d+)?(?:[eE][+-]?\d+)?))|(?<function>(?:(?<=def )|(?<=theorem )|(?<=lemma )|(?<=abbrev )|(?<=\.))[\p{L}_][\w'!?]*|\b(?:sin|cos|tan|log|exp|sqrt|abs|max|min|map|filter|sum|id|succ|print|factorial)\b|\b[\p{L}_][\w'!?]*(?=\s*\())|(?<operator>:=|=>|->|<-|<;>|↔|[∀∃λ→←∧∨¬∈∉⊆∪∩≤≥≠=+*/^<>∑∏∫-]))rx"), QRegularExpression::UseUnicodePropertiesOption);
        static const QRegularExpression delimiters("/-|-/");
        static const QMap<QString,QColor> colors{
            {"comment", QColor("#55705A")},
            {"string", QColor("#A14118")},
            {"command", QColor("#963477")},
            {"keyword", QColor("#174EB6")},
            {"tactic", QColor("#7732A8")},
            {"type", QColor("#007267")},
            {"number", QColor("#9B4800")},
            {"function", QColor("#006997")},
            {"operator", QColor("#AC3152")},
        };
        int depth = qMax(0, previousBlockState());
        qsizetype pos = 0;
        while (pos < text.size()) {
            const auto match = depth ? QRegularExpressionMatch() : tokens.match(text, pos);
            if (!depth && !match.hasMatch()) break;
            if (depth || match.hasCaptured("opening")) {
                const auto start = depth ? pos : match.capturedStart();
                if (!depth) { ++depth; pos = match.capturedEnd(); }
                while (depth) {
                    const auto delimiter = delimiters.match(text, pos);
                    if (!delimiter.hasMatch()) { pos = text.size(); break; }
                    depth += delimiter.captured() == "/-" ? 1 : -1;
                    pos = delimiter.capturedEnd();
                }
                setFormat(int(start), int(pos-start), colors.value("comment"));
            } else {
                pos = match.capturedEnd();
                for (auto it = colors.cbegin(); it != colors.cend(); ++it)
                    if (match.hasCaptured(it.key())) {
                        setFormat(int(match.capturedStart()), int(match.capturedLength()), it.value());
                        break;
                    }
            }
        }
        setCurrentBlockState(depth);
    }
};

inline void install(QPlainTextEdit *edit, QPushButton *button, QSettings *settings, bool tr) {
    new Highlighter(edit->document());
    if (!settings) settings = new QSettings("RustMath", "Studio", edit);
    const auto initial = edit->font();
    const QString key = edit->objectName() == "RustMathLeanCode" ? "rustMath/leanCodeFont" : "lean/codeFont";
    const QString baseStyle = edit->styleSheet();
    auto apply = [=](const QFont &font) {
        // Host stylesheets can impose their own font on every descendant.
        QString family = font.family();
        family.replace("'", "\\'");
        edit->setStyleSheet(baseStyle + QString(
            " QPlainTextEdit#%1 { font-family: '%2'; font-size: %3pt; font-weight: %4; font-style: %5; }")
            .arg(edit->objectName(), family, QString::number(font.pointSizeF()),
                 font.bold() ? "bold" : "normal", font.italic() ? "italic" : "normal"));
        edit->setFont(font);
        edit->setTabStopDistance(2 * edit->fontMetrics().horizontalAdvance(' '));
    };
    apply(settings->value(key, initial).value<QFont>());
    button->setText("Aa");
    button->setObjectName("LeanCodeFont");
    button->setToolTip(tr ? "Kod yazı tipi ve biçimi" : "Code font and style");
    button->setAccessibleName(button->toolTip());
    QObject::connect(button, &QPushButton::clicked, edit, [=] {
        auto *menu = new QMenu(button);
        menu->setAttribute(Qt::WA_DeleteOnClose);
        auto add = [=](QMenu *parent, QString title, bool checked, QFont font) {
            auto *action = parent->addAction(title);
            action->setCheckable(true);
            action->setChecked(checked);
            QObject::connect(action, &QAction::triggered, edit, [=] {
                apply(font);
                settings->setValue(key, font);
            });
        };
        const auto current = edit->font();
        auto *families = menu->addMenu(tr ? "Yazı tipi" : "Font family");
        families->setStyleSheet("QMenu { menu-scrollable: 1; }");
        for (const auto &name : QFontDatabase::families()) {
            auto font = current;
            font.setFamily(name);
            add(families, name, name == current.family(), font);
        }
        auto *sizes = menu->addMenu(tr ? "Punto" : "Size");
        for (double size : {8.,9.,9.5,10.,11.,12.,13.,14.,15.,16.,18.,20.,22.,24.,28.,32.,36.,48.}) {
            auto font = current;
            font.setPointSizeF(size);
            add(sizes, QString::number(size)+" pt", size == current.pointSizeF(), font);
        }
        auto bold = current, italic = current;
        bold.setBold(!current.bold());
        italic.setItalic(!current.italic());
        add(menu, tr ? "Kalın" : "Bold", current.bold(), bold);
        add(menu, tr ? "İtalik" : "Italic", current.italic(), italic);
        menu->addSeparator();
        auto *reset = menu->addAction(tr ? "Varsayılana dön" : "Reset font");
        QObject::connect(reset, &QAction::triggered, edit, [=] { settings->remove(key); apply(initial); });
        menu->popup(button->mapToGlobal(QPoint(0,button->height())));
    });
}
} // namespace lean_editor
