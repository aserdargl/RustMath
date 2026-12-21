"""Lean display formatting. Positions from QRegularExpression use Qt UTF-16 offsets."""
from PyQt6.QtCore import QRegularExpression, Qt
from PyQt6.QtGui import QColor, QFont, QFontDatabase, QSyntaxHighlighter
from PyQt6.QtWidgets import QMenu


class LeanHighlighter(QSyntaxHighlighter):
    tokens = QRegularExpression(
        r"""(?<comment>--.*)|(?<opening>/-)|(?<string>"(?:[^"\\]|\\.)*(?:"|$)|'(?:[^'\\]|\\.)')|(?<command>#[\w!?]+)|(?<keyword>\b(?:abbrev|axiom|by|class|def|deriving|do|else|end|example|export|for|fun|have|if|import|in|inductive|instance|let|match|namespace|noncomputable|opaque|open|partial|private|protected|return|section|set_option|structure|theorem|lemma|then|universe|unsafe|variable|variables|where|with|mutual|notation|macro|syntax|local|scoped|infix|prefix|postfix|show|from|suffices)\b)|(?<tactic>\b(?:intro|intros|apply|exact|refine|rw|rwa|rewrite|simp|simpa|simp_all|dsimp|rfl|trivial|assumption|constructor|cases|rcases|obtain|induction|contradiction|use|ext|calc|ring|ring_nf|linarith|nlinarith|norm_num|omega|decide|native_decide|aesop|unfold|change|specialize|revert|clear|congr|convert|field_simp|positivity|funext|sorry|admit|split|first|repeat|all_goals|focus|case)\b)|(?<type>\b(?:Nat|Int|Real|Rat|Float|Bool|String|Char|List|Array|Option|Prop|Type|Sort|Set|Fin|Unit|True|False|Complex|Matrix|Vector|Finset|Prod|Sum)\b|[ℕℤℚℝℂ])|(?<number>\b(?:0[xX][\da-fA-F_]+|0[bB][01_]+|\d[\d_]*(?:\.\d+)?(?:[eE][+-]?\d+)?))|(?<function>(?:(?<=def )|(?<=theorem )|(?<=lemma )|(?<=abbrev )|(?<=\.))[\p{L}_][\w'!?]*|\b(?:sin|cos|tan|log|exp|sqrt|abs|max|min|map|filter|sum|id|succ|print|factorial)\b|\b[\p{L}_][\w'!?]*(?=\s*\())|(?<operator>:=|=>|->|<-|<;>|↔|[∀∃λ→←∧∨¬∈∉⊆∪∩≤≥≠=+*/^<>∑∏∫-])""",
        QRegularExpression.PatternOption.UseUnicodePropertiesOption,
    )
    delimiters = QRegularExpression("/-|-/")
    colors = {name: QColor(value) for name, value in {
        "comment": "#55705A",
        "string": "#A14118",
        "command": "#963477",
        "keyword": "#174EB6",
        "tactic": "#7732A8",
        "type": "#007267",
        "number": "#9B4800",
        "function": "#006997",
        "operator": "#AC3152",
    }.items()}

    def highlightBlock(self, text):
        depth = max(0, self.previousBlockState())
        offset = 0
        length = len(text.encode("utf-16-le", "surrogatepass")) // 2
        while offset < length:
            if not depth:
                match = self.tokens.match(text, offset)
                if not match.hasMatch():
                    break
                start, offset = match.capturedStart(), match.capturedEnd()
                if not match.hasCaptured("opening"):
                    name = next(key for key in self.colors if match.hasCaptured(key))
                    self.setFormat(start, offset - start, self.colors[name])
                    continue
                depth = 1
            else:
                start = offset
            while depth:
                delimiter = self.delimiters.match(text, offset)
                if not delimiter.hasMatch():
                    offset = length
                    break
                depth += 1 if delimiter.captured() == "/-" else -1
                offset = delimiter.capturedEnd()
            self.setFormat(start, offset - start, self.colors["comment"])
        self.setCurrentBlockState(depth)


def bind_font(button, editors, settings, turkish=True, *, context=False):
    key = "lean/codeFont"
    default = editors[0].font()

    def apply(font, save=True):
        for editor in editors:
            editor.setFont(font)
            editor.setTabStopDistance(2 * editor.fontMetrics().horizontalAdvance(" "))
        if save and settings is not None:
            settings.setValue(key, font)

    def populate(menu):
        current = editors[0].font()

        def add(parent, label, selected, setter, value):
            action = parent.addAction(label)
            action.setCheckable(True)
            action.setChecked(selected)

            def change():
                font = QFont(current)
                setter(font, value)
                apply(font)
            action.triggered.connect(change)

        families = menu.addMenu("Yazı tipi" if turkish else "Font family")
        families.setStyleSheet("QMenu { menu-scrollable: 1; }")
        for family in QFontDatabase.families():
            add(families, family, family == current.family(), QFont.setFamily, family)
        sizes = menu.addMenu("Punto" if turkish else "Size")
        for size in (8, 9, 9.5, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 24, 28, 32, 36, 48):
            add(sizes, f"{size} pt", size == current.pointSizeF(), QFont.setPointSizeF, size)
        add(menu, "Kalın" if turkish else "Bold", current.bold(), QFont.setBold, not current.bold())
        add(menu, "İtalik" if turkish else "Italic", current.italic(), QFont.setItalic, not current.italic())
        menu.addSeparator()
        menu.addAction("Varsayılana dön" if turkish else "Reset font", lambda: apply(default))
    font = settings.value(key, default) if settings is not None else default
    apply(font if isinstance(font, QFont) else default, False)
    if context:
        return populate

    def show_menu():
        menu = QMenu(button)
        menu.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        populate(menu)
        menu.popup(button.mapToGlobal(button.rect().bottomLeft()))

    button.setToolTip("Kod yazı tipi ve biçimi" if turkish else "Code font and style")
    button.setAccessibleName(button.toolTip())
    button.clicked.connect(show_menu)
