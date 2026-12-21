"""Structural keyboard actions shared by the Qt canvas and hosted formula fields."""

_MOVEMENT = {"left": "move_left", "right": "move_right", "home": "move_home", "end": "move_end"}
_NAVIGATION = {"up": "move_up", "down": "move_down", "select_all": "select_all", "escape": "cancel_command_mode"}


def edit_formula(engine, action, *, text="", extend=False, smart_superscript=False):
    """Apply one Studio action and return whether it can change the formula."""
    if action in _MOVEMENT:
        getattr(engine, _MOVEMENT[action])(extend)
    elif action in _NAVIGATION:
        getattr(engine, _NAVIGATION[action])()
    elif action == "tab":
        engine.tab_next(extend)
    elif action == "enter":
        if engine.is_in_command_mode():
            return engine.commit_command_mode()
    elif action == "type":
        engine.insert_char(text, smart_superscript)
        return True
    elif action == "paste":
        engine.paste_text(text)
        return True
    elif action == "backspace":
        engine.backspace()
        return True
    elif action == "delete":
        engine.delete_forward()
        return True
    elif action == "clear":
        engine.clear()
        return True
    elif action == "undo":
        return engine.undo()
    elif action == "redo":
        return engine.redo()
    else:
        raise ValueError("Unknown RustMath keyboard action.")
    return False


KEY_ACTIONS = frozenset({
    *_MOVEMENT, *_NAVIGATION, "tab", "enter", "type", "paste", "backspace", "delete", "clear", "undo", "redo",
})


def choose_formula_command(engine, suggestion):
    """Insert an item selected from the current command list."""
    engine.cancel_command_mode()
    if suggestion.get("insert_value"):
        engine.paste_text(suggestion["insert_value"])
    else:
        engine.insert_command(suggestion["name"])
