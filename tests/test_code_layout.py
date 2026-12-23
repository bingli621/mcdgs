import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts/code_layout.py"


def test_the_figure_of_the_code_layout_names_what_is_in_the_code():
    """If it fails, change scripts/code_layout.py and run it: it draws the figure."""
    spec = importlib.util.spec_from_file_location("code_layout", SCRIPT)
    code_layout = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(code_layout)
    drawing, svg = code_layout.draw()
    assert code_layout.missing(drawing) == []
    assert code_layout.FIGURE.read_text() == svg  # the committed figure is the one it draws
    drawing.names.append(("mcstas", "Gone"))
    assert code_layout.missing(drawing) == ["mcstas: Gone"]
