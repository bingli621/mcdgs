"""Draw the figure of docs/code-layout.md: the packages of mcdgs, their main classes and functions,
and how they work together.

    pixi run python scripts/code_layout.py

writes docs/figures/code-layout.svg, which the page includes inline, so that its colors follow the
light and the dark theme. Remake it when the structure of the code changes: edit the band below that
holds the package, run the script and look at the page in both themes. The script stops if a name in
the figure is no longer in its package, and a test runs the same check. A new class or a new
connection it cannot know: read the arrows as sentences and compare them with the code.

The figure has five bands, from top to bottom: describe an instrument (samples, core, instruments),
simulate it (mcstas, tof, io), reduce the data (reduction), measure a sample with all of these
(measurement), study it (diagnostics). A package is a large box, a class or function a small one, with a few words on what it is. A solid arrow has a
verb, as in "Simulation returns a Run"; a dashed one carries data. All positions are in px of the
viewBox.
"""

import re
from pathlib import Path

ROOT = Path(__file__).parents[1]
FIGURE = ROOT / "docs/figures/code-layout.svg"
PACKAGES = ROOT / "src/mcdgs"

LEFT = 4  # of the figure
WIDTH = 752  # of its content
ROW = 34  # the height of a box with one name
GAP = 6  # between the head of an arrow and the box it points to

LABEL = (
    "How the packages of mcdgs work together: samples make components and instruments are "
    "instruments of core; mcstas, tof and io take any instrument; reduction gives the energy and "
    "momentum transfer of the neutrons; measurement runs a sample on an instrument and reduces it; "
    "diagnostics draws it for each page of the documentation"
)
STYLE = """\
#layout{display:block;width:100%;height:auto;font-family:inherit}
#layout rect{fill:var(--md-code-bg-color);stroke:var(--md-default-fg-color--lighter);stroke-width:1}
#layout .main{stroke:var(--md-typeset-a-color);stroke-width:1.5}
#layout .in{fill:var(--md-default-bg-color)}
#layout text{fill:var(--md-default-fg-color);font-size:10.5px}
#layout .name{font-size:15px;font-weight:700}
#layout .note{fill:var(--md-default-fg-color--light)}
#layout .code,#layout .module{font-family:var(--md-code-font-family,monospace)}
#layout .code{fill:var(--md-typeset-a-color)}
#layout .mid{text-anchor:middle}
#layout .end{text-anchor:end}
#layout .arrow{fill:none;stroke:var(--md-default-fg-color--light);stroke-width:1.3}
#layout .data{stroke-dasharray:4 3}
#layout marker path{fill:var(--md-default-fg-color--light)}"""
HEAD = (
    '<defs><marker id="layout-head" viewBox="0 0 8 8" refX="4" refY="4" markerWidth="6" '
    'markerHeight="6" orient="auto"><path d="M0 0L8 4L0 8Z"/></marker></defs>'
)


class Drawing:
    """The elements of the figure, and the names in it by package."""

    def __init__(self) -> None:
        self.packages: list[str] = []  # their boxes, below all the rest: arrows cross them
        self.elements: list[str] = []
        self.names: list[tuple[str, str]] = []  # (package, class or function)
        self.modules: list[tuple[str, str]] = []  # (package, module)
        self.package = ""  # the one drawn last, which the next names belong to

    def rect(self, kind: str, x: float, y: float, width: float, height: float, r: int) -> None:
        self.elements.append(
            f'<rect class="{kind}" x="{x:g}" y="{y:g}" width="{width:g}" height="{height:g}" '
            f'rx="{r}"/>'
        )

    def text(self, kind: str, x: float, y: float, text: str) -> None:
        self.elements.append(f'<text class="{kind}" x="{x:g}" y="{y:g}">{text}</text>')

    def start(
        self, name: str, x: float, y: float, width: float, height: float, *notes: str, main=False
    ) -> None:
        """Draw the box of a package, with lines on what it is. Then draw what is in it."""
        self.package = name
        self.rect("main" if main else "package", x, y, width, height, 8)
        self.packages.append(self.elements.pop())
        self.text("name", x + 10, y + 20, name)
        for i, note in enumerate(notes):
            self.text("note", x + 10, y + 35 + 13 * i, note)

    def box(self, x: float, y: float, width: float, names: str, note: str) -> None:
        """Draw a box in the last package: its classes or functions, one per word, and a note."""
        lines = names.split()
        self.rect("in", x, y, width, 20 + 14 * len(lines), 5)
        for i, line in enumerate(lines):
            self.text("code mid", x + width / 2, y + 14 + 14 * i, line)
        self.text("note mid", x + width / 2, y + 13 + 14 * len(lines), note)
        self.names += [(self.package, line.removesuffix("()")) for line in lines]

    def arrow(self, path: str, kind: str = "arrow", head: bool = True) -> None:
        end = ' marker-end="url(#layout-head)"' if head else ""
        self.elements.append(f'<path class="{kind}" d="{path}"{end}/>')

    def across(self, start: float, end: float, y: float, verb: str) -> None:
        """Draw an arrow between two boxes side by side, from one edge to the other."""
        self.arrow(f"M{start:g} {y:g}H{end + (GAP if end < start else -GAP):g}")
        self.text("note mid", (start + end) / 2, y - 6, verb)

    def down(
        self, x: float, start: float, end: float, verb: str, y: float, before: bool = False
    ) -> None:
        """Draw an arrow down between two boxes, its verb at ``y``, after or ``before`` it."""
        self.arrow(f"M{x:g} {start:g}V{end - GAP:g}")
        self.text("note end" if before else "note", x - 6 if before else x + 6, y, verb)

    def svg(self, height: float) -> str:
        view = f'viewBox="0 0 {WIDTH + 2 * LEFT} {height:g}" role="img" aria-label="{LABEL}"'
        start = f'<svg id="layout" xmlns="http://www.w3.org/2000/svg" {view}>'
        style = f"<style>\n{STYLE}\n</style>"
        return "\n".join([start, style, HEAD, *self.packages, *self.elements, "</svg>\n"])


def describe(d: Drawing, top: float) -> None:
    """Draw samples, core and instruments, side by side."""
    height = 196
    line = top + 89  # the arrows into Component and Instrument

    d.start("samples", LEFT, top, 136, height, "ready-made samples")
    d.box(LEFT + 10, top + 56, 116, "vanadium() al2o3() la2ni7()", "elastic")
    d.box(LEFT + 10, top + 124, 116, "lead() powder_magnon() crystal_magnon()", "inelastic")

    core = LEFT + 194
    d.start("core", core, top, 352, height, "what every instrument is made of", main=True)
    d.box(core + 12, top + 72, 130, "Component", "one McStas component")
    d.box(core + 230, top + 72, 110, "Instrument", "in beam order")
    d.box(core + 230, top + 10, 110, "ParamDict", "its parameters")
    d.text("note", core + 12, top + 126, "its subclasses, among them:")
    subclasses = (
        "ESS_butterfly, Guide_gravity,",
        "NXdisk_chopper, Monitor_nD,",
        "Isotropic_Sqw, Single_crystal",
    )
    for i, names in enumerate(subclasses):
        d.text("code", core + 12, top + 142 + 14 * i, names)
        d.names += [("core", name) for name in re.findall(r"\w+", names)]

    instruments = core + 410
    width = LEFT + WIDTH - instruments
    d.start("instruments", instruments, top, width, height, "one folder for each")
    d.box(instruments + 10, top + 66, width - 20, "TRex CSPEC LET", "from source to detector")
    d.box(instruments + 10, top + 152, width - 20, "TRexCtrlParams", "mode, wavelength, ...")

    d.across(LEFT + 126, core + 12, line, "make a")
    d.arrow(f"M{LEFT + 126} {top + 155}H{LEFT + 160}V{line}", head=False)  # the inelastic ones
    d.across(instruments + 10, core + 340, line, "are an")
    d.across(core + 230, core + 142, line, "holds its")
    d.arrow(f"M{core + 285} {top + 72}V{top + 10 + ROW + GAP}")
    d.text("note", core + 291, top + 62, "has")
    d.down(instruments + width / 2, top + 128, top + 152, "set by", top + 142)

    # from Instrument to what takes one, in the packages of the next band
    x, bus, below = core + 285, top + 222, top + 302
    d.arrow(f"M{x} {top + 106}V{bus}", head=False)
    d.arrow(f"M{x} {bus}H{LEFT + 339}V{below - GAP}")  # Simulation
    d.arrow(f"M{x} {bus}H{LEFT + 634}V{below + 24}h{GAP - 12}")  # the diagrams of tof
    d.arrow(f"M{LEFT + 634} {below + 24}V{below + 93}h{GAP - 12}")  # build_tof
    d.arrow(f"M{LEFT + 634} {bus}H{LEFT + 736}V{below + 14 - GAP}")  # save
    d.text("note end", x - 8, bus - 8, "any Instrument, such as TRex, goes into")


def simulate(d: Drawing, top: float, height: float) -> None:
    """Draw mcstas, tof and io, side by side."""
    rows = [top + 54, top + 122, top + 190, top + 254]
    x = LEFT

    d.start(
        "mcstas",
        x,
        top,
        446,
        height,
        "draws and runs any instrument in McStas, and reads the output",
    )
    d.box(x + 10, rows[0], 164, "McStasScriptDiagnostics", "rays and views of McStasScript")
    d.box(x + 242, rows[0], 194, "Simulation", "runs, scans, runs split at an arm")
    d.box(x + 10, rows[1], 122, "OutdatedRunError", "stops a stale redraw")
    d.box(x + 172, rows[1], 92, "McdgsInstr", "the .instr file")
    d.box(x + 286, rows[1], 86, "Workspace", "the folders")
    d.box(x + 122, rows[2], 92, "RunType", "run, scan, ...")
    d.box(x + 286, rows[2], 150, "Run", "the record of a run")
    d.box(x + 72, rows[3], 142, "read_mcstas_maps()", "monitors, in scipp")
    d.box(x + 286, rows[3], 150, "read_events()", "neutrons, in scipp")
    d.across(x + 174, x + 242, rows[0] + 17, "runs")
    d.arrow(f"M{x + 242} {rows[0] + 27}H{x + 186}v19H{x + 71}V{rows[1] - GAP}")
    d.text("note", x + 77, rows[0] + 60, "raises")
    d.down(x + 254, rows[0] + ROW, rows[1], "builds", rows[0] + 59, before=True)
    d.down(x + 329, rows[0] + ROW, rows[1], "works in", rows[0] + 59)
    d.down(x + 408, rows[0] + ROW, rows[2], "returns", rows[1] + 54, before=True)
    d.down(x + 316, rows[1] + ROW, rows[2], "lists", rows[1] + 54, before=True)
    d.across(x + 286, x + 214, rows[2] + 17, "has a")
    d.down(x + 361, rows[2] + ROW, rows[3], "read by", rows[2] + 53)
    d.arrow(f"M{x + 361} {rows[2] + 46}H{x + 232}V{rows[3] + 17}H{x + 214 + GAP}")

    x = LEFT + 460
    d.start("tof", x, top, 182, height, "the choppers, without optics")
    d.box(x + 10, rows[0], 152, "acceptance_diagram() time_distance_diagram()", "figures")
    d.box(x + 10, rows[1] + 8, 152, "build_tof()", "a Model of the package tof")
    d.box(x + 10, rows[3], 152, "read_tof_maps()", "in the bins of a monitor")
    d.down(x + 86, rows[1] + 8 + ROW, rows[3], "once run", rows[2] + 20)

    x = LEFT + 656
    d.start("io", x, top, 96, height, "a record", "to read")
    d.box(x + 8, rows[0] + 14, 80, "save()", "YAML")

    # the data, to the functions of the next band
    end = top + height + 44 + 52 - GAP
    d.arrow(f"M{LEFT + 196} {rows[3] + ROW}V{end}", "arrow data")
    d.text("note", LEFT + 204, top + height + 26, "maps")
    d.arrow(f"M{LEFT + 361} {rows[3] + ROW}V{top + height + 32}H{LEFT + 549}V{end}", "arrow data")
    d.text("note", LEFT + 369, top + height + 26, "neutrons")


def reduce(d: Drawing, top: float) -> None:
    """Draw reduction."""
    x, y = LEFT, top + 52
    d.start("reduction", x, top, WIDTH, 100, "Ei, E and Q, and", "their coverage")
    d.box(x + 142, y, 108, "Patches", "on a monitor map")
    d.box(x + 304, y, 124, "subpulse_flight()", "Ei of each sub-pulse")
    d.box(x + 480, y, 132, "normalized_events()", "E and Q of neutrons")
    d.box(x + 632, y, 110, "q_e_maps()", "S(Q, E) of neutrons")
    d.across(x + 250, x + 304, y + 17, "timed by")
    d.across(x + 428, x + 480, y + 17, "used by")
    # to Reduced in the next band, and past it to analyze
    d.arrow(f"M{x + 557} {y + ROW}V{top + 144 + 52 - GAP}", "arrow data")
    d.text("note", x + 563, top + 126, "neutrons")
    d.down(x + 687, y + ROW, top + 312 + 73, "used by", top + 126)


def measure(d: Drawing, top: float) -> None:
    """Draw measurement, left of the arrow from reduction to diagnostics."""
    x, y = LEFT, top + 52
    d.start(
        "measurement",
        x,
        top,
        620,
        124,
        "a sample on an instrument: mcstas runs it in two parts, split at the sample, reduction "
        "reduces them",
    )
    d.box(x + 10, y, 84, "Beam", "at the sample")
    d.box(x + 160, y, 126, "TRexMeasurement CSPECMeasurement LETMeasurement", "one for each")
    d.box(x + 336, y, 110, "MeasurementRuns", "two of Run")
    d.box(x + 504, y, 106, "Reduced", "its neutrons")
    d.across(x + 160, x + 94, y + 17, "starts from")
    d.across(x + 286, x + 336, y + 17, "makes")
    d.across(x + 446, x + 504, y + 17, "reduced to")
    # to the next band
    d.down(x + 262, y + 62, top + 168 + 73, "set up by", top + 150)
    d.arrow(f"M{x + 570} {y + ROW}V{top + 168 + 73 - GAP}", "arrow data")
    d.text("note", x + 576, top + 150, "neutrons")


def study(d: Drawing, top: float) -> None:
    """Draw diagnostics: the steps of a page with a sample, and the modules."""
    x, y = LEFT, top + 73
    d.start(
        "diagnostics",
        x,
        top,
        WIDTH,
        199,
        "one module for each page of the documentation,",
        "in trex/, cspec/ and let/, built on all but io;",
        "a page with a sample goes through these steps:",
        main=True,
    )
    d.box(x + 10, y, 162, "define_instrument()", "such as a TRex with a sample")
    d.box(x + 236, y, 150, "define_measurement()", "runs or finds its runs")
    d.box(x + 540, y, 202, "analyze()", "figures and tables")
    d.across(x + 172, x + 236, y + 17, "goes to")
    d.across(x + 386, x + 540, y + 17, "reduced and drawn by")
    modules = {
        "the beam": "source, guides_diagnostics, beam_monitor, masked_source, neutrons_on_sample",
        "time and energy": "choppers, time_distance, incident_energy, elastic_resolution",
        "with a sample": "diffraction, diffraction_scan, powder_diffraction, powder_magnon",
        "shared by the pages": "compare, cli",
    }
    for i, (group, names) in enumerate(modules.items()):
        d.text("note", x + 10, y + 62 + 16 * i, group)
        d.text("module", x + 118, y + 62 + 16 * i, names)
        d.modules += [("diagnostics", name) for name in names.split(", ")]


def missing(d: Drawing) -> list[str]:
    """Return the names in the figure that are no longer in the code of their package."""
    files = {package.name: list(package.rglob("*.py")) for package in PACKAGES.iterdir()}
    code = {package: "\n".join(f.read_text() for f in found) for package, found in files.items()}
    return [
        f"{package}: {name}"
        for package, name in d.names
        if not re.search(rf"^ *(class|def) {name}\b", code.get(package, ""), re.MULTILINE)
    ] + [
        f"{package}: {module}.py"
        for package, module in d.modules
        if module not in {f.stem for f in files.get(package, [])}
    ]


def draw() -> tuple[Drawing, str]:
    """Return the drawing and its SVG."""
    d = Drawing()
    describe(d, top=4)
    simulate(d, top=252, height=306)
    reduce(d, top=602)
    measure(d, top=746)
    study(d, top=914)
    return d, d.svg(height=1117)


if __name__ == "__main__":
    drawing, svg = draw()
    if gone := missing(drawing):
        raise SystemExit("No longer in the code, change them in this script: " + ", ".join(gone))
    FIGURE.write_text(svg)
    print(f"Saved {FIGURE}")
