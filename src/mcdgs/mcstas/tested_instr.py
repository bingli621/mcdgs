"""Write the ``.instr`` file of an instrument with a test that ``mctest`` runs.

The ESS instrument repositories at DMSC, laid out as ``mcstas-ess-instr-citool`` checks them,
hold ``.instr`` files whose header carries at least one ``%Example`` test: a monitor and the
total intensity it should see, at the default parameters or at those the test sets, within the
20 % that ``mctest`` allows.

:func:`write_tested_instr` simulates an instrument at the parameters of the test, reads the
total of a monitor with :func:`.read_monitor_total`, adds it as the test with McStasScript's
``add_test``, and writes the file, whose header :mod:`.instr_file` writes with the test in it.
"""

import shutil
import tempfile
from collections.abc import Mapping
from pathlib import Path

from mcdgs.core import Instrument
from mcdgs.mcstas.builder import build_mcstas
from mcdgs.mcstas.reader import read_monitor_total
from mcdgs.mcstas.simulation import Simulation

SIGNIFICANT_DIGITS = 4  # of the expected intensity: mctest allows 20 %


def write_tested_instr(
    instrument: Instrument,
    folder: Path,
    monitor: str,
    ncount: float,
    seed: int = 1,
    mpi: int | str | None = "auto",
    parameters: Mapping[str, float] | None = None,
) -> Path:
    """Write the ``.instr`` file of an instrument, with a test of a monitor.

    The instrument is simulated once at its default parameters, but for ``parameters``, and the
    total intensity of ``monitor``, rounded to ``SIGNIFICANT_DIGITS``, is the ``%Example`` test
    of the file, with those parameters:
    ``%Example: <name>=<value> ... Detector: <monitor>_I=<total>``. The defaults of the file stay
    those of the instrument.

    Parameters
    ----------
    instrument:
        The instrument, at its default parameters, named as the file should be: its ``name`` is
        the McStas instrument name and the file name, such as ``TREX_main``.
    folder:
        The folder of the file, created if missing.
    monitor:
        The monitor of the test, such as ``"sample_monitor"``.
    ncount:
        Number of neutrons of the run that gives the total. McStas normalizes the intensity, so
        the total does not depend on it, but its error does: enough that the error is well
        below the 20 % of ``mctest``.
    seed:
        Random seed of the run, so that writing the file again gives the same total.
    mpi:
        Number of MPI processes of the run, as :meth:`.Simulation.run` takes it.
    parameters:
        Instrument parameters of the test, by McStas name, such as ``{"source_masked": 1}``;
        ``None`` for none, the test then at the defaults.

    Returns
    -------
    :
        The file, ``folder/<instrument name>.instr``.
    """
    parameters = dict(parameters or {})
    run = Simulation(instrument).run(
        folder_name=f"{instrument.name}_test",
        ncount=ncount,
        seed=seed,
        mpi=mpi,
        custom_flags=None,  # every keyword given, so that the parameters are only parameters
        **parameters,
    )
    total = float(f"{read_monitor_total(run, monitor):.{SIGNIFICANT_DIGITS}g}")
    folder.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as build:  # a run may be using the build folder
        mcstas_instr = build_mcstas(instrument, input_path=build)
        mcstas_instr.add_test(monitor, intensity=total, parameters=parameters)
        mcstas_instr.write_full_instrument()
        name = f"{instrument.name}.instr"
        return Path(shutil.copyfile(Path(build) / name, folder / name))
