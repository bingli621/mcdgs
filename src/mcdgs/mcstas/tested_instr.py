"""Write the ``.instr`` file of an instrument with a test that ``mctest`` runs.

The ESS instrument repositories at DMSC, laid out as ``mcstas-ess-instr-citool`` checks them,
hold ``.instr`` files whose header carries at least one ``%Example`` test: a monitor and the
total intensity it should see at the default parameters, within the 20 % that ``mctest`` allows.

:func:`write_tested_instr` simulates an instrument at its default parameters, reads the total of
a monitor with :func:`.read_monitor_total`, adds it as the test with McStasScript's ``add_test``,
and writes the file, whose header :mod:`.instr_file` writes with the test in it.
"""

import shutil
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
) -> Path:
    """Write the ``.instr`` file of an instrument, with a test of a monitor at its defaults.

    The instrument is simulated once at its default parameters, and the total intensity of
    ``monitor``, rounded to ``SIGNIFICANT_DIGITS``, is the ``%Example`` test of the file, with
    no parameters: ``%Example: Detector: <monitor>_I=<total>``.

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

    Returns
    -------
    :
        The file, ``folder/<instrument name>.instr``.
    """
    run = Simulation(instrument).run(
        folder_name=f"{instrument.name}_test", ncount=ncount, seed=seed, mpi=mpi
    )
    total = float(f"{read_monitor_total(run, monitor):.{SIGNIFICANT_DIGITS}g}")
    mcstas_instr = build_mcstas(instrument)  # in its build folder
    mcstas_instr.add_test(monitor, intensity=total, included_pars=[])
    mcstas_instr.write_full_instrument()
    folder.mkdir(parents=True, exist_ok=True)
    written = Path(mcstas_instr.input_path) / f"{instrument.name}.instr"
    return Path(shutil.copyfile(written, folder / written.name))
