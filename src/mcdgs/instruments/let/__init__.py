"""The LET instrument of ISIS, as ISIS_LET.instr has it.

``PARAMS_FILE`` is the default LET saved, ``save(LET(LETCtrlParams()), PARAMS_FILE)``: a record for
reading only. A test checks that it stays the instrument the code makes; after a change to the
model, write it again the same way.
"""

from pathlib import Path

PARAMS_FILE = Path(__file__).with_name("params.yaml")
