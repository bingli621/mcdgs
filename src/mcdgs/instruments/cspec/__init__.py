"""The CSPEC instrument.

``PARAMS_FILE`` is the default CSPEC saved, ``save(CSPEC(CSPECCtrlParams()), PARAMS_FILE)``: a record for
reading only. A test checks that it stays the instrument the code makes; after a change to the
model, write it again the same way.
"""

from pathlib import Path

PARAMS_FILE = Path(__file__).with_name("params.yaml")
