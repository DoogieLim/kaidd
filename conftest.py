"""Make ``src/`` importable so ``pytest`` works on a fresh clone without an
editable install. (An editable install, ``pip install -e .``, also works.)"""

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
