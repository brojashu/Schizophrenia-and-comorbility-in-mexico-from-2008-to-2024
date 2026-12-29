
from pathlib import Path
import os

ROOT = Path(os.environ["F20_ROOT"]).resolve()

OUTPUT = Path(os.environ["F20_OUTPUT"]).resolve()

SCRIPTS = Path(__file__).resolve().parent
