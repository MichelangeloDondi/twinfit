"""The toy model of the author's line and what is done with it. The plan of the work is private.

Every program of the toy imports this package, and so runs at nice 10, with the pools that it starts."""
import sys
from pathlib import Path

if str(Path(__file__).resolve().parents[1] / "tools") not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import niceness  # noqa: E402

niceness.to_ten()
