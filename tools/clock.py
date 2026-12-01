"""The clock of this repository: the author's time, Europe/Rome, on every machine that runs its tools.

Every program of `tools/` that writes or reads a time stamp imports this module first.
A machine may run in Europe/Rome and a container in UTC, and the stamps carry no zone, so a check made in a
container read 1085 minutes where 1205 had passed, and one made on the machine after a check in the container read a stamp two hours
old. A command of the shell reads the same clock
with `TZ=Europe/Rome date`.
"""
from __future__ import annotations

import os
import time

ZONE = "Europe/Rome"


def set_zone() -> str:
    """Sets the zone of this process to the repository's, and returns its offset now, as +0200."""
    os.environ["TZ"] = ZONE
    time.tzset()
    return time.strftime("%z")


set_zone()
