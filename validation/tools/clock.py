"""One time zone for all the time stamps of the studies. The stamps carry no zone, so programs on
computers in different zones have to use the same one."""

from __future__ import annotations

import os
import time

ZONE = "Europe/Rome"


def set_zone() -> str:
    """Sets the time zone of this process and returns its offset, for example +0200."""
    os.environ["TZ"] = ZONE
    time.tzset()
    return time.strftime("%z")


set_zone()
