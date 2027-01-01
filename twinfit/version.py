"""The number of the package, and the digest of its files at each version.

A result names the version that made it, and two results under one number were made by one code:
`check` raises where a file of the package is not the one that its number was given to.

    python -m twinfit.version        the number, and the digest of the files as they stand

What each version changed is in CHANGELOG.md of the repository."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

__version__ = "1.0.1"

VERSIONS = {
    "0.1.0": {"digest": "69ad600bd6aad534a20f9a0359ec408ce36a4217659708365b25195c5c5e56be"},
    "0.1.0.post1": {"digest": "0c31d394146bd022740ad29c8b63d08bbc4cffc51292d04e4d0ab16807316f23"},
    "0.1.0.post2": {"digest": "c80855e044ab7754a05de3c23c7a0261749b071906c943e3f1def725e3b75ce7"},
    "0.1.1": {"digest": "b93e170663d88ea9317417565cb2b1b2c5ab5920ef48ec00850a3d7d8b98dd8b"},
    "0.1.2": {"digest": "184908fd9ae87e39f759f3093353c9136a1a5605bd162be82f263b6649f4c19a"},
    "0.1.3": {"digest": "00cc5fca1ab7e2acddbcd27fb7eb78d500567e2caf2ea04478e37963cc675bad"},
    "0.2.0": {"digest": "802298ceed6f21d2795b97db0c07a267ff97668b0858c4e99d653998c03bb6cc"},
    "0.2.1": {"digest": "17d321955bc1f8aa3f19304f97268728fd840c31b8c7292fbdf7d2bdadf50223"},
    "0.2.2": {"digest": "b93333076386c8d6a33faa88857e1ec7b444060a3a9288acb65c9dacc6fbe25a"},
    "0.2.3": {"digest": "59e3f24e1f7f61aa2cf0de9d3785a3219d7c7cc259fe3f77f810973ea10b5acd"},
    "0.2.4": {"digest": "a148b347a38e8a1b194667547dc78df22a5b4f36909c3769e89d89247268c54b"},
    "0.2.5": {"digest": "6a5b62759b0ca40406d86a4261e97fd5358d39e3dc5a26becdaf4db3ba19d7da"},
    "0.2.6": {"digest": "44779a07bb5e45a5980884a799a8549293ea90bf91d253ada96636298f5d6411"},
    "0.2.7": {"digest": "94a0cc3f641828c8c35259a9fd80edb10142a3d9a350b32c7a098d6783d52f9f"},
    "0.2.8": {"digest": "2b1e192b6e8f0310c09575c0c4ea3866ad241cf89dd0e854d8c88e21caa5cf62"},
    "0.2.9": {"digest": "4a1a42e6de2c79702fc090c85ba2ed0e236bbdbfd288ca811abdef9b77db61de"},
    "0.2.10": {"digest": "05d869d649595f8eeb290172e25ed377be8a8a1263397f505d3e392daf2dac46"},
    "0.2.11": {"digest": "b9fe9ab6d0eea253750facdf772105cef0ad99fc6cce4f7af93d988569390f07"},
    "0.2.12": {"digest": "b43f60f600a4340ca9cb6c73ef0a9af23a2c8f0c432e257e93c9ac0db3af3830"},
    "1.0.0": {"digest": "0a200a8aac5452c19d33c4c7eb219320050e26ed148d19210f0b2c3fba232cec"},
    "1.0.1": {"digest": "c6826f229d2f67b167fe1e6544458013158d419e68e7c69c4ae9a24bd9424228"},
}

FILES = (".py", ".md", ".json", ".toml", ".txt", ".csv")


def digest(root=None) -> str:
    """The digest of the package as it stands in a folder: each of its files by name and text, but
    this one."""
    home = Path(root) if root else Path(__file__).resolve().parent
    h = hashlib.sha256()
    for p in sorted(home.rglob("*")):
        name = p.relative_to(home).as_posix()
        if (
            p.is_file()
            and "__pycache__" not in p.parts
            and p.suffix in FILES
            and name != "version.py"
        ):
            h.update(name.encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()


def check(root=None) -> str:
    """Return the version of the package after a comparison of its files with the digest of this
    version.

    Parameters
    ----------
    root : Path, optional
        The folder of the package. By default the one that is imported.

    Returns
    -------
    str
        The version, as "1.0.0".

    Raises
    ------
    ValueError
        A file differs from that of the released version. A change of the package needs a new
        version, with its digest in `VERSIONS`.
    """
    found, held = digest(root), VERSIONS[__version__]["digest"]
    if found != held:
        raise ValueError(
            f"the code of the package is not that of its version {__version__}: its digest is "
            f"{found} and the version holds {held}. A change of the package is a new number in "
            "twinfit/version.py, with this digest"
        )
    return __version__


def stamp(root=None, last: str | None = None) -> str:
    """Writes the digest of the package as it stands into the entry of its current number, the step
    that makes a version, and returns it. Refused where that number was stamped already, as `last`
    says, and the code moved since: a change asks for a new number."""
    home = Path(root) if root else Path(__file__).resolve().parent
    found = digest(home)
    path = home / "version.py"
    text = path.read_text()
    entry = re.compile(r'("' + re.escape(__version__) + r'": \{"digest": ")([0-9A-Za-z]+)(")')
    held = entry.findall(text)
    if len(held) != 1:
        raise ValueError(f"version.py holds no single entry of {__version__} to stamp")
    if last == __version__ and held[0][1] not in (found, "PENDING"):
        raise ValueError(
            f"version {__version__} was stamped already with {held[0][1]}, and its code moved: "
            "give the change a new number"
        )
    path.write_text(entry.sub(lambda m: m.group(1) + found + m.group(3), text))
    return found


if __name__ == "__main__":
    import sys

    if sys.argv[1:2] == ["--stamp"]:  # python -m twinfit.version --stamp [LAST]
        print(__version__, stamp(last=sys.argv[2] if len(sys.argv) > 2 else None))
    else:
        print(__version__, digest())
