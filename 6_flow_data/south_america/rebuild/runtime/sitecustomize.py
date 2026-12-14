"""Deny previous-release reads and mutations of original provider inputs."""

import json, os, sys
from pathlib import Path

blocked = [
    Path(x).absolute()
    for x in json.loads(os.environ.get("CAMELS_FORBIDDEN_FOLDERS", "[]"))
]
raw = (
    Path(os.environ["CAMELS_DATA_ROOT"]).absolute()
    if os.environ.get("CAMELS_DATA_ROOT")
    else None
)


def hook(event, args):
    if event not in {
        "open",
        "os.listdir",
        "os.scandir",
        "os.remove",
        "os.rename",
        "os.rmdir",
        "os.mkdir",
    }:
        return
    paths = args[:2] if event == "os.rename" else args[:1]
    for value in paths:
        if not isinstance(value, (str, bytes, os.PathLike)):
            continue
        p = Path(os.fsdecode(value)).absolute()
        if any(p == b or p.is_relative_to(b) for b in blocked):
            raise RuntimeError("Forbidden previous-release dependency: " + str(p))
        if raw and (p == raw or p.is_relative_to(raw)):
            mutation = event in {"os.remove", "os.rename", "os.rmdir", "os.mkdir"}
            if event == "open":
                mode = args[1] if len(args) > 1 else ""
                flags = args[2] if len(args) > 2 else 0
                mutation = (
                    isinstance(mode, str) and any(c in mode for c in "wax+")
                ) or (
                    isinstance(flags, int)
                    and bool(
                        flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC)
                    )
                )
            if mutation:
                raise RuntimeError("Raw provider inputs are read only: " + str(p))


sys.addaudithook(hook)
