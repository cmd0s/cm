"""Write a CLI archive with normalized file metadata and a single root."""
# SPDX-License-Identifier: GPL-3.0-or-later
import gzip
import os
from pathlib import Path
import sys
import tarfile
import tempfile


def package(work, name, output):
    stage = work / "stage" / "usr"
    blocked = (b"/home/", b"/Users/", b"/private/var/folders/", b"/root/",
               os.fsencode(work), os.fsencode(work.resolve()),
               os.fsencode(Path(__file__).resolve().parents[1]))
    info = (stage / "BUILD-INFO.txt").read_bytes()
    if any(prefix in info for prefix in blocked):
        raise SystemExit("Build or home directory found in BUILD-INFO.txt")
    for tool in ("cm", "classpol", "ecpp", "ecpp-check", "ecpp-mpi"):
        path = stage / "bin" / tool
        data = path.read_bytes()
        if not os.access(path, os.X_OK) or not data.startswith((b"\x7fELF", b"\xcf\xfa\xed\xfe")):
            raise SystemExit(f"Expected a native executable at {path}")
        if any(prefix in data for prefix in blocked):
            raise SystemExit(f"Build or home directory found in {tool}")
    for source in (work / "cm" / "data").glob("*/*.dat.gz"):
        target = stage / "share" / "cm" / source.parent.name / source.name
        if target.read_bytes() != source.read_bytes():
            raise SystemExit(f"Installed data differs from {source.name}")

    output.mkdir(exist_ok=True, parents=True)
    target = output / f"{name}.tar.gz"
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        archive = Path(tmp) / target.name
        with archive.open("wb") as stream, gzip.GzipFile(
            filename="", fileobj=stream, mode="wb", mtime=0
        ) as compressed, tarfile.open(
            fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT
        ) as tar:
            for path in [stage, *sorted(stage.rglob("*"))]:
                info = tar.gettarinfo(str(path), str(Path(name) / path.relative_to(stage)))
                info.uid = info.gid = info.mtime = 0
                info.uname = info.gname = "root"
                if info.isdir():
                    info.mode = 0o755
                    tar.addfile(info)
                elif info.isfile():
                    info.mode = 0o755 if path.parent == stage / "bin" else 0o644
                    with path.open("rb") as source:
                        tar.addfile(info, source)
                else:
                    raise SystemExit(f"Unexpected package entry {path}")
        archive.replace(target)
    print(target)


if __name__ == "__main__":
    package(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]))
