"""Exercise a relocated copy of an extracted CM command-line package."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def smoke(package, root):
    # Exercise filenames longer than the old 255-byte modular polynomial buffer.
    prefix = root / "CM package" / ("a" * 128) / ("b" * 128)
    shutil.copytree(package, prefix)
    data = prefix / "share" / "cm"
    work = root / "unrelated"
    work.mkdir()
    links = root / "links"
    links.mkdir()
    for tool in ("cm", "classpol", "ecpp", "ecpp-mpi", "ecpp-check"):
        binary = prefix / "bin" / tool
        if not binary.is_file() or not os.access(binary, os.X_OK):
            raise SystemExit(f"Missing executable: {tool}")
        (links / tool).symlink_to(binary)
    env = {k: v for k, v in os.environ.items() if not k.startswith("CM_")}
    env["PATH"] = str(links) + os.pathsep + env.get("PATH", os.defpath)

    def run(*cmd, expect, status=0, **settings):
        proc = subprocess.run(cmd, cwd=work, env={**env, **settings}, timeout=120,
                              text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if proc.returncode != status or any(s not in proc.stdout for s in expect):
            raise SystemExit(f"{cmd} exited with {proc.returncode}, expected {status} "
                             f"and {expect}\n{proc.stdout[-2500:]}")

    curve = ("cm", "-v", "-d", "108707", "-i", "atkin")
    run(*curve, expect=[f"CM_MODPOLDIR={data}", "Time for curve:"])
    run(*curve, CM_MODPOLDIR=str(root / "missing"), status=1,
        expect=["Invalid CM_MODPOLDIR"])
    run("classpol", "-d", "7", expect=["f = x+3375"])
    print("PASS  cm and classpol via PATH and symlinks", flush=True)

    for tool in ("ecpp", "ecpp-mpi"):
        launcher = []
        expected = [f"CM_MODPOLDIR={data}", "Time for ECPP check (true)"]
        if tool == "ecpp-mpi":
            launcher = ["mpirun", "--host", "localhost:2", "--bind-to", "none", "-np", "2"]
            expected += ["1 workers are local.", "Time for primorial of B=1048576:"]
        proof = f"{tool}.proof"
        run(*launcher, tool, "-v", "-c", "-n", "2^521-1", "-f", proof,
            CM_ECPP_MPI_B_BITS="20", expect=expected)
        if json.loads((work / proof).read_text())[0][0] != 2**521 - 1:
            raise SystemExit(f"{tool} proved the wrong number")
        run("ecpp-check", "-f", proof,
            expect=["The file contains a valid ECPP certificate in the CM format."])
        print(f"PASS  {tool} proof and ecpp-check", flush=True)

    moved = data.rename(root / "separate data")
    run(*curve, status=1, expect=["Cannot find CM modular polynomials"])
    run("cm", "-v", "-d", "7", "-i", "j", expect=["Time for curve:"])
    run("ecpp", "-1", "-n", "2^521-1", "-f", "search", expect=[])
    if not (work / "search.cert1").stat().st_size:
        raise SystemExit("Missing phase 1 checkpoint")
    run(*curve, CM_MODPOLDIR=str(moved), expect=[f"CM_MODPOLDIR={moved}", "Time for curve:"])
    print("PASS  missing data and explicit CM_MODPOLDIR override")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path, help="Extracted directory containing bin/ and share/")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="cm-smoke-") as tmp:
        smoke(args.package, Path(tmp).resolve())
