"""Recover CM 0.4.4 checkpoints from a stopped run without editing its files."""
from decimal import Decimal
import math
import os
from pathlib import Path
import re


def _integer(raw):
    # CM writes decimal fields. In particular, fscanf("%i") would interpret
    # an index with leading zeroes as octal. Keep the Python and C views equal.
    if len(raw) > 12000 or not re.fullmatch(rb"0|-?[1-9][0-9]*", raw):
        raise ValueError("Invalid checkpoint integer")
    # Support 10,000 digits without disabling Python's global conversion limit.
    return int(raw) if len(raw) <= 640 else int(Decimal(raw.decode("ascii")))


def _rows(prefix, count):
    if not prefix:
        return
    for row in prefix[:-2].split(b"\n\n"):
        parts = row.split(b"\n")
        if len(parts) != count + 1:
            raise ValueError("Wrong number of checkpoint fields")
        stats = parts[-1].split()
        if (len(stats) != 20 or not re.fullmatch(rb"[0-9. ]+", parts[-1])
                or any(len(x) > 20 or not x.isdigit() or int(x) >= 2**64 for x in stats[:4])
                or any(not re.fullmatch(rb"[0-9]+(?:\.[0-9]+)?", x)
                       or not math.isfinite(float(x)) for x in stats[4:])):
            raise ValueError("Invalid checkpoint counters or timers")
        yield tuple(map(_integer, parts[:-1]))


def _validate(first, second, target):
    chain = []
    first_index = {target: 0}
    for p, d, order, q in _rows(first, 4):
        # Upstream MPI allows a step with no gain and even a one-bit increase.
        if (p != target or p.bit_length() <= 64 or p % 2 == 0
                or not -(1 << 35) <= d < 0 or d % 4 not in (0, 1)
                or q <= 1 or q % 2 == 0 or q.bit_length() < p.bit_length() // 2 + 2
                or order <= 0 or order % q):
            raise ValueError(f"Invalid phase 1 link {len(chain)}")
        t = p + 1 - order
        square, remainder = divmod(4*p - t*t, -d)
        if remainder or square <= 0 or math.isqrt(square)**2 != square:
            raise ValueError(f"Invalid phase 1 discriminant or trace at {len(chain)}")
        # Check the destination now, including the final q of a stopped run.
        # The first repeated value closes a cycle even without another row.
        if q in first_index:
            raise ValueError(
                f"Phase 1 cycle at link {len(chain)}: q first seen at index {first_index[q]}, "
                f"last acyclic prefix length {len(chain)}"
            )
        chain.append((p, t, order // q))
        first_index[q] = len(chain)
        target = q

    # MPI persists completed links in arrival order, possibly with gaps.
    seen = set()
    for i, p, t, s, a, x, y in _rows(second, 7):
        if (not 0 <= i < len(chain) or i in seen or chain[i] != (p, t, s)
                or not all(0 <= z < p for z in (a, x, y))):
            raise ValueError("Invalid or duplicate phase 2 link")
        b = (y*y - x*(x*x + a)) % p
        if math.gcd(4*a**3 + 27*b*b, p) != 1:
            raise ValueError(f"Singular phase 2 curve at {i}")
        seen.add(i)


def restore(source: Path, folder: Path, target: int) -> dict[str, bytes]:
    """Copy complete, consistent records into a fresh attempt and return their bytes.

    The caller owns the run lock and provenance checks. These are intermediate
    results. A separate complete proof check must establish point orders and
    primality of the terminal value before accepting the resumed proof.
    """
    if not source.is_dir() or source.resolve() == folder.resolve():
        raise ValueError("Expected distinct source and destination directories")
    prefixes = {}
    for name in ("proof.cert1", "proof.cert2"):
        path = source / name
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError(f"Expected regular file: {path}")
        dest = folder / name
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        if path.exists():
            data = path.read_bytes()
            # A final integer or timer can be cut at any byte. A complete
            # record always ends with two newlines, even in a one-step run.
            end = data.rfind(b"\n\n")
            if end >= 0:
                prefixes[name] = data[:end + 2]
    _validate(prefixes.get("proof.cert1", b""), prefixes.get("proof.cert2", b""), target)
    folder.mkdir(parents=True, exist_ok=True)
    for name, prefix in prefixes.items():
        with (folder / name).open("xb") as out:
            out.write(prefix)
            out.flush()
            os.fsync(out.fileno())
    return prefixes
