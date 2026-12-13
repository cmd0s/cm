"""Replay fixed ECPP phase-1 rows with and without CM_ECPP_SCALE_POINT.

Run with python3 tests/test_scaled_point.py /path/to/ecpp /path/to/gp
"""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


# (p, D, cardinality, next prime). The second case is the certificate in
# doc/cm.texi, exercising both exceptional j-invariants. The first uses
# p = 4294967912^2 + 7 and trace 2*4294967912 with an ordinary j-invariant.
CHAINS = [
    [(18446749365109639751, -7, 18446749356519703928, 2305843669564962991)],
    [
        (10**31 + 33, -4, 10000000000000005882759018432068, 826200196239071096737717),
        (826200196239071096737717, -3, 826200196238403498810652, 901965279736248361147),
        (901965279736248361147, -3, 901965279681846971868, 7636116990373),
    ],
]


def replay(ecpp, gp, chain, mode):
    env = os.environ.copy()
    env.pop("CM_ECPP_TMPDIR", None)
    env.pop("CM_ECPP_SCALE_POINT", None)
    if mode is not None:
        env["CM_ECPP_SCALE_POINT"] = mode
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "proof"
        # CM 0.4.4 stores four counters and eight pairs of timers per row.
        path.with_suffix(".cert1").write_text("".join(
            "%d\n%d\n%d\n%d\n" % row + "0 " * 20 + "\n\n" for row in chain
        ))
        subprocess.run(
            [ecpp, "-2", "-n", str(chain[0][0]), "-f", str(path)],
            env=env, check=True, timeout=60,
        )
        cert = json.loads(path.read_text())
    if len(cert) != len(chain):
        raise AssertionError("Unexpected certificate depth")
    for (p, _, order, q), row in zip(chain, cert):
        if row[:3] != [p, p + 1 - order, order // q]:
            raise AssertionError("Unexpected ECPP descent")
    result = subprocess.run(
        [gp, "-fq"], input="print(primecertisvalid(%s))\n" % cert,
        stdout=subprocess.PIPE, text=True, check=True, timeout=60,
    )
    if result.stdout.strip() != "1":
        raise AssertionError("PARI/GP rejected the certificate")
    return cert


def main(ecpp, gp):
    for chain in CHAINS:
        original = replay(ecpp, gp, chain, None)
        if original != replay(ecpp, gp, chain, "0"):
            raise AssertionError("Disabled mode changed the certificate")
        scaled = replay(ecpp, gp, chain, "1")
        if original == scaled:
            raise AssertionError("The scaled point path was not exercised")
        for (p, _, _, a, (x, y)), (_, _, _, A, (X, Y)) in zip(original, scaled):
            # The scale r = X/x must preserve the twist and map the point
            # after multiplying by the cofactor, up to the sign of y.
            r = X * pow(x, -1, p) % p
            if (pow(r, (p - 1) // 2, p) != 1 or (A - a*r*r) % p
                    or (Y*Y - y*y*r**3) % p):
                raise AssertionError("Unexpected curve or point scaling")
    print("Scaled ECPP points verified for D = -7, -4, -3")


if __name__ == "__main__":
    main(*sys.argv[1:])
