# Installing the CM command-line tools

Choose the archive for your operating system and CPU. Run `uname -m` to
check the architecture. On Ubuntu, `aarch64` means `arm64`. The macOS
archive is for Apple Silicon with Homebrew in `/opt/homebrew`.
See `BUILD-INFO.txt` in the archive for the build system and library
versions. On macOS, use a compatible OS and Homebrew library versions.

## Runtime libraries

On Ubuntu 24.04 (x86_64 or arm64), install the following packages from
the standard Ubuntu repositories, including Universe.

```sh
sudo apt-get update
sudo apt-get install --no-install-recommends libgmp10 libmpfr6 libmpc3 zlib1g \
    libpari-gmp-tls8t64 libflint18t64 libopenmpi3t64 openmpi-bin pari-gp
```

On macOS, use Homebrew.

```sh
brew install gmp mpfr libmpc pari flint open-mpi prrte
export PATH="/opt/homebrew/opt/open-mpi/bin:/opt/homebrew/opt/prrte/bin:$PATH"
```

## Unpack and run

Download the archive and `SHA256SUMS`. Check the archive before unpacking it.
For example, on Ubuntu x86_64 run the following in the download directory.
Substitute the matching archive name on other platforms. On macOS
replace `sha256sum` with `shasum -a 256`. Continue only if the check
prints `OK` for your archive.

```sh
archive=cm-0.4.4-omc2-ubuntu-24.04-x86_64.tar.gz
grep -F "  $archive" SHA256SUMS | sha256sum -c -
mkdir -p "$HOME/.local/opt"
tar -xzf "$archive" -C "$HOME/.local/opt"
export PATH="$HOME/.local/opt/${archive%.tar.gz}/bin:$PATH"
```

Keep `bin/` and `share/cm/` together. You can move the entire extracted
directory and update the path above. To keep the tools available in new
shells, add the corresponding `PATH` settings to your shell profile.
If you keep the tables in another location, set `CM_MODPOLDIR` to the
directory containing `af/`, `df/` and `mf/`. An explicit setting takes
precedence over the bundled data. For multi-host MPI, the coordinator's
absolute data path must be readable by all workers.

**Use trusted inputs.** CM evaluates number expressions and reads proof
files through PARI/GP. Treat these inputs as GP code. To prove the
157-digit prime `2^521 - 1` and check its saved certificate, run

```sh
work=$(mktemp -d)
ecpp -v -n '2^521-1' -c -f "$work/proof"
ecpp-check -f "$work/proof"
```

The checker should print `The file contains a valid ECPP certificate in
the CM format.` The certificate and its Primo export are in the temporary
directory named by `$work`. Use a fresh output name for every new proof.
The archive also contains `cm` for elliptic curves and `classpol` for
class polynomials.

To try the same input with one coordinator and one worker on a single
machine, run the following in the same shell.

```sh
CM_ECPP_MPI_B_BITS=20 mpirun -np 2 ecpp-mpi -n '2^521-1' -c -f "$work/mpi-proof"
ecpp-check -f "$work/mpi-proof"
```

The packaged tools use the system FLINT library and one PARI thread per
process by default. The experimental `inv*` profiles require a separate
source build with the optional FLINT exponentiation routine.

## Source and licenses

Andreas Enge wrote the original [CM software](https://www.multiprecision.org/cm/).
[OneMoreCurve](https://onemorecurve.com/) maintains this experimental
fork. CM and the fork changes use the GNU GPL version 3 or later
(`COPYING`). The corresponding CM source is distributed separately with
the release.

The executables statically link Andreas Enge’s MPFRCX 0.6.3, licensed under
the GNU LGPL version 3 or later (`COPYING.LESSER`). This archive includes
the unmodified MPFRCX source in `mpfrcx-0.6.3.tar.gz`. The remaining
libraries come from Ubuntu or Homebrew.
