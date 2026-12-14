# CM · ECPP performance experiments

This is a development fork of [Andreas Enge's CM](https://gitlab.inria.fr/enge/cm). CM constructs ring class fields and elliptic curves with complex multiplication and supports elliptic curve primality proving (ECPP). See the [original overview](README) and [manual](doc/cm.texi).

- `main` carries our changes on top of release [0.4.4](https://gitlab.inria.fr/enge/cm/-/tree/0.4.4). The first changes on 2026-12-13 fix the last MPI batch, add optional bounds and point construction, and introduce a Mac test suite.
- `master` preserves the imported upstream development branch at `b3f070c`. The ten original release tags retain their original objects.
- [Mac build and test guide](lab/README.md) · [Initial results](lab/RESULTS.md) · [Eight-process MPI comparison on 1,501 and 2,001 digits](lab/LARGE-MPI.md). [Threaded verification, discriminant selection and CPU scaling](lab/CPU.md). The guides and results are in Polish.

## Certificate attribution

Since 2026-12-13 this fork identifies itself as **CM 0.4.4-omc1**. The suffix
identifies OneMoreCurve's first revision of Andreas Enge's CM 0.4.4. The
Primo format 4 export retains the original CM URL and credits the author
and OneMoreCurve separately in `[Comments]`. The suffix also appears in the
library and verbose CLI output. Existing certificates retain their original
bytes and hashes. FactorDB controls how it displays software versions.

## Building

A Git checkout does not contain generated Autotools files. On Apple Silicon with the dependencies in the [guide](lab/README.md), run

```sh
lab/prepare-mac.sh
lab/build-mac.sh reference
lab/build-mac.sh candidate
make -C .cm-lab/candidate -j8 check
python3 -B lab/test-local.py
python3 -B lab/test_checkpoints.py
python3 -B lab/test_cycle_mpi.py
python3 -B lab/test_resume_mpi.py
```

The last two tests launch four MPI processes on localhost. The ECPP search
automatically skips candidates that would return to a number already on
the current path. It rejects cyclic checkpoints before resuming either phase.
See the [cycle regression and recovery notes](lab/README.md#cykle-w-pierwszej-fazie).

Local builds and individual proof files stay in the ignored `.cm-lab/` directory. Only use fresh benchmark labels. The experimental options are off by default. For the standard source build, install the upstream prerequisites and GNU Autotools, run `autoreconf -fi` and follow [INSTALL](INSTALL).

## Source and license

The original copyright notices and [GNU General Public License](COPYING) are retained. The modified CM sources and new code in this fork are licensed under GPL version 3 or later, consistent with the CM source headers. See the Git history for authors, dates and changes. The upstream project has not reviewed these experiments.
