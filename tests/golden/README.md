# Golden output check for korpe

Byte-level equivalence gate for refactoring: runs six real `korpe` cases and compares one hash per
output file (12 hashes) with `reference/hashes.txt`. The cases and hashes were recorded in the
korpm repository on 2026-12-14, when `korpe` was built there, and moved here unchanged with the
program.

```bash
tests/golden/check.sh -b <build>/korpe_gcc \
  --score_file <korpm>/pot/korp6Dv1.bin --rama_file <korpm>/pot/dunbrack.bin
```

The two map files are too large to duplicate, so they are not in this repository.
`KORP_SCORE_FILE` and `KORP_RAMA_FILE` can hold their paths instead of the flags. Without `-b` the
script checks the tracked `sbg/bin/korpe_gcc`. Nothing is compiled, and all work happens under
`$TMPDIR`. `--case NAME` runs one case, `--list` prints the table, `--keep` keeps the run
directories, `--update` rewrites the reference.

Only file locations are normalised (`normalize.awk`); every score, energy and RMSD is hashed as
printed.

| case | covers |
|---|---|
| `korpe_3cxm_loops` | single run, `rcd6/3CXM.pdb` with its 1000-model `3CXM_closed.pdb` |
| `korpe_3cxm_rmsd` | `--rmsd`: the RMSD column plus the whole statistics block |
| `korpe_3cxm_loopenv` | `--loopenv`, loop-vs-environment energy only |
| `korpe_3cxm_bf` | `--bf 0.3`, bonding factor |
| `korpe_3cxm_rama` | `-e 56 --rf 2`, KORP + Ramachandran |
| `korpe_casp12_3` | multi-run over three real `CASP12DCsel20` entries |

`korp` and `pdbtool` are not covered.
