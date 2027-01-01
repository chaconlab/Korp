# Verification against the original programs

Checked on 2026-12-29 (rcd, FRODOCK and IMOD also on 2026-12-28). "Original" means the program built from the git main branch of this repository (or its shipped binary where the source cannot be built alone). The owner considers the refactor correct.

Original = sbg/bin/korpe_gcc shipped in git main "version 1.0" (2024-07-05) (source builds only with the old monorepo). tests/golden/check.sh -b for each binary with korpm/pot/korp6Dv1.bin and dunbrack.bin: six cases (3CXM loops, rmsd, loopenv, bf, rama -e 56, CASP12 multi-run), 12 hashes identical. HEAD needs Armadillo 7.96-9.x (conda env arma9). The korp program has no original in main and is not compared. The owner considers the refactor correct.
