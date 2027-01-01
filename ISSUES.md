# Known issues

Defects found during the refactor. The open ones are recorded, not fixed:
fixing them would change what the programs do.

## korp-icont: the contacts-count check never fires

`readContactsHeader()` in chaconlib's `src/libkorp/korp_io.cpp` reads the
number of contacts of a contacts library into `*icont` and then tests
`icont`, the pointer, instead of the value (originally `icont <= 0`, now
written `icont == NULL`, the same test). A library that declares zero or a
negative number of contacts is not rejected with the intended "Invalid number
of contacts" message.

## korpe-shipped-multirun: the shipped Intel korpe crashes in multi-run mode

The version-controlled `sbg/bin/korpe` (Intel, "version 1.0", 2024) dies with a
segmentation fault on the golden case `korpe_casp12_3` (a text list of PDBs),
after printing the first `Processing` line. Binaries built from this repository,
with g++ or with icpx, run it correctly. The cause was not investigated.

## Fixed (2026-12-23)

- korp-needs-disk: generating a contacts library without `--disk` ended in a
  segmentation fault, because `contactPDB()` only writes to the file that
  `--disk` opens and `xin`, `f_cont` and `contacts` were uninitialised without
  it. The help already says that `--disk` is mandatory. korp now stops with
  "--disk is mandatory to generate a contacts library" and exit status 1. Runs
  with `--disk` give the same files as before.
- korp-zero-contacts: `korp_gcc 3CXM.pdb` (no STRIDE file) had the same cause.
  With `--disk` it ends normally and writes a library with 0 contacts.
