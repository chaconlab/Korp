# Korp
Knowledge-base ORientational Potential (KORP) utilizes a 6D joint probability and a minimalist representation to outperform state-of-the-art statistical potentials for protein and loop modeling. The basic instructions for computing KORP energies for loops and proteins are described here. 

Please, cite our work if our tools or benchmarks become useful for your research:

López-Blanco J.R. and Chacón P. (2019) KORP: Knowledge-based 6D potential for fast protein and loop modeling. Bioinformatics 35 (17) 3013–3019. <a href="https://academic.oup.com/bioinformatics/article/35/17/3013/5289323"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a> <a href="https://chaconlab.org/PDF/2019_bioinfo.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" align="top" border="0" /></a>

## Quick start

```bash
git clone https://github.com/chaconlab/Korp.git
cd Korp
cmake -S . -B build
cmake --build build -j
```

The executables land in `sbg/bin`: `korpe_gcc`, `korp_gcc` and `pdbtool_gcc` with GCC, `korpe`,
`korp` and `pdb` with icpx. Pass `-DKORP_BUILD_KORP=OFF` to skip `korp` and its Armadillo
requirement.

```bash
sbg/bin/korpe_gcc --help
```

The maps are the reason a bare clone cannot score anything: they are too large to duplicate here,
so `korpe` needs a `--score_file` you bring from elsewhere. korpm ships both under `pot/` as
git-LFS objects. Put `korp6Dv1.bin` at the root of this clone, which is where the examples below
and the golden harness look for it, and the loop example runs end to end:

```bash
cp <korpm>/pot/korp6Dv1.bin .
cd rcd6
../sbg/bin/korpe_gcc 3CXM.pdb --loops 3CXM_closed.pdb --score_file ../korp6Dv1.bin -o 3CXM_result
```

chaconlib is fetched at configure time, so the first configure needs git and network. An existing
checkout can be used instead with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

A default build writes into the tracked `sbg/bin` and overwrites the shipped
`sbg/bin/korpe_gcc`. Use `-DKORP_BIN_DIR=<dir>` to keep the working tree clean.

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| C++ compiler | every program | `g++` by default, `icpx` with `-DKORP_INTEL=ON` |
| CMake >= 3.16 | the build | `cmake_minimum_required(VERSION 3.16)` |
| git and network | the first configure | chaconlib arrives through CMake `FetchContent`, pinned to `KORP_CHACONLIB_TAG` |
| Armadillo 7.960 to 9.x | `korp` only | `find_path(armadillo)` and `find_library(armadillo)`; `conda install -c conda-forge armadillo=9.900.5` and `-DCMAKE_PREFIX_PATH=<prefix>`, or `-DKORP_BUILD_KORP=OFF`. `korp_gmm.cpp` uses `gmm_full`, added in 7.960, and the `sort_index(X, 0/1)` form that Armadillo 10 removed |
| OpenMP | `korp` | `-fopenmp` is always on, not an option |
| Intel oneAPI (`icpx`, MKL) | the Intel flavor only | passes `-qmkl`; the GCC build needs no MKL, LAPACK or BLAS |
| A KORP potential map | running `korpe` | not in this repository; korpm ships `pot/korp6Dv1.bin` and `pot/dunbrack.bin` as git-LFS objects |

## Build options

| Option | Default | Effect |
|---|---|---|
| `KORP_INTEL` | `OFF` | Build with `icpx` and `-qmkl`; the binaries lose the `_gcc` suffix. The configure fails if `icpx` is not found, or if the compiler CMake actually picked is not Intel |
| `KORP_USE_ENV_FLAGS` | `OFF` | Honour `CXXFLAGS`/`CFLAGS`/`CPPFLAGS`/`LDFLAGS` from the shell. Off by default: an active conda environment exports `-march=native` there, and the old makefiles ignored it |
| `KORP_BUILD_PDBTOOL` | `ON` | Also build the `pdb` utility, from chaconlib's `apps/pdb` |
| `KORP_BUILD_KORP` | `ON` | Also build the `korp` potential-map builder, which pulls in the Armadillo requirement |
| `KORP_BIN_DIR` | `sbg/bin` | Where the executables are written. The default is the tracked directory, so point it at a scratch dir to keep the shipped binaries untouched |
| `KORP_CHACONLIB_TAG` | `f0ca4f48456fa5dd70e0063cfdec252a360e9bc3` | chaconlib commit or tag to build against |
| `FETCHCONTENT_SOURCE_DIR_CHACONLIB` | unset | Use a local chaconlib checkout instead of cloning one |
| `CMAKE_BUILD_TYPE` | `Release` | CMake's own Release flags are cleared, because `-DNDEBUG` would disable `assert()`; every flag comes from the per-target lists in `CMakeLists.txt` |

There is no `KORP_MPI`: Korp never had an MPI variant.

## Other flavors

Intel oneAPI, with Armadillo available to CMake:

```bash
source /opt/intel/oneapi/setvars.sh
cmake -S . -B build-intel -DKORP_INTEL=ON -DCMAKE_PREFIX_PATH=<armadillo-prefix>
cmake --build build-intel -j              # sbg/bin/korpe, korp, pdb
```

Tested on 2026-12-23 with icpx 2026.2.1, MKL 2026.2 and Armadillo 9.900.5. It passes
`-fp-model=precise`: with the icpx default (`fast`) about 10 of every 1000 loop energies change,
because rounding moves a value to the next bin of the map. With it `korpe` gives the g++ energies;
`check.sh` still reports one case, `korpe_3cxm_rmsd`, for one RMSD that differs in the sixth
decimal. The shipped `sbg/bin/korpe` (rebuilt on 2026-12-30) needs GLIBC 2.38 and the MKL 2026
libraries (`libmkl_*.so.3`). Potential maps produced by `korp` agree with the g++ ones within
0.0003. Complete Gaussian (`--ngauss`) maps were not tested.

Without network, or against a local chaconlib checkout:

```bash
cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
```

`sbg/compile_korp.sh` runs the same configure and build, forwards any argument to `cmake`, and
reads `KORP_BUILD_DIR` and `KORP_BIN_DIR` from the environment.

## Tests

There is no `ctest` wiring; the golden harness is run directly. It needs both maps, and without
`-b` it checks the tracked `sbg/bin/korpe_gcc`:

```bash
cp <korpm>/pot/korp6Dv1.bin <korpm>/pot/dunbrack.bin .
tests/golden/check.sh                          # the tracked sbg/bin/korpe_gcc
tests/golden/check.sh -b /tmp/korp-bin/korpe_gcc
```

`--score_file` and `--rama_file` point them somewhere else, or `KORP_SCORE_FILE` and
`KORP_RAMA_FILE` hold the paths.

It runs six real `korpe` cases (the `3CXM` loop run from `rcd6/`, the same with `--rmsd`,
`--loopenv`, `--bf 0.3`, the KORP plus Ramachandran model `-e 56 --rf 2`, and a multi-run over
three `CASP12DCsel20` entries) and compares 12 hashes against
`tests/golden/reference/hashes.txt`. Only file locations are normalised; every score, energy and
RMSD is hashed as printed. `korp` and `pdbtool` are not covered. `tests/golden/README.md`
documents the cases and the flags.

## Lineage

KORPM is the original project (its repo history runs from 2021). KORP (`Korp`) was a 2024 slim carve-out of that same codebase: the shared `sbg` libraries (`libpdb`, `libtools`, `libenergy`, `cmdl`) were byte-identical to KORPM's, and `Korp` added only the standalone `korpe` scorer front-end.

KORP and KORPM are sibling applications on the same core. That core (`libpdb`, `libtools`, `libenergy`, `libsas`, the KORP library `libkorp` and the `pdb` utility) lives in [chaconlab/chaconlib](https://github.com/chaconlab/chaconlib), and each repository fetches it on its own at build time (CMake `FetchContent`). Neither repository uses the other.

## Source Code

This repository holds two programs:

- `src/korpe/`: `korpe`, the KORP energy scorer for proteins and loops.
- `src/korp/`: `korp` (`korp.cpp`, `korp_fram.h`), which builds the KORP potential maps. It is compiled together with chaconlib's `libkorp`, as the old `sbg/src/korp` makefile did.

The rest is the KORP packaging: the CASP12 decoy set (`CASP12DCsel20/`), the loop example (`rcd6/`), the golden test (`tests/golden/`) and this documentation. Known defects are in `ISSUES.md`.

### Building

The build is CMake (>= 3.16) and is covered above by Quick start, Requirements, Build options and
Other flavors. `docs/REFACTOR.md` records what replaced the Eclipse CDT `Release_*` makefiles and
the duplicated `sbg` libraries this repository used to carry, and `VERIFICATION.md` the
equivalence check against the binary the authors shipped.

Two older documents ship here and were not rewritten: `src/korpe/README.txt` is the long `korpe`
manual that came with the program, and `sbg/README_korp.txt` is the KORP v1.22 release note of
November 2018. Both still describe the old `sbg/src` layout and the pre-compiled binaries in
`sbg/bin/`.

## Protein modeling

The KORP energy computation for protein model is fast and easy with "korpe"

### Single case

In this case, just provide a PDB file of the protein and the corresponding energy map. For example, in directory CASP12DCsel20/ run:
```
#> korpe T0902D1_s432m2.pdb --score_file ../korp6Dv1.bin
The computed energy will be prompted to screen
```

### Multiple run

For multiple proteins just input a plain text file with the basenames of the PDBs, i.e. a list of PDB file names without the .pdb extension. As an example, in directory CASP12DCsel20/ you can run:
```
#> korpe casp12dcsel20.txt --score_file ../korp6Dv1.bin -o korp6D
```

Tips & tricks
- Check the path of the energy map file korp6Dv1.bin.
- Use a correct residue numeration in the PDB, it may be important for bonding/non-bonding contact discrimination.
- KORP energy is side-chain independent, it only requires the coordinates of the N, CA, and C atoms.

## Loop modeling

### Single run

For a single case run, just provide a PDB file (filename.pdb) of the protein and a Multi-PDB file with all the loops to be assessed (multi_loops.pdb)
```
#> korpe filename.pdb --loops multi_loops.pdb --score_file path_to_map/korp6Dv1.bin -o basename
```
In the output basename.txt file you will find a table with the KORP energies. For example in the directory rcd6/ you can run:
```
#> korpe 3CXM.pdb --loops 3CXM_closed.pdb --score_file ../korp6Dv1.bin -o 3CXM_result
```
and check the 3CXM_result.txt file.

### Multiple run

For a multiple cases run, use a plain text file with the base names of the protein PDBs, i.e. a list of PDB file names without the .pdb extension (filename_list.txt), and the common suffix of the loops Multi-PDB files (_loops.pdb) instead.
```
#> korpe filename_list.txt --loops _loops.pdb --score_file path_to_map/korp6Dv1.bin -o suffix
```
For each XXX entry in the filename_list.txt you will find a file name XXX_suffix.txt with the corresponding a table with the KORP energies. For example, in the directory rcd6/ you can run:
```
#> korpe rcd6_ids.txt --loops _closed.pdb --score_file ../korp6Dv1.bin -o output
```

Tips & tricks:

- The presence of one N-terminal and one C-terminal residue (anchors) in the Multi-PDB file is mandatory
- Both the protein PDB and the loops Multi-PDB must be numerated consistently
- Check the path of the energy map file korp6Dv1.bin
- KORP energy is side-chain independent, it only requires the coordinates of the N, CA, and C mainchain atoms. You can save reading time by input only N,CA,C pdb files. 
- If benchmarking, add the --rmsd flag and provide a complete PDB (with nativeloop) to obtain complete KORP energy statistics in the output_score.txt file. For example, use these commands for single and multiple runs:
```
#> korpe 1h3n12A559.pdb --loops 1h3n12A559_closed.pdb --score_file ../korp_loop_v101.bin -o output --rmsd
#> korpe rcd6_ids.txt --loops _closed.pdb --score_file ../korp6Dv1.bin -o output --rmsd
```


