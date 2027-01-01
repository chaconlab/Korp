# Case table for check.sh.  Sourced, not executed.
#
# Each entry of GOLDEN_CASES is  "name|tool|input|first_n|pdbdir|flags".
#   name    : identifier for --case
#   tool    : korpe
#   input   : repository-relative file copied into the run directory and passed
#             as the single unlabeled argument.  A leading "golden/" means the
#             file lives under tests/golden/cases/ instead of the repo root.
#   first_n : how many leading lines of that list to keep, or "all" for the
#             whole file.  Only meaningful for text lists; "all" copies PDBs
#             byte for byte.
#   pdbdir  : repository-relative directory passed as --dir; "-" for korpe, which
#             reads its PDBs from the run directory.
#   flags   : arguments; the placeholders below are expanded by check.sh
#             @SCORE@   the KORP potential map   (--score_file)
#             @RAMA@    Dunbrack's neighbour PDFs (--rama_file)
#             @OUT@     output basename (-o)
#   flags is word-split through `eval`, so keep shell metacharacters
#   out of it.
#
# GOLDEN_EXTRA[name] is a whitespace-separated list of repository-relative
# paths copied beside the input (loop Multi-PDBs, decoy PDBs, ...).
#
# The cases reach different branches of korpe.cpp: single-run vs multi-run, the
# RMSD statistics block, --loopenv, --bf and the KORP+RAMA (-e 56) model.

GOLDEN_CASES=(
  # ---- korpe -------------------------------------------------------------
  # Real loop case from rcd6/ (3CXM with its 1000-model Multi-PDB), the exact
  # invocation README.md documents.
  "korpe_3cxm_loops|korpe|rcd6/3CXM.pdb|all|-|--loops 3CXM_closed.pdb --score_file @SCORE@ -o @OUT@"
  "korpe_3cxm_rmsd|korpe|rcd6/3CXM.pdb|all|-|--loops 3CXM_closed.pdb --score_file @SCORE@ -o @OUT@ --rmsd"
  "korpe_3cxm_loopenv|korpe|rcd6/3CXM.pdb|all|-|--loops 3CXM_closed.pdb --score_file @SCORE@ -o @OUT@ --loopenv"
  "korpe_3cxm_bf|korpe|rcd6/3CXM.pdb|all|-|--loops 3CXM_closed.pdb --score_file @SCORE@ -o @OUT@ --bf 0.3"
  # KORP + Ramachandran (the --rf/--rama_model protocol of README.md).
  "korpe_3cxm_rama|korpe|rcd6/3CXM.pdb|all|-|--loops 3CXM_closed.pdb --score_file @SCORE@ --rama_file @RAMA@ -e 56 --rf 2 -o @OUT@"
  # Multi-run mode over real CASP12 decoys (writes <out>_score.txt).
  "korpe_casp12_3|korpe|golden/casp12_3.txt|all|-|--score_file @SCORE@ -o @OUT@"
)

declare -A GOLDEN_EXTRA=(
  [korpe_3cxm_loops]="rcd6/3CXM_closed.pdb"
  [korpe_3cxm_rmsd]="rcd6/3CXM_closed.pdb"
  [korpe_3cxm_loopenv]="rcd6/3CXM_closed.pdb"
  [korpe_3cxm_bf]="rcd6/3CXM_closed.pdb"
  [korpe_3cxm_rama]="rcd6/3CXM_closed.pdb"
  [korpe_casp12_3]="CASP12DCsel20/T0860D1.pdb CASP12DCsel20/T0860D1_s026m1.pdb CASP12DCsel20/T0860D1_s119m1.pdb"
)
