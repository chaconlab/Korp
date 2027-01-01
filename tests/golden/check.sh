#!/usr/bin/env bash
#
# Golden-output check for korpe (KORP).
#
# Runs a fixed set of protein- and loop-scoring cases with the tracked
# binary and prints one hash per output file.  Two builds that produce the
# same hashes are output-identical on those cases; that is the gate every
# refactor step has to clear.  See tests/golden/README.md.
#
#   tests/golden/check.sh --score_file MAP      # sbg/bin/korpe_gcc, all cases
#   tests/golden/check.sh -b /path/to/korpe     # another korpe build
#   tests/golden/check.sh --case korpe_3cxm_bf  # one case (repeatable)
#   tests/golden/check.sh --update              # rewrite reference/hashes.txt
#   tests/golden/check.sh --list                # print the case table
#
set -uo pipefail

KORP_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
GOLDEN="$KORP_ROOT/tests/golden"
REF="$GOLDEN/reference/hashes.txt"

BIN="$KORP_ROOT/sbg/bin/korpe_gcc"
# The maps are not in this repository; korpm ships both in pot/.
SCORE_FILE="${KORP_SCORE_FILE:-$KORP_ROOT/korp6Dv1.bin}"
RAMA_FILE="${KORP_RAMA_FILE:-$KORP_ROOT/dunbrack.bin}"
WORK="${TMPDIR:-/tmp}/korp_golden.$$"
UPDATE=0
LIST=0
KEEP=0
SELECTED=()

usage() { sed -n '3,20p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    -b|--bin)        BIN=$2; shift 2 ;;
    --score_file)    SCORE_FILE=$2; shift 2 ;;
    --rama_file)     RAMA_FILE=$2; shift 2 ;;
    -o|--out)        WORK=$2; shift 2 ;;
    --case)          SELECTED+=("$2"); shift 2 ;;
    --update)        UPDATE=1; shift ;;
    --list)          LIST=1; shift ;;
    --keep)          KEEP=1; shift ;;
    -h|--help)       usage; exit 0 ;;
    *) printf 'unknown argument: %s\n\n' "$1" >&2; usage >&2; exit 2 ;;
  esac
done

source "$GOLDEN/cases.sh"

if [ "$LIST" = 1 ]; then
  for c in "${GOLDEN_CASES[@]}"; do
    IFS='|' read -r name tool input n dir _ <<< "$c"
    printf '%-22s %-6s %-28s %s\n' "$name" "$tool" "$input" "${dir}/"
  done
  exit 0
fi

if [ ${#SELECTED[@]} -gt 0 ]; then
  for s in "${SELECTED[@]}"; do
    hit=0
    for c in "${GOLDEN_CASES[@]}"; do [ "${c%%|*}" = "$s" ] && hit=1; done
    [ "$hit" = 1 ] || { printf 'no such case: %s (--list shows the names)\n' "$s" >&2; exit 2; }
  done
fi

if [ "$UPDATE" = 1 ] && [ ${#SELECTED[@]} -gt 0 ]; then
  printf '%s\n' '--update needs every case, otherwise it writes a partial reference' >&2
  exit 2
fi

[ -x "$BIN" ]      || { printf 'no korpe executable at %s\n' "$BIN" >&2; exit 2; }
[ -f "$SCORE_FILE" ] || { printf 'missing KORP map: %s (see --score_file)\n' "$SCORE_FILE" >&2; exit 2; }
[ -f "$RAMA_FILE" ]  || { printf 'missing Dunbrack file: %s (see --rama_file)\n' "$RAMA_FILE" >&2; exit 2; }

# A crash must not dump a multi-hundred-megabyte core file into the run.
ulimit -c 0 2>/dev/null

mkdir -p "$WORK" || exit 2

hash_stream() { sha256sum | cut -d' ' -f1; }

# normalised hash of one produced file
hash_file() { # $1 = kind, $2 = path
  awk -v kind="$1" -v score="$SCORE_FILE" -v rama="$RAMA_FILE" \
      -v bin="$BIN" -v root="$KORP_ROOT" \
      -f "$GOLDEN/normalize.awk" "$2" | hash_stream
}

run_case() { # $1 = "name|tool|input|first_n|pdbdir|flags"
  IFS='|' read -r name tool input first_n pdbdir flags <<< "$1"
  local dir="$WORK/$name" src base exe staged

  case "$input" in
    golden/*) src="$GOLDEN/cases/${input#golden/}" ;;
    *)        src="$KORP_ROOT/$input" ;;
  esac
  [ -f "$src" ] || { printf '%s: missing input %s\n' "$name" "$src" >&2; return 1; }
  base=$(basename "$input")

  exe=$BIN

  rm -rf "$dir"; mkdir -p "$dir" || return 1
  if [ "$first_n" = all ]; then
    cp "$src" "$dir/$base"
  else
    head -n "$first_n" "$src" > "$dir/$base"
  fi
  local e
  for e in ${GOLDEN_EXTRA[$name]:-}; do
    [ -f "$KORP_ROOT/$e" ] || { printf '%s: missing input %s\n' "$name" "$KORP_ROOT/$e" >&2; return 1; }
    cp "$KORP_ROOT/$e" "$dir/"
  done

  # everything that was put in before the run; anything else that shows up
  # afterwards is program output and gets hashed
  staged="$WORK/.staged.$name"
  ( cd "$dir" && find . -type f | sort ) > "$staged"

  local expanded=${flags//@SCORE@/$SCORE_FILE}
  expanded=${expanded//@RAMA@/$RAMA_FILE}
  expanded=${expanded//@OUT@/out}
  [ "$pdbdir" = "-" ] || expanded="$expanded --dir $KORP_ROOT/$pdbdir"
  # shellcheck disable=SC2086  # the case table is the only source of $expanded
  eval "set -- $expanded"

  # The enclosing group swallows the shell's own notice if the child crashes;
  # its stderr still goes to _stdout and the exit code is on the hash line.
  { ( cd "$dir" && "$exe" "$base" "$@" ) > "$dir/_stdout" 2>&1; } 2>/dev/null
  local rc=$?

  printf '%s\t%s\t_stdout\t%s\n' "$name" "$rc" "$(hash_file stdout "$dir/_stdout")"
  local produced=0 f rel
  while IFS= read -r f; do
    rel=${f#./}
    grep -qxF "$f" "$staged" && continue
    [ "$rel" = "_stdout" ] && continue
    produced=1
    printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$rel" "$(hash_file raw "$dir/$rel")"
  done < <( cd "$dir" && find . -type f | sort )
  [ "$produced" = 1 ] || printf '%s\t%s\t_NO_OUTPUT_FILE_\t%s\n' "$name" "$rc" absent
  return 0
}

CURRENT="$WORK/hashes.txt"
{
  printf '# korpe golden output hashes\n'
  printf '# bin=%s\n' "$BIN"
  printf '# bin_sha256=%s\n' "$(hash_stream < "$BIN")"
  printf '# score_file=%s\n' "$SCORE_FILE"
  printf '# score_file_sha256=%s\n' "$(hash_stream < "$SCORE_FILE")"
  printf '# rama_file=%s\n' "$RAMA_FILE"
  printf '# generated=%s (informational, not compared)\n' "$(date -u +%FT%TZ)"
} > "$CURRENT"

failed=0
for c in "${GOLDEN_CASES[@]}"; do
  name=${c%%|*}
  if [ ${#SELECTED[@]} -gt 0 ]; then
    hit=0; for s in "${SELECTED[@]}"; do [ "$s" = "$name" ] && hit=1; done
    [ "$hit" = 1 ] || continue
  fi
  printf 'running %-22s ' "$name" >&2
  run_case "$c" >> "$CURRENT" || { printf 'STAGED_FAILED\n' >&2; failed=1; continue; }
  printf 'done\n' >&2
done

status=0
if [ "$failed" = 1 ]; then
  printf 'some cases could not even be staged\n' >&2
  status=1
fi
if [ "$UPDATE" = 1 ]; then
  mkdir -p "$(dirname "$REF")"
  { grep "^#" "$CURRENT"; grep "^[^#]" "$CURRENT" | sort; } > "$REF"
  printf 'reference updated: %s\n' "$REF" >&2
elif [ ! -f "$REF" ]; then
  printf 'no reference at %s; run with --update\n' "$REF" >&2; status=1
else
  ref_body="$WORK/ref.body"; cur_body="$WORK/cur.body"
  grep "^[^#]" "$REF" | sort > "$ref_body"
  grep "^[^#]" "$CURRENT" | sort > "$cur_body"
  if [ ${#SELECTED[@]} -gt 0 ]; then        # compare only the cases that ran
    awk -F'\t' -v names="${SELECTED[*]}" 'BEGIN{split(names,a," "); for(i in a) keep[a[i]]=1} keep[$1]' \
      "$ref_body" > "$ref_body.tmp" && mv "$ref_body.tmp" "$ref_body"
  fi
  # sorted on both sides: the reference is kept alphabetical, the run emits
  # case-table order, and a hash line is independent of the others
  if diff -u "$ref_body" "$cur_body" > "$WORK/diff.txt"; then
    printf 'PASS  %s hashes match %s\n' "$(wc -l < "$cur_body")" "$REF"
  else
    printf 'FAIL  output differs from %s\n\n' "$REF" >&2
    sed -n '1,200p' "$WORK/diff.txt" >&2
    status=1
  fi
fi

printf '\n-- %s hash lines --\n' "$(grep -c "^[^#]" "$CURRENT")"
grep '^[^#]' "$CURRENT"

[ "$KEEP" = 1 ] && printf '\nrun directories kept in %s\n' "$WORK"
[ "$KEEP" = 1 ] || rm -rf "$WORK"
exit $status
