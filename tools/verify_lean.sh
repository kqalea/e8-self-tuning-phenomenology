#!/usr/bin/env bash
# Lean 4 verification gate for the Paper 4 formalisation modules.
#
# Adapted from the mother repository's tools/verify_lean.sh.  The mother-repo
# gate [4/5] cross-checks Lean theorems against Paper 1/5/6 engine logs; those
# logs are not part of this standalone Paper 4 repository, so that cross-paper
# gate is intentionally omitted here (it remains in the mother repo).
#
#  1. forbidden tokens in the Lean sources (sorry / admit / custom axiom /
#     native_decide / trustCompiler / ofReduceBool)
#  2. lake build with 0 error / 0 warning        (only when a Lean toolchain is
#  3. every audited theorem's #print axioms set     present; skipped under
#     lies inside {propext, Classical.choice, Quot.sound}   --static)
#
# Usage:
#   tools/verify_lean.sh            static scan + full Lean build/audit if lake
#   tools/verify_lean.sh --static   static forbidden-token scan only (CI-safe,
#                                   needs neither Lean nor the mathlib cache)
#
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LEAN4="$ROOT/formal/lean4"
STATIC=0
for arg in "$@"; do
  case "$arg" in
    --static) STATIC=1 ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done

LOG_DIR="${TMPDIR:-/tmp}"
BUILD_LOG="$LOG_DIR/verify_lean_build.log"
AUDIT_LOG="$LOG_DIR/verify_lean_audit.log"
FORBIDDEN='\b(sorry|admit|axiom|native_decide|trustCompiler|ofReduceBool)\b'
ALLOWED="propext Classical.choice Quot.sound"

if [ ! -d "$LEAN4/E8Core" ]; then
  echo "ERROR: Lean sources not found at $LEAN4/E8Core" >&2
  exit 1
fi
cd "$LEAN4"
FAIL=0

echo "== [1/4] forbidden tokens =="
HITS=$(grep -rnE "$FORBIDDEN" E8Core/ E8Core.lean || true)
if [ -n "$HITS" ]; then echo "$HITS"; FAIL=1; echo "   tokens: FAILED"; else echo "   tokens: none"; fi
N_SORRY=$( (grep -rE '\bsorry\b' E8Core/ E8Core.lean || true) | wc -l | tr -d ' ')
N_NATIVE=$( (grep -rE '\bnative_decide\b' E8Core/ E8Core.lean || true) | wc -l | tr -d ' ')
echo "   sorry: $N_SORRY   native_decide: $N_NATIVE"
if [ "$N_SORRY" -ne 0 ] || [ "$N_NATIVE" -ne 0 ]; then FAIL=1; fi

if [ "$STATIC" -eq 1 ]; then
  echo "== [2/4] lake build: SKIPPED (--static) =="
  echo "== [3/4] #print axioms: SKIPPED (--static) =="
else
  if ! command -v lake >/dev/null 2>&1; then
    if [ -x "$ROOT/../.lean/elan/bin/lake" ]; then
      export ELAN_HOME="$ROOT/../.lean/elan"
      export PATH="$ELAN_HOME/bin:$PATH"
    else
      echo "   lake not found: skipping build/axiom gates (static gate still enforced)"
      echo "   install elan / Lean 4.36 and rerun without --static for the full gate"
      echo "== [4/4] verdict =="
      [ "$FAIL" -eq 0 ] && echo "PASS: Lean sources static gate (0 sorry / 0 native_decide / 0 forbidden tokens)" || { echo "FAIL"; exit 1; }
      exit 0
    fi
  fi

  echo "== [2/4] lake build =="
  lake build > "$BUILD_LOG" 2>&1 || FAIL=1
  if grep -qE "error" "$BUILD_LOG"; then FAIL=1; fi
  if grep -qE "warning:" "$BUILD_LOG"; then FAIL=1; fi
  tail -2 "$BUILD_LOG"
  if [ "$FAIL" -eq 0 ]; then echo "   build: 0 error / 0 warning"; else echo "   build: FAILED"; fi

  echo "== [3/4] #print axioms whitelist =="
  lake env lean E8Core/Audit.lean > "$AUDIT_LOG" 2>&1 || true
  if grep -qiE "error|sorryAx|Lean.ofReduceBool|Lean.trustCompiler" "$AUDIT_LOG"; then
    grep -iE "error|sorryAx|Lean.ofReduceBool|Lean.trustCompiler" "$AUDIT_LOG" | head -5
    FAIL=1
  fi
  N_THEOREMS=$(grep -c "^#print axioms " E8Core/Audit.lean)
  N_PRINTED=$(grep -cE "depends on axioms|does not depend on any axioms" "$AUDIT_LOG" || true)
  echo "   audited theorems: $N_PRINTED / $N_THEOREMS"
  if [ "$N_PRINTED" -ne "$N_THEOREMS" ]; then FAIL=1; fi
  BAD=0
  while IFS= read -r line; do
    ax=$(printf '%s' "$line" | sed -n 's/.*depends on axioms: \[\(.*\)\]/\1/p')
    if [ -z "$ax" ]; then continue; fi
    for a in $(printf '%s' "$ax" | tr ',' ' '); do
      case " $ALLOWED " in
        *" $a "*) ;;
        *) echo "   DISALLOWED dependency: $a   (in: $line)"; BAD=1; FAIL=1 ;;
      esac
    done
  done < <(grep "depends on axioms" "$AUDIT_LOG")
  if [ "$BAD" -eq 0 ]; then echo "   dependencies: inside {propext, Classical.choice, Quot.sound}"; fi
fi

echo "== [4/4] verdict =="
if [ "$FAIL" -eq 0 ]; then
  if [ "$STATIC" -eq 1 ]; then
    echo "PASS: Lean sources static gate (0 sorry / 0 native_decide / 0 forbidden tokens)"
  else
    echo "PASS: Lean 4 formalisation chain verified"
  fi
else
  echo "FAIL"
  exit 1
fi
