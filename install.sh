#!/usr/bin/env bash
# Build and optionally pip-install + verify msspec_fast_SE (factorised edge recursion).
# Usage:
#   ./install.sh [--pip] [--test]
#   PYTHON=/path/to/python ./install.sh [--pip] [--test]

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DO_PIP=0
DO_TEST=0
CUDA="${CUDA:-0}"

while [ "$#" -gt 0 ]; do
    case "$1" in
        --pip)
            DO_PIP=1
            ;;
        --test)
            DO_TEST=1
            ;;
        --cuda)
            CUDA=1
            ;;
        -h|--help)
            cat <<'EOF'
Usage: ./install.sh [--pip] [--test] [--cuda]

Options:
  --pip    Install code/src into the target Python environment via pip
           (--no-build-isolation --no-deps).
  --test   Run examples/run_example.py recursion and compare against
           examples/reference/enumeration.csv.
  --cuda   Build CUDA=1 GPU-accelerated extension (default: CUDA=0 or $CUDA env).

Environment:
  PYTHON   Python executable to build and test against (default: python3 or python).
  CUDA     Set CUDA=1 to build GPU kernels (or pass --cuda).
EOF
            exit 0
            ;;
        *)
            echo "ERROR: unknown option '$1' (see --help)" >&2
            exit 2
            ;;
    esac
    shift
done

if [ -n "${PYTHON:-}" ]; then
    PY="$PYTHON"
elif command -v python3 >/dev/null 2>&1; then
    PY="$(command -v python3)"
elif command -v python >/dev/null 2>&1; then
    PY="$(command -v python)"
else
    echo "ERROR: could not find python3 or python; set PYTHON=/path/to/python." >&2
    exit 1
fi

if ! command -v "$PY" >/dev/null 2>&1; then
    echo "ERROR: Python executable '$PY' not found." >&2
    exit 1
fi
PY="$(command -v "$PY")"
export PATH="$(dirname "$PY"):$PATH"

for tool in gfortran make; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "ERROR: required build tool '$tool' not found on PATH." >&2
        exit 1
    fi
done

"$PY" - <<'PYEOF'
import shutil
import sys

if sys.version_info < (3, 5):
    sys.exit(f"ERROR: Python >= 3.5 required, found {sys.version.split()[0]}.")

missing = []
for pkg in ("numpy", "scipy", "ase"):
    try:
        __import__(pkg)
    except ImportError:
        missing.append(pkg)

if missing:
    sys.exit(
        f"ERROR: missing required Python package(s): {', '.join(missing)}. "
        "Install dependencies from code/src/pip.freeze first."
    )

try:
    import numpy.f2py  # noqa: F401
except Exception as exc:
    sys.exit(f"ERROR: numpy.f2py failed to import: {exc}")

if sys.version_info >= (3, 12):
    has_meson = shutil.which("meson") is not None
    has_ninja = shutil.which("ninja") is not None
    if not (has_meson and has_ninja):
        try:
            import mesonbuild  # noqa: F401
            has_meson = True
        except ImportError:
            pass
    if not (has_meson and has_ninja):
        print(
            "WARNING: Python >= 3.12 detected and 'meson'/'ninja' not both found on PATH.\n"
            "         numpy.f2py requires meson + ninja on Python >= 3.12 (distutils was removed).\n"
            "         If the build fails, install them with: pip install meson ninja",
            file=sys.stderr,
        )
PYEOF

echo "Building MsSpec Fortran extensions with $PY (CUDA=$CUDA) ..."
make -C "$ROOT/code" pybinding NO_VENV=1 CUDA="$CUDA" PYTHON="$PY"

if [ "$DO_PIP" -eq 1 ]; then
    echo "Installing msspec into $PY via pip ..."
    "$PY" -m pip install --no-build-isolation --no-deps "$ROOT/code/src"
fi

if [ "$DO_TEST" -eq 1 ]; then
    VERIFY_DIR="$ROOT/.verify_tmp"
    rm -rf "$VERIFY_DIR"
    mkdir -p "$VERIFY_DIR/mplconfig" "$VERIFY_DIR/out"
    cleanup() {
        rm -rf "$VERIFY_DIR"
    }
    trap cleanup EXIT

    export TMPDIR="${TMPDIR:-$VERIFY_DIR}"
    export MPLCONFIGDIR="${MPLCONFIGDIR:-$VERIFY_DIR/mplconfig}"

    echo "Running factorised edge-recursion verification test ..."
    if [ "$DO_PIP" -eq 1 ]; then
        env -u PYTHONPATH OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 \
            "$PY" "$ROOT/examples/run_example.py" recursion "$VERIFY_DIR/out" >"$VERIFY_DIR/run.log" 2>&1
        CMP_OUT="$(env -u PYTHONPATH \
            "$PY" "$ROOT/examples/compare.py" "$VERIFY_DIR/out/recursion.csv" "$ROOT/examples/reference/enumeration.csv")"
    else
        PYTHONPATH="$ROOT/code/src" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 \
            "$PY" "$ROOT/examples/run_example.py" recursion "$VERIFY_DIR/out" >"$VERIFY_DIR/run.log" 2>&1
        CMP_OUT="$(PYTHONPATH="$ROOT/code/src" \
            "$PY" "$ROOT/examples/compare.py" "$VERIFY_DIR/out/recursion.csv" "$ROOT/examples/reference/enumeration.csv")"
    fi

    grep -E '^(EDGEDP:|EDGEDP GPU|recursion:)' "$VERIFY_DIR/run.log" || true
    printf '%s\n' "$CMP_OUT"

    if ! grep -q -F 'EDGEDP: ON (factorised)' "$VERIFY_DIR/run.log"; then
        echo "ERROR: verification run did not activate factorised EDGEDP!" >&2
        exit 1
    fi
    if [ "$CUDA" -eq 1 ] && ! grep -q -F 'EDGEDP: ON (factorised) [GPU]' "$VERIFY_DIR/run.log"; then
        echo "ERROR: CUDA=1 verification run fell back to CPU instead of using GPU!" >&2
        exit 1
    fi

    "$PY" - "$CMP_OUT" <<'PYEOF'
import re
import sys

txt = sys.argv[1]
m = re.search(r'max\|a-b\|/peak\(b\)\s*=\s*([0-9.eE+-]+)', txt)
if not m:
    sys.exit("ERROR: could not parse max|a-b|/peak(b) from compare.py output")
val = float(m.group(1))
if val >= 1e-5:
    sys.exit(f"ERROR: verification mismatch too large: max|a-b|/peak(b) = {val:.3e} >= 1e-5")
print(f"Verification PASSED (max|a-b|/peak(b) = {val:.3e} < 1e-5).")
PYEOF
fi

cat <<EOF

Build complete. Enable factorised edge recursion in your environment:
EOF
if [ "$DO_PIP" -eq 0 ]; then
    echo "  export PYTHONPATH=\"$ROOT/code/src:\${PYTHONPATH:-}\""
fi
cat <<'EOF'
  export MSSPEC_EDGEDP=1
  export MSSPEC_EDGEDP_FACT=1
  export OMP_NUM_THREADS=8
  export OPENBLAS_NUM_THREADS=1
EOF
