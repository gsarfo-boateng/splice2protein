#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="${PREFIX:-$HOME/.local}"
LIBDIR="$PREFIX/lib/splice2protein"
BINDIR="$PREFIX/bin"

if [[ ! -f "$ROOT/target/splice2protein.jar" ]]; then
  "$ROOT/build.sh"
fi

mkdir -p "$LIBDIR" "$BINDIR"
cp "$ROOT/target/splice2protein.jar" "$LIBDIR/splice2protein.jar"

cat > "$BINDIR/splice2protein" <<LAUNCHER
#!/usr/bin/env bash
set -euo pipefail
exec java -jar "$LIBDIR/splice2protein.jar" "\$@"
LAUNCHER
chmod +x "$BINDIR/splice2protein"

echo "Installed Splice2Protein to:"
echo "  $LIBDIR/splice2protein.jar"
echo "  $BINDIR/splice2protein"
echo
echo "If needed, add $BINDIR to PATH."
