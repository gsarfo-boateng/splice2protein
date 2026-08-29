#!/usr/bin/env bash
set -Eeuo pipefail

PREFIX="${1:-$HOME/.local}"
VERSION="1.1.0"
JAR_SRC="target/splice2protein-${VERSION}.jar"

if [[ ! -f "$JAR_SRC" ]]; then
  echo "Building splice2protein..."
  mvn -DskipTests package
fi

mkdir -p \
  "$PREFIX/bin" \
  "$PREFIX/lib/splice2protein"

cp "$JAR_SRC" \
   "$PREFIX/lib/splice2protein/splice2protein-${VERSION}.jar"

cp "bin/splice2protein" \
   "$PREFIX/bin/splice2protein"

chmod +x "$PREFIX/bin/splice2protein"

echo
echo "Installed:"
echo "  $PREFIX/bin/splice2protein"
echo "  $PREFIX/lib/splice2protein/splice2protein-${VERSION}.jar"
echo
echo "If needed, add this to your shell configuration:"
echo "  export PATH=\"$PREFIX/bin:\$PATH\""
