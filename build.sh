#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

if ! command -v javac >/dev/null 2>&1; then
  echo "ERROR: javac was not found. Install JDK 17 or newer." >&2
  exit 1
fi

# Ignore "Picked up JAVA_TOOL_OPTIONS ..." lines that some JVM setups print first.
JAVA_MAJOR="$(javac -version 2>&1 | grep -E '^javac ' | awk '{print $2}' | cut -d. -f1)"
if [[ "$JAVA_MAJOR" -lt 17 ]]; then
  echo "ERROR: Splice2Protein requires JDK 17 or newer. Found: $(javac -version 2>&1)" >&2
  exit 1
fi

rm -rf build target
mkdir -p build/classes target

# Skip macOS AppleDouble files (._*), which external drives formatted exFAT/FAT collect;
# a file such as ._Main.java would otherwise be handed to javac.
find src/main/java -name '*.java' ! -name '._*' -print | sort > build/sources.txt
javac --release 17 -encoding UTF-8 -d build/classes @build/sources.txt

if [[ -d src/main/resources ]]; then
  cp -R src/main/resources/. build/classes/
fi
find build/classes -name '._*' -type f -delete

cat > build/MANIFEST.MF <<'MANIFEST'
Manifest-Version: 1.0
Main-Class: org.splice2protein.Main
Implementation-Title: Splice2Protein
Implementation-Version: 1.2.1

MANIFEST

jar cfm target/splice2protein.jar build/MANIFEST.MF -C build/classes .
find build target -name '._*' -type f -delete 2>/dev/null || true

echo "Built: $ROOT/target/splice2protein.jar"
