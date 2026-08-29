#!/usr/bin/env bash
set -Eeuo pipefail

PREFIX="${1:-$HOME/.local}"
VERSION="1.1.0"
IMAGE_URI="${SPLICE2PROTEIN_BUILD_IMAGE:-docker://maven:3.9-eclipse-temurin-17}"

PROJECT_DIR="$(pwd)"
LIB_DIR="${PREFIX}/lib/splice2protein"
BIN_DIR="${PREFIX}/bin"
SIF="${LIB_DIR}/maven-temurin17.sif"
JAR_DST="${LIB_DIR}/splice2protein-${VERSION}.jar"
WRAPPER="${BIN_DIR}/splice2protein"

if [[ ! -f "${PROJECT_DIR}/pom.xml" ]]; then
    echo "ERROR: Run this script from the root of the splice2protein source directory." >&2
    exit 1
fi

if ! command -v apptainer >/dev/null 2>&1; then
    if command -v module >/dev/null 2>&1; then
        module load apptainer/1.3.5 || true
    fi
fi

if ! command -v apptainer >/dev/null 2>&1; then
    echo "ERROR: apptainer is not available." >&2
    exit 1
fi

mkdir -p "${LIB_DIR}" "${BIN_DIR}"

if [[ ! -s "${SIF}" ]]; then
    echo "Pulling Java 17 + Maven container..."
    apptainer pull "${SIF}" "${IMAGE_URI}"
else
    echo "Using existing container: ${SIF}"
fi

echo
echo "Container Java:"
apptainer exec "${SIF}" java -version

echo
echo "Container Maven:"
apptainer exec "${SIF}" mvn -version

echo
echo "Building Splice2Protein..."
apptainer exec \
    --bind "${PROJECT_DIR}:${PROJECT_DIR}" \
    --pwd "${PROJECT_DIR}" \
    "${SIF}" \
    mvn -DskipTests package

JAR_SRC="${PROJECT_DIR}/target/splice2protein-${VERSION}.jar"

if [[ ! -s "${JAR_SRC}" ]]; then
    echo "ERROR: expected JAR not found: ${JAR_SRC}" >&2
    exit 1
fi

cp "${JAR_SRC}" "${JAR_DST}"

cat > "${WRAPPER}" <<EOF
#!/usr/bin/env bash
set -Eeuo pipefail

SIF="\${SPLICE2PROTEIN_SIF:-${SIF}}"
JAR="\${SPLICE2PROTEIN_JAR:-${JAR_DST}}"

if ! command -v apptainer >/dev/null 2>&1; then
    if command -v module >/dev/null 2>&1; then
        module load apptainer/1.3.5 >/dev/null 2>&1 || true
    fi
fi

if ! command -v apptainer >/dev/null 2>&1; then
    echo "ERROR: apptainer is not available." >&2
    exit 1
fi

exec apptainer exec \
    "\${SIF}" \
    java \${SPLICE2PROTEIN_JAVA_OPTS:--Xmx16g} \
    -jar "\${JAR}" \
    "\$@"
EOF

chmod +x "${WRAPPER}"

echo
echo "Installation complete."
echo "Executable: ${WRAPPER}"
echo "JAR:        ${JAR_DST}"
echo "Container:  ${SIF}"
echo
echo "Add to PATH if needed:"
echo "  export PATH=\"${BIN_DIR}:\$PATH\""
echo
echo "Test with:"
echo "  splice2protein --help"
