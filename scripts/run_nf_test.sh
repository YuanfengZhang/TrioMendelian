#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .work/tmp
export TMPDIR="$PWD/.work/tmp"
export NXF_JAVA_HOME="${NXF_JAVA_HOME:-}"
# nf-test 0.9.3 generates spread calls that require the legacy DSL parser.
export NXF_SYNTAX_PARSER="${NXF_SYNTAX_PARSER:-v1}"
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
# nf-test 0.9.3 requires Java 17; Nextflow uses the JDK given by NXF_JAVA_HOME.
exec "${NFTEST_JAVA:-/usr/lib/jvm/java-17-openjdk-amd64/bin/java}" \
    -Djava.io.tmpdir="$TMPDIR" \
    -jar "${NFTEST_JAR:-$PWD/.work/tools/nf-test/nf-test.jar}" test "$@"
