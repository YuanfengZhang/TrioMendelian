#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .local/tmp
export TMPDIR="$PWD/.local/tmp"
export NXF_TEMP="$TMPDIR"
export NXF_SYNTAX_PARSER="${NXF_SYNTAX_PARSER:-v1}"
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
export NFT_JAVA_ARGS="${NFT_JAVA_ARGS:-} -Djava.io.tmpdir=$TMPDIR"
# Flags alone (e.g. --ci or --shard=1/2) should run publication suites only.
has_path=false
skip_value=false
for arg in "$@"; do
    if $skip_value; then skip_value=false; continue; fi
    case "$arg" in
        --profile|--tag|--filter|--shard|--shard-strategy|-c|--config|--csv|--graph|--log|--lib|--plugins|--tap|--junitxml|--changed-since|--changed-until) skip_value=true ;;
        -*) ;;
        *) has_path=true ;;
    esac
done
if ! $has_path; then
    set -- modules subworkflows tests "$@"
fi
exec nf-test test "$@"
