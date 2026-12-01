#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .local/provenance
mapfile -t images < <("${PYTHON:-python}" - <<'PYTHON'
from pathlib import Path
import re

text = Path('conf/containers.config').read_text()
for image in sorted(set(re.findall(r"container = '([^']+)'", text))):
    print(image)
PYTHON
)
for image in "${images[@]}"; do
    docker image inspect "$image" --format '{{json .RepoTags}} {{.Id}} {{json .RepoDigests}}'
done > .local/provenance/images.txt
