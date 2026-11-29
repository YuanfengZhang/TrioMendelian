#!/usr/bin/env bash
# Acceptance tests that run the containers directly, independent of Nextflow.
set -euo pipefail
cd "$(dirname "$0")/.."
root="$PWD"
git check-ignore -q .local/probe || { echo '.local must be ignored' >&2; exit 1; }
[ -z "$(git ls-files -- .local)" ] || { echo '.local contains tracked files' >&2; exit 1; }
base="${IMAGE_TEST_DIR:-$root/.local/validation/image-tests}"
mkdir -p "$base" "$base/.tmp"
export TMPDIR="$base/.tmp"
xy_image="${XY_TOOLS_IMAGE:-triomendelian:local}"
# Refuse an implicit pull: image acceptance must use an existing local build.
docker image inspect "$xy_image" >/dev/null
happy='ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha'
run() {
    local image="$1" dir="$2"; shift 2
    docker run --rm -v "$root:$root" -w "$dir" -e TMPDIR="$base/.tmp" "$image" "$@"
}
mkdir -p "$base/sm" "$base/sv"
run "$happy" "$root" bash -euo pipefail -c '
    dir="$1"
    cp tests/data/reference.fa "$dir/reference.fa"
    samtools faidx "$dir/reference.fa"
    for role in mother father child; do
        bcftools norm -c e -m -any -f "$dir/reference.fa" "tests/data/$role.vcf" -Ou | bcftools sort -T "$TMPDIR/sort-$role" -Oz -o "$dir/$role.vcf.gz"
        tabix -f -p vcf "$dir/$role.vcf.gz"
    done
    bcftools merge "$dir"/{mother,father,child}.vcf.gz -Oz -o "$dir/merged.vcf.gz"
    tabix -f -p vcf "$dir/merged.vcf.gz"
    printf "trio\tmother\t0\t0\t2\t0\ntrio\tfather\t0\t0\t1\t0\ntrio\tchild\tfather\tmother\t2\t0\n" > "$dir/trio.ped"
' _ "$base/sm"
run "$xy_image" "$base/sm" bash -euo pipefail -c '
    bcftools +mendelian2 merged.vcf.gz -P trio.ped --child-sex female -m a -Oz -o bcftools.vcf.gz
    bcftools +mendelian2 merged.vcf.gz -P trio.ped --child-sex female -m c > bcftools.txt
'
run "$xy_image" "$base/sm" bash -euo pipefail -c '
    mkdir -p native
    vbt mendelian --child-sex female -mother mother.vcf.gz -father father.vcf.gz -child child.vcf.gz -ref reference.fa -outDir native -filter none -no-call explicit -thread-count 2
'
run "$xy_image" "$base/sm" bash -euo pipefail -c '
    export RTG_JAVA_OPTS="-Xmx4g -Djava.io.tmpdir=$TMPDIR"
    if [ ! -d reference.sdf ]; then rtg format -o reference.sdf reference.fa; fi
    rtg mendelian --child-sex female -i merged.vcf.gz -o rtgtools.vcf.gz -t reference.sdf --pedigree trio.ped --all-records
'
run "$happy" "$root" bash -euo pipefail -c '
    dir="$1"
    cp tests/data/reference.fa "$dir/reference.fa"
    samtools faidx "$dir/reference.fa"
    for role in mother father child; do
        bgzip -c "tests/data/$role.sv.vcf" > "$dir/$role.vcf.gz"
        tabix -f -p vcf "$dir/$role.vcf.gz"
    done
    cd "$dir"
    python3 "$2/bin/trio_utils.py" sv-prepare --inputs mother.vcf.gz father.vcf.gz child.vcf.gz --reference reference.fa
' _ "$base/sv" "$root"
# Use a fresh output path each run: phab refuses to overwrite existing output.
phab_run="$base/sv/phab-$(date +%s)"
mkdir -p "$phab_run"
run 'quay.io/biocontainers/truvari:5.4.0--pyhdfd78af_0' "$base/sv" truvari phab mother.supported.vcf.gz father.supported.vcf.gz child.supported.vcf.gz -r phab.bed -f reference.fa -o "$phab_run/phab.vcf.gz" --threads 2
run "$happy" "$base/sv" bash -euo pipefail -c '
    bcftools norm -m -any "$1/phab.vcf.gz" -Oz -o split.vcf.gz
    python3 "$2/bin/trio_utils.py" sv-split --input split.vcf.gz
    printf "%s\n" mother.vcf father.vcf child.vcf > list.txt
' _ "$phab_run" "$root"
run 'quay.io/biocontainers/survivor:1.0.7--h9a82719_1' "$base/sv" SURVIVOR merge list.txt 1000 1 1 0 0 50 survivor.vcf
# Keep Jasmine single-threaded, matching the production runtime contract.
run 'ghcr.io/sacgf/jasmine:sha-8d58486' "$base/sv" jasmine file_list=list.txt out_file=jasmine.vcf max_dist=1000 min_support=1 threads=1 --output_genotypes
run "$happy" "$base" bash -euo pipefail -c '
    root="$1"
    printf "mother\nfather\nchild\n" > names.txt
    bcftools reheader -s names.txt sm/native/*trio.vcf > sm/vbt.vcf
    bcftools reheader -s names.txt sv/jasmine.vcf > sv/jasmine.renamed.vcf
    for tool in bcftools rtgtools vbt survivor jasmine; do
        type=sm; input="sm/$tool.vcf.gz"; extra=()
        if [ "$tool" = vbt ]; then input=sm/vbt.vcf; extra=(--original "$PWD/sm/merged.vcf.gz"); fi
        if [ "$tool" = survivor ]; then type=sv; input=sv/survivor.vcf; fi
        if [ "$tool" = jasmine ]; then type=sv; input=sv/jasmine.renamed.vcf; fi
        dir="$PWD/$type/evaluated/$tool"
        mkdir -p "$dir"
        bcftools sort "$input" -T "$TMPDIR/sort-$tool" -Oz -o "$dir/native.sorted.vcf.gz"
        cd "$dir"
        python3 "$root/bin/trio_utils.py" evaluate --input native.sorted.vcf.gz --tool "$tool" --sex female "${extra[@]}"
        bcftools query -l trio.annotated.vcf.gz
        cd ../../..
    done
' _ "$root"
echo 'Image smoke paths completed. This autosomal smoke test is not native XY matrix or Nextflow acceptance.'
