#!/usr/bin/env bash
# Run inside the pipeline image with an empty validation directory as argument.
set -euo pipefail
cd "${1:?empty validation directory required}"
[[ -z $(ls -A) ]]
mkdir native
awk 'BEGIN{print ">chr1";for(i=0;i<100;i++)print "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";print ">chr2\nAAAAAAAAAA"}' > ref.fa
samtools faidx ref.fa
for role in mother father child; do
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4000>\n##contig=<ID=chr2,length=10>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$role"
    for pos in 100 200 300 500 700 900; do
      gt=0/1
      case "$role:$pos" in mother:500) continue;; father:700) gt=./.;; child:700) gt=1/1;; mother:700|mother:900) gt=0/0;; esac
      printf 'chr1\t%s\t.\tA\tC\t60\tPASS\t.\tGT\t%s\n' "$pos" "$gt"
    done
    if [[ $role == child ]]; then printf 'chr2\t5\t.\tA\tC\t60\tPASS\t.\tGT\t0/1\n'; fi
  } | bgzip > "$role.vcf.gz"
  tabix -p vcf "$role.vcf.gz"
done
vbt mendelian -mother mother.vcf.gz -father father.vcf.gz -child child.vcf.gz -ref ref.fa -outDir native -filter none -no-call explicit -thread-count 1
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/MD[\t%GT]\n' native/*vcf > native.tsv
awk -F '\t' '$1!="chr1" || $3!="A" || $4!="C" || $5=="." {exit 1} {seen[$2]++} END{n=split("100 200 300 500 700 900",p," ");for(i=1;i<=n;i++)if(seen[p[i]]!=1)exit 1; if(NR!=6)exit 1}' native.tsv
# Independently known annotations; these are not inferred from native MD.
bcftools merge mother.vcf.gz father.vcf.gz child.vcf.gz -Ov > merged.vcf
awk 'BEGIN{FS=OFS="\t"} /^#CHROM/{print "##INFO=<ID=TRIO_MISSING_PROOF,Number=1,Type=String,Description=\"Test evidence\">"} !/^#/{if($2==500)$8="TRIO_MISSING_PROOF=mother:no_record";if($2==700)$8="TRIO_MISSING_PROOF=father:no_call"} {print}' merged.vcf > merged.proven.vcf
awk 'BEGIN{FS=OFS="\t"} /^#CHROM/{$10="mother";$11="father";$12="child"}{print}' native/*vcf > query.vcf
awk -F '\t' '/^#/ || $2!=300{print} !/^#/ && $2==200{print}' merged.proven.vcf > sorted.vcf
awk -F '\t' '/^#/ {print;next} {row[++n]=$0} END{for(i=n;i;i--)print row[i]}' sorted.vcf > reversed.vcf
if [[ -n ${VBT_LOOKUP_CHECK:-} ]]; then
  "$VBT_LOOKUP_CHECK" sorted.vcf query.vcf sorted.db 0
  "$VBT_LOOKUP_CHECK" reversed.vcf query.vcf reversed.db 1
fi
