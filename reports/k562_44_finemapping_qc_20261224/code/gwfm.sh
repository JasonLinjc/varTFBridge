#!/bin/bash
set -euo pipefail
export LC_ALL=C
t=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" code/traits.txt)
prefix=/__vartfbridge__/work/erythroid14_regenie_gwfm_hg38_20260915/traits/$t/results/${t}_hg38
out=small/gwfm.$t
test ! -e "$out.tsv"
gzip -cd "$prefix.forward.snpRes.gz" | awk -v t="$t" 'BEGIN{FS=OFS="\t"} NR==FNR {split($2,a,"clump");if(a[1]==t){split($6,k,":");want[k[1]":"k[2]]=1};next} FNR==1 || ($3":"$4) in want {print}' code/panel.tsv - >"$out.tsv"
cp "$prefix.parRes" "$out.par"
if test -e "$prefix.skepticalSNPs"; then
 awk 'NR==FNR {w[$2]=1; next} $2 in w{print $2}' "$out.tsv" "$prefix.skepticalSNPs" >"$out.skeptical"
fi
stat -c '%n %s %Y' "$prefix.forward.snpRes.gz"
wc -l "$out.tsv"
