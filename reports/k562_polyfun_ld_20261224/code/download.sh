#!/bin/bash
# parallel range download, then zip CRC check
cd "$(dirname "$0")/../source"
U=https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD
C=33554432
for b in chr14_73000001_76000001 chr19_1_3000001; do
  curl -sSf --retry 5 -o $b.gz $U/$b.gz
  curl -sSfI --retry 5 $U/$b.npz | tr -d '\r' > $b.headers
  n=$(awk 'tolower($1)=="content-length:"{print $2}' $b.headers)
  for ((o=0;o<n;o+=C)); do e=$((o+C-1)); ((e>=n)) && e=$((n-1)); echo $b $o $e; done
done > jobs
xargs -P 12 -L 1 bash -c 'f=chunks/$0.$(printf %012d $1); for t in 1 2 3 4 5 6 7 8; do curl -sSf -m 300 -r $1-$2 '$U'/$0.npz -o $f; [ "$(stat -c %s $f 2>/dev/null)" = $(($2-$1+1)) ] && exit 0; sleep 2; done; echo FAIL $0 $1; exit 1' < jobs || exit 1
for b in chr14_73000001_76000001 chr19_1_3000001; do cat chunks/$b.* > $b.npz; unzip -tq $b.npz || exit 1; done
sha256sum *.gz *.npz > sha256; echo DONE
