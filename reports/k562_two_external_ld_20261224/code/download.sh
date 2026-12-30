#!/bin/bash
set -euo pipefail
url=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
for chr in 14 19; do
(
name=1kGP_high_coverage_Illumina.chr$chr.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
if [ "$chr" = 14 ]; then lo=577954520; hi=617121976; else lo=2180981; hi=37269162; fi
mkdir work/ebi$chr
cd work/ebi$chr
curl -fsSL --retry 3 --max-time 100 "$url$name.tbi" -o index.tbi
cmp index.tbi /__vartfbridge__/shared/1000G/$name.tbi
curl -fsSL --retry 3 --max-time 100 --range 0-262143 "$url$name" -D head.headers -o head.bin
test "$(wc -c <head.bin)" -eq 262144
curl -fsSL --retry 3 --max-time 360 --range "$lo-$((hi-1))" "$url$name" -D body.headers -o body.bin
test "$(wc -c <body.bin)" -eq "$((hi-lo))"
grep -iq "^content-range: bytes $lo-$((hi-1))/" body.headers
printf '%s\n' "$url$name" >url
sha256sum head.bin body.bin index.tbi >download.sha256
date -Is >downloaded
) >log/download.$chr 2>&1 &
if [ "$chr" = 14 ];then first=$!;else second=$!;fi
done
wait "$first"
wait "$second"
