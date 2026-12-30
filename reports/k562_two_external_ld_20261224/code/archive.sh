#!/bin/bash
set -euo pipefail
test ! -e receipts/jobs.psv
test "$(ls small/*qc.json|wc -l)" = 12
test -s small/13.results.json
test -s small/6.results.json
test -s small/6.size.json
test -s small/13.size.json
sacct -X -P --array -j "$(cat receipts/*.id|paste -sd, -)" -o JobID%30,JobName,Partition,State,ExitCode,Elapsed,Submit,Start,End,AllocCPUS,ReqMem,Timelimit,WorkDir%160,SubmitLine%500 >receipts/jobs.psv
date -Is >receipts/observed
sha256sum code/*.py code/*.sh code/*.md code/*.tsv >receipts/cluster_code.sha256
for c in 14 19; do
    cp work/ebi$c/download.sha256 receipts/chr$c.sha256
    grep -Ei '^(HTTP|Content-Length|Last-Modified|ETag|Content-Range)' work/ebi$c/body.headers >receipts/chr$c.headers
done
for file in log/extract.*.log log/official.*.log; do cp "$file" receipts/;done
/__vartfbridge__/shared/software/Miniconda3/bin/python -c 'import sys,scipy,numpy,pysam;print(sys.version, scipy.__version__,numpy.__version__,pysam.__version__)' >receipts/python.txt
sha256sum small/*.json receipts/* >summary.sha256
