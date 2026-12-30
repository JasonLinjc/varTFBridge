#!/bin/bash
set -euo pipefail
test ! -f receipts/accounting.psv
test "$(find small -name '*.json'|wc -l)" -eq 29
sacct -X -P --array -j "$(cat receipts/*.id |paste -sd, -)" -o JobID%30,JobName,Partition,State,ExitCode,Elapsed,Submit,Start,End,AllocCPUS,ReqMem,Timelimit,WorkDir%160,SubmitLine%500 >receipts/accounting.psv
date -Is >receipts/observed
sha256sum code/*py code/*.sh code/*.tsv code/*.md >receipts/cluster_code.sha256
/__vartfbridge__/shared/software/Miniconda3/bin/python -c 'import sys, scipy, numpy; print(sys.version,scipy.__version__,numpy.__version__)' >receipts/python.txt
for task in 9 13; do
    cp "log/susie.$(cat receipts/susie.id).$task.log" "receipts/susie.$task.log"
done
sha256sum small/*.json receipts/* >summary.sha256
