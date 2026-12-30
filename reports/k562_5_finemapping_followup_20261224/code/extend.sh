#!/bin/bash
set -euo pipefail
test ! -e receipts/final_jobs.psv
test -e receipts/RBC_purity.json
sha256sum -c summary.sha256 >/dev/null
sacct -X -P --array -j "$(cat receipts/*.id |paste -sd, -)" -o JobID%30,JobName,Partition,State,ExitCode,Elapsed,Submit,Start,End,AllocCPUS,ReqMem,Timelimit,WorkDir%160,SubmitLine%500 >receipts/final_jobs.psv
date -Is >receipts/final_observed
sha256sum code/*.R code/*.py code/*.sh code/*.tsv code/*.md >receipts/final_code.sha256
sha256sum work/9.su/fit.rds work/9.su_component* >receipts/RBC_fit.sha256
sha256sum small/*.json receipts/* summary.sha256 >complete.sha256
