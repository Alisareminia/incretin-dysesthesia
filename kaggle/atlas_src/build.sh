#!/bin/bash
# Assemble each atl-0x kernel: common block (with the frozen null list inlined) + kernel body.
cd "$(dirname "$0")"
NULLTXT=$(cat atlas_null_genes.txt)
for body in body_*.py; do k=${body#body_}; k=${k%.py}; mkdir -p ../$k
  python3 - "$k" "$body" <<'PY'
import sys; k,body=sys.argv[1],sys.argv[2]
c=open("common.py").read().replace("__NULL__",open("atlas_null_genes.txt").read())
open(f"../{k}/{k}.py","w").write(c+"\n"+open(body).read())
open(f"../{k}/kernel-metadata.json","w").write('{"id":"alisaremi/%s","title":"%s","code_file":"%s.py","language":"python","kernel_type":"script","is_private":true,"enable_gpu":false,"enable_tpu":false,"enable_internet":true,"dataset_sources":[],"competition_sources":[],"kernel_sources":[],"model_sources":[]}'%(k,k,k))
PY
done; ls ../ | grep atl-
