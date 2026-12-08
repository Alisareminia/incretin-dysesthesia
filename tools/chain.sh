#!/bin/zsh
# push Kaggle kernels in order with retries and wait for each (tolerates Kaggle SSL hiccups).
# usage: chain.sh k1 k2,k3 k4   (comma = push together, then wait for all)
export KAGGLE_API_TOKEN=$(cat ~/.kaggle/access_token); K=kaggle
cd "$(dirname "$0")/../kaggle"
push(){ for i in 1 2 3 4 5 6; do o=$(cd $1 && $K kernels push -p . 2>&1 | grep -iv warn | tail -1); echo "$1: $o"; echo "$o" | grep -q success && return 0; sleep 10; done; return 1; }
wait_k(){ sleep 30; for i in $(seq 1 240); do s=$($K kernels status alisaremi/$1 2>/dev/null | grep -oE 'COMPLETE|ERROR|CANCEL'); [ -n "$s" ] && { echo "$1 $s"; return 0; }; sleep 15; done; echo "$1 TIMEOUT"; }
for stage in "$@"; do
  ks=(${(s:,:)stage}); for k in $ks; do push $k || { echo "push failed $k"; exit 1; }; done
  for k in $ks; do wait_k $k; done
done
