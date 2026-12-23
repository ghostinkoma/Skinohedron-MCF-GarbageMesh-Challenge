#!/bin/bash
# Pi Zero 2 で実行: bash pi_bench.sh > pi_bench_result.txt 2>&1
cd "$(dirname "$0")"
chmod +x llama-bench llama-completion
echo "== uname"; uname -a
echo "== free -m"; free -m
echo "== gpu mem"; vcgencmd get_mem gpu 2>/dev/null || echo n/a
for m in Q4_0 Q8_0; do
  echo "== bench $m"
  ./llama-bench -m gemma-3-270m-it-$m.gguf -t 4 -p 16 -n 16 -r 1
  echo "== gen $m"
  /usr/bin/time -v ./llama-completion -m gemma-3-270m-it-$m.gguf -e -p "<start_of_turn>user\n今日は疲れました<end_of_turn>\n<start_of_turn>model\n" -n 32 -t 4 -no-cnv --temp 0.7 --repeat-penalty 1.2 --seed 1 2>&1 | grep -E "eval time|Maximum resident|^[^ ].*" | tail -8
done
