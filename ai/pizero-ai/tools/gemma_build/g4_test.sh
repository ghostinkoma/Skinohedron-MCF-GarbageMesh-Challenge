#!/bin/bash
cd ~/gemma
for m in Q8_0 Q4_0; do
for q in 今日は疲れました 最近眠れなくて困っています 日本の首都はどこですか？; do
  echo "=== $m | $q"
  llama.cpp/build-host/bin/llama-completion -m gguf/gemma-3-270m-it-$m.gguf -e -p "<start_of_turn>user\n$q<end_of_turn>\n<start_of_turn>model\n" -n 60 -t 4 -no-cnv --temp 0.7 --repeat-penalty 1.2 --seed 1 2>/dev/null | tail -n +4
done
done
