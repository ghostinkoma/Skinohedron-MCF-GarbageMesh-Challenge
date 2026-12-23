#!/bin/bash
set -e
cd ~/gemma
. venv/bin/activate
hf download google/gemma-3-270m-it --local-dir hf/gemma-3-270m-it > dl.log 2>&1 || { tail -5 dl.log; exit 1; }
du -sh hf/gemma-3-270m-it
ls hf/gemma-3-270m-it
# host build of llama-quantize (x86) for quantizing
cd llama.cpp
if [ ! -x build-host/bin/llama-quantize ]; then
  cmake -S . -B build-host -G Ninja -DCMAKE_BUILD_TYPE=Release -DLLAMA_CURL=OFF -DLLAMA_BUILD_TESTS=OFF -DLLAMA_BUILD_SERVER=OFF > ../cmake-host.log 2>&1
  cmake --build build-host --target llama-quantize llama-completion llama-bench -j 4 > ../build-host.log 2>&1 || { tail -20 ../build-host.log; exit 1; }
fi
cd ..
mkdir -p gguf
python llama.cpp/convert_hf_to_gguf.py hf/gemma-3-270m-it --outtype f16 --outfile gguf/gemma-3-270m-it-f16.gguf > conv.log 2>&1 || { tail -20 conv.log; exit 1; }
for q in Q8_0 Q4_0; do
  llama.cpp/build-host/bin/llama-quantize gguf/gemma-3-270m-it-f16.gguf gguf/gemma-3-270m-it-$q.gguf $q > q_$q.log 2>&1 || { tail -10 q_$q.log; exit 1; }
done
ls -la gguf
