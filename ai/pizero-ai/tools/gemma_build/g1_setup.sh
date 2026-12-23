#!/bin/bash
set -e
export PATH="$HOME/.local/bin:$PATH"
cd ~/gemma
pip install --user -q virtualenv
rm -rf venv
virtualenv -q venv
. venv/bin/activate
pip install -q cmake ninja ziglang
[ -d llama.cpp ] || git clone -q --depth 1 https://github.com/ggml-org/llama.cpp
cmake --version | head -1
python -m ziglang version
cd llama.cpp && git log -1 --format='%h %cd'
