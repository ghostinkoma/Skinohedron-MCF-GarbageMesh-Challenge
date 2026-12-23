# Gemma 3 270M を Pi Zero 2 用に用意するスクリプト

WSL（Ubuntu 22.04、sudo なし）の `~/gemma/` で、番号順に実行する。

| スクリプト | 内容 |
|---|---|
| g1_setup.sh | virtualenv を作り、cmake・ninja・ziglang（pip）を入れ、llama.cpp を取得 |
| g2_build.sh | zig cc（`-target aarch64-linux-musl -mcpu=cortex_a53`）で Pi 用の llama-completion / llama-bench / llama-simple を静的リンク・strip してビルド（各約 10MB） |
| g3_convert.sh | google/gemma-3-270m-it を取得し、GGUF（f16）に変換、Q8_0・Q4_0 に量子化 |
| g4_test.sh | PC（x86）で 3 つの問いに答えさせて品質を確認 |
| g5_pack.sh | バイナリ・GGUF・pi_bench.sh・SHA256SUMS.txt を 1 か所にまとめる（出力先は書き換えて使う） |
| pi_bench.sh | Pi 上で uname・free・gpu_mem・llama-bench・最大常駐メモリを測る |

注意
- Gemma のダウンロードには Hugging Face で Gemma の利用規約への同意とログイン（`hf auth login`）が必要。トークンはスクリプトに書かない。
- モデルファイル（GGUF）とバイナリはリポジトリに入れない。
- 実測結果は [STATUS_2026-12-24.md](../../docs/STATUS_2026-12-24.md) を参照。
