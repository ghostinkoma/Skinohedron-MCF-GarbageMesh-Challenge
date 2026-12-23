# Gemma 3 270M を Pi Zero 2 に載せる検証（2026-12-23 起案）

## 目的
Pi Zero 2（512MB）で Gemma 3 270M が「載るか・何トークン/秒か・メモリはいくつか」を実測する。
語彙削減と追加学習（LoRA）は、この実測を見てから決める。

## 前提と注意
- Gemma は Google の利用規約（Gemma Terms of Use）への同意が必要。同意とダウンロードはユーザーが行う。
- モデルファイルは GitHub に入れない。数値は実測のみ、推測は「推測」と書く。
- 公開報告: Pi 4/5（8GB）で 270M/1B が動作。Pi Zero 2 で Gemma の実例は見つからず（SmolLM2 の例はあり、スワップ 2GB 以上・Pi 上のビルド約 24 時間）。
  → ビルドは PC（WSL）でクロスコンパイルし、Pi 上ではビルドしない。

## 手順
1. （ユーザー）Hugging Face で google/gemma-3-270m-it の利用規約に同意。
2. （Claude, PC）llama.cpp を取得し、WSL で aarch64（Pi が 64bit OS の場合）向けにクロスコンパイル（llama-cli, llama-bench）。
3. （Claude, PC か Colab）Gemma 3 270M を GGUF に変換し Q8_0 と Q4_0 に量子化。ファイルサイズを記録。
4. （Muse, Pi）バイナリと GGUF を ~/gemma-check/ に置き、
   - `free -m`（UI・SQLite を動かした状態）、`vcgencmd get_mem gpu`、`uname -m`
   - `./llama-bench -m gemma-3-270m-it-Q4_0.gguf -t 4 -p 32 -n 32`（Q8_0 も）
   - `/usr/bin/time -v ./llama-cli -m ... -p "こんにちは" -n 64 -t 4` の最大常駐メモリ（Maximum resident set size）
   を記録して HANDOFF に書く。
5. 実測を見て判断: 速度が足りなければ語彙削減（日本語＋英数字 約3万語、推測で全体約1億パラメータ）へ。足りれば LoRA で日本語対話の追加学習へ。

## 判定の目安（推測）
- 生成 2 トークン/秒以上、最大常駐メモリ 300MB 以下なら実用検討に進む。
