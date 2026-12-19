# ai/v01basecal — Scatter-connect language model, base calibration v0.1

A byte-level language model whose recurrent layer is the S-parameter
scatter-connect update from `theory/01` / `theory/01b`, implemented and
measured on a Raspberry Pi Zero 2 (416 MiB RAM, 4x Cortex-A53).

## Architecture

- State dimension D=192, byte vocabulary 256, 6 scatter-connect steps
  per byte.
- Scatter: per 4-port cell, `S_wave = 2P0 - I`, i.e.
  `y_i = 0.5 * sum(group) - x_i` (rank-1 structure, O(4) per cell).
- Connect: fixed butterfly permutation (stride pattern) so information
  propagates across the whole state in log steps.
- `tanh` nonlinearity, learned per-step gains/biases, learned byte
  embedding and output head. 101,056 parameters total; the scatter
  core itself is only ~2.3k learned values, the rest is embedding/head.
- Model file `model.bin`: 400 KB (float32).

## Training

- Corpus: 540 KB synthetic Japanese template sentences (`corpus.py`,
  `corpus.txt`), generated for this calibration only.
- `train.py`: numpy manual backprop (no torch), Adam, batch 32,
  truncated BPTT 48 bytes, 2500 steps. Loss 5.51 -> 0.23.
- `train.c`: the same training in C, runs **on the Pi itself**
  (manual BPTT + Adam). Teaching one sentence (400 steps) takes
  ~11 s single-core; the model then reproduces it.
- `scatter_server.py` + `scatter-lm.service`: HTTP backend for
  generate / on-device train / reset, used by the Pi chat UI panel.

## Measured on Raspberry Pi Zero 2 (single core)

| | scatter-connect | Gemma 3 270M (emb Q5_0) |
|---|---|---|
| model size | 400 KB | 170 MB |
| generation | ~1163 JP chars/s | ~10 tok/s (~10-20 chars/s) |
| on-device training | 34 steps/s | not feasible |
| state memory | 192 floats, O(1) | KV cache grows with context |

Held-out loss on the template corpus: scatter 0.150,
7-gram 0.196, 5-gram 0.234, 3-gram 0.421.

Sample generation:

```
日本の首都はどこですか？
波はエネルギーを運びます。
妖怪は静かな海を覚えました。
```

## Honest limits

- Quality is not comparable to Gemma: this model reproduces patterns
  from its template corpus and has no general knowledge.
- Components are known (unitary/orthogonal RNNs, Monarch/butterfly
  structured matrices, Wave-RNN). The combination — TLM
  scatter-connect as the recurrent layer of a language model with
  on-device training at this scale — is the part without a known
  precedent in our search.
- Not yet done: real-corpus perplexity, same-parameter LSTM/GRU/
  tiny-Transformer baselines, scaling curves, ablations. Those are
  required before any publication claim.

## Also measured in the same session (Gemma on Pi)

Gemma 3 270M Q4_0 GGUF is 231 MB, of which the token embedding
(262k vocab x 640, tied output head) is Q8_0 = 170 MB. Requantizing
the embedding only: Q4_0 -> 150 MB total, ~11.9 tok/s but rambling;
Q5_0 -> 170 MB total, ~10.5 tok/s, clean answers (deployed).
Warm prompt processing 32-76 tok/s (was 1.7-3.3 under swap thrash).
