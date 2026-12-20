# Real-corpus test (2026-12-20)

Question: can the scatter-connect LM learn from a real corpus, not
just templates?

## Setup

- Corpus: Aozora Bunko public-domain texts, fetched and cleaned by
  `fetch_corpus.py` (ruby and markup stripped).
  - Train (867 KB): 『吾輩は猫である』first 85%, 『羅生門』, 『走れメロス』
  - Test (259 KB): 『吾輩は猫である』last 15% + 『銀河鉄道の夜』
    (a work never seen in training)
- Scatter model: same as v01basecal (D=192, 6 steps, 101,056 params),
  4000 steps, batch 32, BPTT 64 bytes, Adam lr 3e-3 (`train_real.py`).
- LSTM baseline: byte embedding 32 + hidden 96, 82k params, same
  steps/batch/BPTT/lr (`train_lstm.py`).
- n-gram baselines with add-0.01 smoothing (`ngram_eval.py`).
- Test loss evaluated on the first 60,000 test bytes, state carried
  sequentially (`eval_test.py`).

## Results (test loss, nats/byte; lower is better)

| model | params | test loss |
|---|---|---|
| scatter-connect | 101k | **1.350** |
| LSTM | 82k | 1.388 |
| 5-gram | - | 1.496 |
| 3-gram | - | 1.659 |
| 7-gram | - | 1.937 |

Train loss at step 4000: scatter 1.42, LSTM 1.47.
Scatter loss fell 5.51 -> ~1.35 and beat both the same-scale LSTM
and n-grams on held-out real text, including an unseen work.

Sample (temperature 0.8):

```
吾輩は猫である。一日はさも人したものを行かって均りますそうような
事はないか以上はこれですか。―…
メロスは激怒した。今日は君のような事ではないようったが」
「そんな男になって烏は水木先生は真似を驚
```

Japanese-like surface (particles, punctuation, dialogue brackets)
but no coherent meaning yet at this scale.

## Caveats

- One seed, one corpus split, byte-level; LSTM has fewer params
  (82k vs 101k) and neither model was hyperparameter-tuned.
- 4000 steps x 32 x 64 = 8.2M byte-tokens seen (~9 epochs).
- Next: scaling (D, steps), more seeds, GRU/tiny-Transformer
  baselines, longer training, standard corpus (WikiText/enwik8).

## Scaling + seeds (2026-12-20, rerun after runtime restart)

| model | params | test loss |
|---|---|---|
| D=192 S=6 seed3 | 101k | 1.350 |
| D=192 S=6 seed1 | 101k | 1.348 |
| D=192 S=6 seed2 | 101k | 1.352 |
| D=384 S=8 seed0 | 203k | **1.306** |

D=192 across 3 seeds: 1.350 ± 0.002 (very stable).
Doubling D (101k -> 203k params) improves test loss by 0.044.
