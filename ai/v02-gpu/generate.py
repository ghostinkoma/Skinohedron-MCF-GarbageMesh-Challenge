"""Generate text from a train_core (v02) model.

Usage:
    python generate.py aozora300.bin "吾輩は猫である。" --len 400
    python generate.py aozora300.bin "春の夜" --temp 0.7 --topk 40 --seed 1
    python generate.py aozora300.bin --eval corpus_clean.txt     # mean loss/byte

D/K/S are read from "<model>.meta" (written by train_core).
"""
import argparse
import codecs
import sys
from pathlib import Path

import numpy as np

V = 256


class Model:
    def __init__(self, path):
        meta = {}
        for line in Path(str(path) + '.meta').read_text().splitlines():
            if '=' in line:
                k, v = line.split('=', 1)
                meta[k.strip()] = int(v)
        D, K, S = meta['D'], meta['K'], meta['S']
        raw = Path(path).read_bytes()
        n_f = V * D * 2 + V + S * D * 2 + D + D * K
        n_i = S * D + D * K
        if len(raw) != 4 * (n_f + n_i):
            sys.exit(f'{path}: size {len(raw)} does not match D={D} K={K} S={S}')
        f = np.frombuffer(raw, np.float32, n_f)
        i = np.frombuffer(raw, np.int32, n_i, offset=4 * n_f)
        o = 0

        def take(n, shape):
            nonlocal o
            a = f[o:o + n].reshape(shape); o += n
            return a
        self.E = take(V * D, (V, D)); self.W = take(V * D, (V, D)); self.bo = take(V, (V,))
        self.g = take(S * D, (S, D)); self.b = take(S * D, (S, D))
        self.gin = take(D, (D,)); self.sp = take(D * K, (D, K))
        self.perms = i[:S * D].reshape(S, D)
        self.sp_idx = i[S * D:].reshape(D, K)
        if not np.isfinite(f).all():
            sys.exit(f'{path}: parameters contain NaN/inf')
        self.D, self.K, self.S, self.step = D, K, S, meta.get('step', 0)
        self.inv_sqrt_k = np.float32(1.0 / np.sqrt(K))

    def init_state(self):
        return np.zeros(self.D, np.float32)

    def step_logits(self, h, tok):
        x = h + self.gin * self.E[tok]
        for s in range(self.S):
            m = 0.5 * x.reshape(-1, 4).sum(1)
            y = np.repeat(m, 4) - x
            x = np.tanh(self.g[s] * y[self.perms[s]] + self.b[s])
        s2 = np.tanh((self.sp * x[self.sp_idx]).sum(1) * self.inv_sqrt_k)
        h = x + np.float32(0.5) * s2
        return h, self.W @ h + self.bo


# Byte-level models can glue bytes of different characters together; restrict
# each sampled byte to what keeps the output valid UTF-8 (no lone continuation
# bytes, no truncated characters, no overlong/invalid lead bytes).
_ALL = np.arange(V)
_START = ((_ALL < 0x80) | ((_ALL >= 0xC2) & (_ALL <= 0xF4))) & (_ALL != 0)
_CONT = (_ALL >= 0x80) & (_ALL <= 0xBF)


def utf8_need(lead):
    return 1 if lead < 0xE0 else 2 if lead < 0xF0 else 3


def _range(lo, hi):
    return (_ALL >= lo) & (_ALL <= hi)


# first continuation byte is narrower for these leads (RFC 3629)
_FIRST = {0xE0: _range(0xA0, 0xBF), 0xED: _range(0x80, 0x9F),
          0xF0: _range(0x90, 0xBF), 0xF4: _range(0x80, 0x8F)}


class Vocab:
    """Byte-prefix masks for characters that occur >= min_count times in a file,
    so sampling can only produce characters the corpus actually uses."""
    def __init__(self, path, min_count):
        from collections import Counter
        cnt = Counter(Path(path).read_text(encoding='utf-8', errors='ignore'))
        self.masks = {}
        n = 0
        for ch, c in cnt.items():
            if c < min_count or ch == '\ufffd':
                continue
            b = ch.encode('utf-8')
            for k in range(len(b)):
                m = self.masks.setdefault(b[:k], np.zeros(V, bool))
                m[b[k]] = True
            n += 1
        self.size = n

    def allowed(self, prefix):
        return self.masks.get(prefix)


def sample(logits, temp, topk, rng, allowed=None):
    z = logits.astype(np.float64)
    if allowed is not None:
        z = np.where(allowed, z, -np.inf)
    if temp <= 0:
        return int(np.argmax(z))
    z = z / temp
    if topk and topk < V:
        cut = np.partition(z, -topk)[-topk]
        z = np.where(z >= cut, z, -np.inf)
    z -= z.max()
    p = np.exp(z); p /= p.sum()
    return int(rng.choice(V, p=p))


def generate(mo, prompt, n, temp, topk, seed, raw=False, vocab=None):
    rng = np.random.default_rng(seed)
    dec = codecs.getincrementaldecoder('utf-8')('replace')
    h = mo.init_state()
    data = prompt.encode('utf-8') or b'\n'
    for tok in data[:-1]:
        h, _ = mo.step_logits(h, tok)
    tok = data[-1]
    sys.stdout.write(prompt); sys.stdout.flush()
    pending, first, cur = 0, _CONT, b''  # continuation bytes still owed
    i = 0
    while i < n or pending:           # finish the last character
        h, logits = mo.step_logits(h, tok)
        if vocab is not None:
            allowed = vocab.allowed(cur)
        else:
            allowed = None if raw else (first if pending else _START)
        tok = sample(logits, temp, topk, rng, allowed)
        if pending:
            pending -= 1
            first = _CONT
        elif tok >= 0x80:
            pending = utf8_need(tok)
            first = _FIRST.get(tok, _CONT)
        cur = cur + bytes([tok]) if pending else b''
        sys.stdout.write(dec.decode(bytes([tok]))); sys.stdout.flush()
        i += 1
    sys.stdout.write(dec.decode(b'', final=True) + '\n')


def evaluate(mo, path, nbytes, T):
    data = Path(path).read_bytes()[:nbytes]
    total, count = 0.0, 0
    for st in range(0, len(data) - T - 1, T):
        h = mo.init_state()
        for t in range(T):
            h, lg = mo.step_logits(h, data[st + t])
            lg = lg.astype(np.float64)
            mx = lg.max()
            total += np.log(np.exp(lg - mx).sum()) + mx - lg[data[st + t + 1]]
            count += 1
    print(f'mean loss {total / count:.4f} nats/byte over {count} bytes (T={T})')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('model')
    ap.add_argument('prompt', nargs='?', default='')
    ap.add_argument('--len', type=int, default=300, help='bytes to generate (Japanese: 3 bytes/char)')
    ap.add_argument('--temp', type=float, default=0.8)
    ap.add_argument('--topk', type=int, default=40)
    ap.add_argument('--seed', type=int, default=None)
    ap.add_argument('--raw', action='store_true', help='no UTF-8 constraint when sampling')
    ap.add_argument('--vocab', metavar='FILE', help='only emit characters seen in FILE')
    ap.add_argument('--min-count', type=int, default=2, help='with --vocab: minimum occurrences')
    ap.add_argument('--eval', metavar='FILE')
    ap.add_argument('--eval-bytes', type=int, default=20000)
    ap.add_argument('--T', type=int, default=64)
    a = ap.parse_args()
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(encoding='utf-8')
    mo = Model(a.model)
    if a.eval:
        evaluate(mo, a.eval, a.eval_bytes, a.T)
    else:
        vocab = None
        if a.vocab:
            vocab = Vocab(a.vocab, a.min_count)
            print(f'[vocab: {vocab.size} characters with >= {a.min_count} occurrences]', file=sys.stderr)
        generate(mo, a.prompt, a.len, a.temp, a.topk, a.seed, a.raw, vocab)


if __name__ == '__main__':
    main()
