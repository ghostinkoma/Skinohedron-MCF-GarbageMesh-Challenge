"""Scatter-connect byte LM — PC training version.

Trains on train.txt produced by fetch_corpus.py.
Saves checkpoints and a final model-scatter.npz for deployment to Pi Zero 2.

Env vars (all optional):
    D      hidden dimension  (default 192 = Pi-compatible; use 256 for more capacity)
    S      scatter+connect layers  (default 6)
    B      batch size  (default 64)
    T      sequence length  (default 128)
    LR     learning rate  (default 2e-3)
    STEPS  total training steps  (default 80000)
    SEED   RNG seed  (default 3)
    CKPT   checkpoint every N steps  (default 5000)

Usage:
    python train_scatter.py
    D=256 STEPS=200000 python train_scatter.py   (Linux/Mac)
    set D=256 && python train_scatter.py          (Windows cmd)
"""

import numpy as np
import time
import os
import sys
from pathlib import Path

HERE = Path(__file__).parent

D     = int(os.environ.get('D',     192))
S     = int(os.environ.get('S',     6))
B     = int(os.environ.get('B',     64))
T     = int(os.environ.get('T',     128))
LR    = float(os.environ.get('LR',  '2e-3'))
STEPS = int(os.environ.get('STEPS', 80_000))
SEED  = int(os.environ.get('SEED',  3))
CKPT  = int(os.environ.get('CKPT',  5_000))
V     = 256   # byte vocabulary

rng = np.random.default_rng(SEED)
print(f'D={D} S={S} B={B} T={T} LR={LR} STEPS={STEPS}')

# ── corpus ────────────────────────────────────────────────────────────────────
train_path = HERE / 'train.txt'
test_path  = HERE / 'test.txt'
if not train_path.exists():
    sys.exit('train.txt not found — run fetch_corpus.py first.')
data      = np.frombuffer(train_path.read_bytes(), dtype=np.uint8).astype(np.int64)
test_data = (np.frombuffer(test_path.read_bytes(), dtype=np.uint8).astype(np.int64)
             if test_path.exists() else None)
print(f'train: {len(data):,} bytes', end='')
if test_data is not None:
    print(f',  test: {len(test_data):,} bytes')
else:
    print()

# ── butterfly permutations ────────────────────────────────────────────────────
perms = []
for s_idx in range(S):
    stride = 1 << (s_idx % 7)
    p = np.array([(i + stride) % D if (i // stride) % 2 == 0 else (i - stride) % D
                  for i in range(D)])
    p = (p + s_idx * 37) % D
    perms.append(p)
inv_perms = [np.argsort(p) for p in perms]

# ── resume from checkpoint ────────────────────────────────────────────────────
ckpt_dir = HERE / 'checkpoints'
ckpt_dir.mkdir(exist_ok=True)

start_step = 0
params     = None
existing   = sorted(ckpt_dir.glob('step_*.npz'))
if existing:
    latest = existing[-1]
    print(f'Resuming from {latest.name}')
    loaded     = np.load(latest)
    params     = {k: loaded[k] for k in loaded.files if not k.startswith('meta_')}
    start_step = int(loaded.get('meta_step', np.array([0]))[0])

if params is None:
    params = {
        'E':  rng.normal(0, 0.08, (V, D)).astype(np.float32),
        'W':  rng.normal(0, 0.08, (V, D)).astype(np.float32),
        'bo': np.zeros(V,         np.float32),
        'g':  np.ones((S, D),     np.float32),
        'b':  np.zeros((S, D),    np.float32),
        'gin': np.ones(D,         np.float32),
    }

n_params = sum(v.size for v in params.values())
n_mb     = sum(v.nbytes for v in params.values()) / 1e6
print(f'params: {n_params:,} ({n_mb:.2f} MB)')

m_adam = {k: np.zeros_like(v) for k, v in params.items()}
v_adam = {k: np.zeros_like(v) for k, v in params.items()}

# ── model ops ─────────────────────────────────────────────────────────────────
def scatter(x):
    # S_wave = 2P0 - I: each group of 4 → y_i = 0.5*sum - x_i
    g = x.reshape(x.shape[:-1] + (D // 4, 4))
    y = 0.5 * g.sum(axis=-1, keepdims=True) - g
    return y.reshape(x.shape)


def forward(xs):
    B_, T_ = xs.shape
    h      = np.zeros((B_, D), np.float32)
    cache  = []
    logits = np.empty((B_, T_, V), np.float32)
    for t in range(T_):
        u = h + params['E'][xs[:, t]] * params['gin']
        sc = []
        for s in range(S):
            v  = scatter(u)[:, perms[s]] * params['g'][s] + params['b'][s]
            u2 = np.tanh(v)
            sc.append((u, v, u2))
            u  = u2
        cache.append((h, sc, u))
        h = u
        logits[:, t] = h @ params['W'].T + params['bo']
    return logits, cache


def backward(xs, ys, logits, cache):
    B_, T_ = xs.shape
    grads  = {k: np.zeros_like(v) for k, v in params.items()}
    z      = logits - logits.max(axis=-1, keepdims=True)
    p      = np.exp(z); p /= p.sum(axis=-1, keepdims=True)
    loss   = -np.log(p[np.arange(B_)[:, None], np.arange(T_)[None, :], ys] + 1e-9).mean()
    p[np.arange(B_)[:, None], np.arange(T_)[None, :], ys] -= 1
    dlogits    = (p / (B_ * T_)).astype(np.float32)
    dh_next    = np.zeros((B_, D), np.float32)
    for t in reversed(range(T_)):
        h_prev, sc, h = cache[t]
        grads['W']  += dlogits[:, t].T @ h
        grads['bo'] += dlogits[:, t].sum(axis=0)
        du = dlogits[:, t] @ params['W'] + dh_next
        for s in reversed(range(S)):
            u_in, v, u2 = sc[s]
            dv = du * (1 - u2 ** 2)
            grads['g'][s] += (dv * scatter(u_in)[:, perms[s]]).sum(axis=0)
            grads['b'][s] += dv.sum(axis=0)
            dsc = dv * params['g'][s]
            du  = scatter(dsc[:, inv_perms[s]])
        np.add.at(grads['E'],  xs[:, t], du * params['gin'])
        grads['gin'] += (du * params['E'][xs[:, t]]).sum(axis=0)
        dh_next = du
    return loss, grads


def eval_loss(n_batches: int = 20) -> float | None:
    if test_data is None or len(test_data) < T + 1:
        return None
    total = 0.0
    for _ in range(n_batches):
        starts = rng.integers(0, len(test_data) - T - 1, B)
        xs     = np.stack([test_data[s:s + T]     for s in starts])
        ys     = np.stack([test_data[s + 1:s+T+1] for s in starts])
        logits, _ = forward(xs)
        z = logits - logits.max(axis=-1, keepdims=True)
        pr = np.exp(z); pr /= pr.sum(axis=-1, keepdims=True)
        total += -np.log(pr[np.arange(B)[:, None], np.arange(T)[None, :], ys] + 1e-9).mean()
    return total / n_batches


def sample(prompt_bytes: bytes, n: int = 200, temp: float = 0.8) -> bytes:
    h   = np.zeros(D, np.float32)
    out = bytearray(prompt_bytes)
    for byte in prompt_bytes:
        u = h + params['E'][byte] * params['gin']
        for s in range(S):
            u = np.tanh(scatter(u[None])[0][perms[s]] * params['g'][s] + params['b'][s])
        h = u
    for _ in range(n):
        logits = params['W'] @ h + params['bo']
        pr = np.exp((logits - logits.max()) / max(temp, 0.01)); pr /= pr.sum()
        byte = int(rng.choice(V, p=pr))
        out.append(byte)
        u = h + params['E'][byte] * params['gin']
        for s in range(S):
            u = np.tanh(scatter(u[None])[0][perms[s]] * params['g'][s] + params['b'][s])
        h = u
    return bytes(out)


# ── training loop ─────────────────────────────────────────────────────────────
t0        = time.time()
best_val  = float('inf')
print(f'Training from step {start_step + 1} to {STEPS} ...')
for step in range(start_step + 1, STEPS + 1):
    starts = rng.integers(0, len(data) - T - 1, B)
    xs     = np.stack([data[s:s + T]     for s in starts])
    ys     = np.stack([data[s + 1:s+T+1] for s in starts])
    logits, cache = forward(xs)
    loss, grads   = backward(xs, ys, logits, cache)

    # global norm gradient clipping
    norm = np.sqrt(sum((g ** 2).sum() for g in grads.values()))
    if norm > 5.0:
        for k in grads:
            grads[k] *= 5.0 / norm

    # Adam with bias correction
    for k in params:
        m_adam[k] = 0.9  * m_adam[k] + 0.1  * grads[k]
        v_adam[k] = 0.999 * v_adam[k] + 0.001 * grads[k] ** 2
        mh = m_adam[k] / (1 - 0.9  ** step)
        vh = v_adam[k] / (1 - 0.999 ** step)
        params[k] -= LR * mh / (np.sqrt(vh) + 1e-8)

    if step % 500 == 0 or step == start_step + 1:
        elapsed = time.time() - t0
        sps     = (step - start_step) / elapsed
        val     = eval_loss()
        vs      = f'  val={val:.4f}' if val is not None else ''
        print(f'step {step:6d}  loss={loss:.4f}{vs}  {sps:.0f} steps/s  {elapsed:.0f}s', flush=True)

    if step % CKPT == 0:
        ckpt_path = ckpt_dir / f'step_{step:07d}.npz'
        np.savez(ckpt_path, **params,
                 meta_step=np.array([step]),
                 perms=np.stack(perms))
        val = eval_loss()
        if val is not None and val < best_val:
            best_val = val
            np.savez(HERE / 'model-best.npz', **params, perms=np.stack(perms))
            print(f'  checkpoint {ckpt_path.name}  ★ new best val={val:.4f}')
        else:
            print(f'  checkpoint {ckpt_path.name}')

# ── save final model ──────────────────────────────────────────────────────────
out = HERE / 'model-scatter.npz'
np.savez(out, **params, perms=np.stack(perms))
elapsed = time.time() - t0
print(f'\nSaved {out}')
print(f'params: {n_params:,} ({n_mb:.2f} MB)  elapsed: {elapsed:.0f}s')

print('\n--- generation samples ---')
for prompt in ('吾輩は猫である', 'メロスは激怒した', '春は'):
    result = sample(prompt.encode('utf-8'), n=150, temp=0.8)
    print(f'[{prompt}]  {result.decode("utf-8", "replace")}\n')

print('Transfer model-scatter.npz to the Pi:')
print('  scp model-scatter.npz pi@192.168.1.108:/home/pi/scatter-lm/')
