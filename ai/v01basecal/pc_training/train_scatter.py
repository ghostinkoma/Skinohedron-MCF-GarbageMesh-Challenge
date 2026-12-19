#!/usr/bin/env python3
"""Scatter-connect byte LM: TLM-style scatter (S_wave per 4-port cell)
+ connect (fixed permutation) layers, recurrent over bytes.
Manual backprop in numpy; no torch needed."""
import numpy as np, time, json, os
import os as _os
rng = np.random.default_rng(int(_os.environ.get('SEED','3')))
D, S, V = int(_os.environ.get('D','192')), int(_os.environ.get('S','6')), 256
import sys
CORPUS = sys.argv[1] if len(sys.argv)>1 else 'corpus/train.txt'
data = np.frombuffer(open(CORPUS, 'rb').read(), dtype=np.uint8).astype(np.int64)
print('corpus bytes', len(data))

# Connect permutations: butterfly strides for global mixing in log steps.
perms = []
for s in range(S):
    stride = 1 << (s % 7)
    p = np.array([(i + stride) % D if (i // stride) % 2 == 0 else (i - stride) % D for i in range(D)])
    # rotate by step to break symmetry
    p = (p + s * 37) % D
    perms.append(p)
inv_perms = [np.argsort(p) for p in perms]

params = {
    'E': rng.normal(0, 0.08, (V, D)).astype(np.float32),
    'W': rng.normal(0, 0.08, (V, D)).astype(np.float32),
    'bo': np.zeros(V, np.float32),
    'g': np.ones((S, D), np.float32),
    'b': np.zeros((S, D), np.float32),
    'gin': np.ones(D, np.float32),
}
m_adam = {k: np.zeros_like(v) for k, v in params.items()}
v_adam = {k: np.zeros_like(v) for k, v in params.items()}

def scatter(x):
    # x (...,D) grouped in 4s: y_i = 0.5*sum(group) - x_i  (S_wave = 2P0-I)
    g = x.reshape(x.shape[:-1] + (D // 4, 4))
    y = 0.5 * g.sum(axis=-1, keepdims=True) - g
    return y.reshape(x.shape)

def forward(xs):
    B, T = xs.shape
    h = np.zeros((B, D), np.float32)
    cache = []
    logits = np.empty((B, T, V), np.float32)
    for t in range(T):
        u = h + params['E'][xs[:, t]] * params['gin']
        step_cache = []
        for s in range(S):
            v = scatter(u)[:, perms[s]] * params['g'][s] + params['b'][s]
            u2 = np.tanh(v)
            step_cache.append((u, v, u2))
            u = u2
        cache.append((h, step_cache, u))
        h = u
        logits[:, t] = h @ params['W'].T + params['bo']
    return logits, cache

def backward(xs, ys, logits, cache):
    B, T = xs.shape
    grads = {k: np.zeros_like(v) for k, v in params.items()}
    # softmax CE gradient
    z = logits - logits.max(axis=-1, keepdims=True)
    p = np.exp(z); p /= p.sum(axis=-1, keepdims=True)
    loss = -np.log(p[np.arange(B)[:, None], np.arange(T)[None, :], ys] + 1e-9).mean()
    p[np.arange(B)[:, None], np.arange(T)[None, :], ys] -= 1
    dlogits = (p / (B * T)).astype(np.float32)
    dh_next = np.zeros((B, D), np.float32)
    for t in reversed(range(T)):
        h_prev, step_cache, h = cache[t]
        grads['W'] += dlogits[:, t].T @ h
        grads['bo'] += dlogits[:, t].sum(axis=0)
        du = dlogits[:, t] @ params['W'] + dh_next
        for s in reversed(range(S)):
            u_in, v, u2 = step_cache[s]
            dv = du * (1 - u2 ** 2)
            grads['g'][s] += (dv * scatter(u_in)[:, perms[s]]).sum(axis=0)
            grads['b'][s] += dv.sum(axis=0)
            dsc = dv * params['g'][s]
            # undo permutation, then scatter is its own transpose (symmetric)
            du = scatter(dsc[:, inv_perms[s]])
        # u = h_prev + E[x]*gin
        np.add.at(grads['E'], xs[:, t], du * params['gin'])
        grads['gin'] += (du * params['E'][xs[:, t]]).sum(axis=0)
        dh_next = du
    return loss, grads

B, T, STEPS, LR = 32, 64, int(_os.environ.get('STEPS','80000')), 3e-3
t0 = time.time()
for step in range(1, STEPS + 1):
    starts = rng.integers(0, len(data) - T - 1, B)
    xs = np.stack([data[s:s+T] for s in starts])
    ys = np.stack([data[s+1:s+T+1] for s in starts])
    logits, cache = forward(xs)
    loss, grads = backward(xs, ys, logits, cache)
    # clip + Adam
    norm = np.sqrt(sum((g**2).sum() for g in grads.values()))
    if norm > 5:
        for k in grads: grads[k] *= 5 / norm
    for k in params:
        m_adam[k] = 0.9 * m_adam[k] + 0.1 * grads[k]
        v_adam[k] = 0.999 * v_adam[k] + 0.001 * grads[k] ** 2
        mh = m_adam[k] / (1 - 0.9 ** step)
        vh = v_adam[k] / (1 - 0.999 ** step)
        params[k] -= LR * mh / (np.sqrt(vh) + 1e-8)
    if step % 250 == 0 or step == 1:
        print(f'step {step} loss {loss:.3f} elapsed {time.time()-t0:.0f}s', flush=True)

np.savez(_os.environ.get('OUT','model-scatter.npz'),
         **params, perms=np.stack(perms))
# sample generation
def generate(prompt, n=120, temp=0.8):
    h = np.zeros(D, np.float32)
    out = bytearray(prompt)
    last = None
    for byte in prompt:
        u = h + params['E'][byte] * params['gin']
        for s in range(S):
            u = np.tanh(scatter(u[None])[0][perms[s]] * params['g'][s] + params['b'][s])
        h = u; last = byte
    for _ in range(n):
        logits = params['W'] @ h + params['bo']
        p = np.exp((logits - logits.max()) / temp); p /= p.sum()
        byte = int(rng.choice(V, p=p))
        out.append(byte)
        u = h + params['E'][byte] * params['gin']
        for s in range(S):
            u = np.tanh(scatter(u[None])[0][perms[s]] * params['g'][s] + params['b'][s])
        h = u
    return out.decode('utf-8', 'replace')
print('--- sample ---')
print(generate('吾輩は猫である。'.encode()))
print(generate('メロスは激怒した。'.encode()))
print('params', sum(v.size for v in params.values()))
