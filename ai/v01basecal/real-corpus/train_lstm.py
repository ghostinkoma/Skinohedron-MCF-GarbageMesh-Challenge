import numpy as np, time
rng = np.random.default_rng(0)
data = np.frombuffer(open('real/train.txt','rb').read(), dtype=np.uint8).astype(np.int64)
E_DIM, H = 32, 96
P = {}
def init(k, *shape, s=0.1): P[k] = (rng.standard_normal(shape) * s).astype(np.float64)
init('E', 256, E_DIM); init('W', E_DIM + H, 4 * H, s=1/np.sqrt(E_DIM+H))
P['b'] = np.zeros(4 * H); P['b'][H:2*H] = 1.0
init('Wo', H, 256, s=1/np.sqrt(H)); P['bo'] = np.zeros(256)
print('params', sum(v.size for v in P.values()))
sigmoid = lambda x: 1 / (1 + np.exp(-x))
def forward(xs):
    B, T = xs.shape
    h = np.zeros((B, H)); c = np.zeros((B, H))
    cache = []; logits_all = []
    for t in range(T):
        x = P['E'][xs[:, t]]
        z = np.concatenate([x, h], 1)
        g = z @ P['W'] + P['b']
        i, f, o, gg = sigmoid(g[:, :H]), sigmoid(g[:, H:2*H]), sigmoid(g[:, 2*H:3*H]), np.tanh(g[:, 3*H:])
        c_prev = c
        c = f * c + i * gg
        tc = np.tanh(c)
        h = o * tc
        cache.append((xs[:, t], z, i, f, o, gg, c_prev, c, tc, h))
        logits_all.append(h @ P['Wo'] + P['bo'])
    return np.stack(logits_all, 1), cache
def backward(cache, dlogits):
    grads = {k: np.zeros_like(v) for k, v in P.items()}
    dh = np.zeros((cache[0][1].shape[0], H)); dc = np.zeros_like(dh)
    for t in reversed(range(len(cache))):
        xb, z, i, f, o, gg, c_prev, c, tc, h = cache[t]
        dl = dlogits[:, t]
        grads['Wo'] += h.T @ dl; grads['bo'] += dl.sum(0)
        dh = dh + dl @ P['Wo'].T
        do = dh * tc; dtc = dh * o
        dc = dc + dtc * (1 - tc**2)
        df = dc * c_prev; di = dc * gg; dgg = dc * i
        dc = dc * f
        dg = np.concatenate([di * i * (1 - i), df * f * (1 - f), do * o * (1 - o), dgg * (1 - gg**2)], 1)
        grads['W'] += z.T @ dg; grads['b'] += dg.sum(0)
        dz = dg @ P['W'].T
        np.add.at(grads['E'], xb, dz[:, :E_DIM])
        dh = dz[:, E_DIM:]
    return grads
B, T, STEPS, LR = 32, 64, 4000, 3e-3
m = {k: np.zeros_like(v) for k, v in P.items()}; v = {k: np.zeros_like(x) for k, x in P.items()}
t0 = time.time()
for step in range(1, STEPS + 1):
    starts = rng.integers(0, len(data) - T - 1, B)
    xs = np.stack([data[s:s+T] for s in starts]); ys = np.stack([data[s+1:s+T+1] for s in starts])
    logits, cache = forward(xs)
    z = logits - logits.max(-1, keepdims=True); p = np.exp(z); p /= p.sum(-1, keepdims=True)
    loss = -np.log(p[np.arange(B)[:, None], np.arange(T)[None], ys] + 1e-12).mean()
    dl = p; dl[np.arange(B)[:, None], np.arange(T)[None], ys] -= 1; dl /= (B * T)
    grads = backward(cache, dl)
    for k in P:
        g = np.clip(grads[k], -5, 5)
        m[k] = 0.9 * m[k] + 0.1 * g; v[k] = 0.999 * v[k] + 0.001 * g * g
        P[k] -= LR * (m[k] / (1 - 0.9**step)) / (np.sqrt(v[k] / (1 - 0.999**step)) + 1e-8)
    if step % 100 == 0: print(f'step {step} loss {loss:.3f} elapsed {time.time()-t0:.0f}s', flush=True)
np.savez('real/model-lstm.npz', **P)
def generate(prompt, n=200, temp=0.8):
    h = np.zeros((1, H)); c = np.zeros((1, H)); out = list(prompt)
    for b in prompt:
        x = P['E'][[b]]; z = np.concatenate([x, h], 1); g = z @ P['W'] + P['b']
        i, f, o, gg = sigmoid(g[:, :H]), sigmoid(g[:, H:2*H]), sigmoid(g[:, 2*H:3*H]), np.tanh(g[:, 3*H:])
        c = f * c + i * gg; h = o * np.tanh(c)
    for _ in range(n):
        logits = (h @ P['Wo'] + P['bo'])[0] / temp
        p = np.exp(logits - logits.max()); p /= p.sum()
        b = int(rng.choice(256, p=p)); out.append(b)
        x = P['E'][[b]]; z = np.concatenate([x, h], 1); g = z @ P['W'] + P['b']
        i, f, o, gg = sigmoid(g[:, :H]), sigmoid(g[:, H:2*H]), sigmoid(g[:, 2*H:3*H]), np.tanh(g[:, 3*H:])
        c = f * c + i * gg; h = o * np.tanh(c)
    return bytes(out).decode('utf-8', 'replace')
print(generate('吾輩は猫である。'.encode()))
print(generate('メロスは激怒した。'.encode()))
