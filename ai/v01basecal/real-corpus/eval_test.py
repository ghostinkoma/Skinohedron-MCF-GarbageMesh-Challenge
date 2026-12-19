import numpy as np, math
test = np.frombuffer(open('/home/hatch/workspace/scatter-lm/real/test.txt','rb').read()[:60000], dtype=np.uint8).astype(np.int64)
def loss_of(logits_seq):
    z = logits_seq - logits_seq.max(-1, keepdims=True)
    p = np.exp(z); p /= p.sum(-1, keepdims=True)
    return -np.log(p[np.arange(len(test)-1), test[1:]] + 1e-12).mean()
# scatter
d = np.load('/home/hatch/workspace/scatter-lm/real/model-real.npz')
E, W, bo, gain, bias, perms, ig = d['E'], d['W'], d['bo'], d['g'], d['b'], d['perms'], d['gin']
D, S = E.shape[1], len(perms)
h = np.zeros(D); logits = []
for b in test[:-1]:
    x = h + ig * E[b]
    for s in range(S):
        g = x.reshape(-1, 4)
        y = (0.5 * g.sum(1, keepdims=True) - g).ravel()
        x = np.tanh(gain[s] * y[perms[s]] + bias[s])
    h = x
    logits.append(W @ h + bo)
print(f'scatter test loss {loss_of(np.array(logits)):.3f}')
# lstm
d = np.load('/home/hatch/workspace/scatter-lm/real/model-lstm.npz')
E, Wm, b_, Wo, bo = d['E'], d['W'], d['b'], d['Wo'], d['bo']
H = Wo.shape[0]
sigmoid = lambda x: 1/(1+np.exp(-x))
h = np.zeros(H); c = np.zeros(H); logits = []
for b in test[:-1]:
    z = np.concatenate([E[b], h]); g = z @ Wm + b_
    i, f, o, gg = sigmoid(g[:H]), sigmoid(g[H:2*H]), sigmoid(g[2*H:3*H]), np.tanh(g[3*H:])
    c = f*c + i*gg; h = o*np.tanh(c)
    logits.append(Wo.T @ h + bo)
print(f'lstm test loss {loss_of(np.array(logits)):.3f}')
