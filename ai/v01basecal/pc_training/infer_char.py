#!/usr/bin/env python3
"""Character-JSON conditioned inference for scatter model (numpy).
Usage: python infer_char.py model-scatter.npz character.json "prompt"
JSON tensors derive temperature / repetition penalty / length / seed,
Confidence-weighted (same mapping as character_condition.py)."""
import sys, json, hashlib
import numpy as np

def val(node, default=None):
    if isinstance(node, dict):
        conf = node.get('Confidence')
        return node.get('Value', default), (conf if isinstance(conf, (int, float)) else 0.5)
    return node, 0.5

def derive(doc):
    attrs = doc.get('Attributes', {})
    pers = doc.get('PersonalityTensors', {})
    t_v, t_c = val(attrs.get('temperature', {}), 0.6)
    try:
        temperature = float(t_v) * t_c + 0.6 * (1 - t_c)
    except Exception:
        temperature = 0.6
    a_v, a_c = val(pers.get('agreeableness', {}), 0.5)
    agree = (float(a_v) if a_v is not None else 0.5) * a_c + 0.5 * (1 - a_c)
    rep_penalty = 1.0 + 0.6 * agree
    e_v, e_c = val(pers.get('extraversion', {}), 0.5)
    extra = (float(e_v) if e_v is not None else 0.5) * e_c + 0.5 * (1 - e_c)
    length_scale = 0.6 + 0.8 * extra
    name, _ = val(doc.get('Character', {}), '')
    interests = []
    for item in attrs.get('interests', []) or []:
        v, _ = val(item, '')
        if v:
            interests.append(str(v))
    prefix = '、'.join([str(name)] + interests)
    seed_src = json.dumps(doc.get('CharacterID', {}), sort_keys=True)
    core = doc.get('CoreTensors', {})
    for sym in ('Ξ', 'Ω', 'Λ', 'R', 'A', 'E', 'M', 'Ψ'):
        v, conf = val(core.get(sym, {}), '')
        seed_src += f'|{sym}:{v}:{conf}'
    seed = int(hashlib.sha256(seed_src.encode()).hexdigest()[:8], 16)
    return {'temperature': temperature, 'rep_penalty': rep_penalty,
            'length_scale': length_scale, 'prefix': prefix, 'seed': seed}

def main():
    model_path = sys.argv[1] if len(sys.argv) > 1 else 'model-scatter.npz'
    char_path = sys.argv[2] if len(sys.argv) > 2 else 'character.json'
    prompt = sys.argv[3] if len(sys.argv) > 3 else 'こんにちは'
    doc = json.load(open(char_path, encoding='utf-8'))
    p = derive(doc)
    print('params:', p)
    d = np.load(model_path)
    E, W, bo, g, b, gin, perms = d['E'], d['W'], d['bo'], d['g'], d['b'], d['gin'], d['perms']
    D, S = E.shape[1], len(perms)
    rng = np.random.default_rng(p['seed'])
    h = np.zeros(D, np.float32)
    full = (p['prefix'] + '。' + prompt) if p['prefix'] else prompt
    out = list(full.encode())
    def step(byte):
        nonlocal h
        x = h + gin * E[byte]
        for s in range(S):
            gg = x.reshape(-1, 4)
            y = (0.5 * gg.sum(1, keepdims=True) - gg).ravel()
            x = np.tanh(g[s] * y[perms[s]] + b[s])
        h = x
    for byte in out:
        step(byte)
    n = int(240 * p['length_scale'])
    recent = []
    for _ in range(n):
        logits = (W @ h + bo).astype(np.float64)
        for rb in set(recent[-32:]):
            logits[rb] -= np.log(p['rep_penalty']) * 4
        logits /= max(0.05, p['temperature'])
        probs = np.exp(logits - logits.max()); probs /= probs.sum()
        byte = int(rng.choice(256, p=probs))
        out.append(byte); recent.append(byte)
        step(byte)
    print(bytes(out).decode('utf-8', 'replace'))

if __name__ == '__main__':
    main()
