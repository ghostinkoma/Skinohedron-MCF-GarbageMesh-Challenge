"""Text inference conditioned on a character JSON document.

The character JSON (see character_schema.sql / character_condition.py)
is the primary source: tensor values and their Confidence scores jointly
determine sampling temperature, repetition penalty, and prompt prefix.
Low-confidence fields have proportionally less influence on generation.

Usage:
    python infer_char.py                              # sample with defaults
    python infer_char.py youkai.json "今日は"        # character + prompt
    python infer_char.py youkai.json "今日は" 300    # + output length
"""

import sys
import json
import hashlib
import numpy as np
from pathlib import Path

HERE  = Path(__file__).parent
MODEL = HERE / 'model-scatter.npz'
V     = 256


# ── model loading ─────────────────────────────────────────────────────────────

def load_model():
    if not MODEL.exists():
        sys.exit(f'Model not found: {MODEL}\nRun train_scatter.py first.')
    d      = np.load(MODEL)
    params = {k: d[k] for k in d.files if k != 'perms'}
    perms  = [d['perms'][i] for i in range(len(d['perms']))]
    D      = params['E'].shape[1]
    S      = len(perms)
    return params, perms, D, S


# ── scatter op ────────────────────────────────────────────────────────────────

def scatter(x, D):
    g = x.reshape(x.shape[:-1] + (D // 4, 4))
    y = 0.5 * g.sum(axis=-1, keepdims=True) - g
    return y.reshape(x.shape)


# ── character JSON → generation parameters ────────────────────────────────────

def _val(node, default=None):
    """Extract (value, confidence) from a JSON tensor node."""
    if isinstance(node, dict):
        v    = node.get('Value', default)
        conf = node.get('Confidence')
        return v, (float(conf) if isinstance(conf, (int, float)) else 0.5)
    return node, 0.5


def _num(v, lo=0.0, hi=1.0, default=0.5):
    try:
        return max(lo, min(hi, float(v)))
    except Exception:
        return default


def derive_generation_params(doc: dict) -> dict:
    """
    Map character JSON tensors → generation hyperparameters.
    Each tensor's Confidence weight scales its influence; a field with
    Confidence=0 falls back to the neutral/default value.
    """
    out = {}

    # ── deterministic seed from identity trace ────────────────────────────────
    seed_src = json.dumps(doc.get('CharacterID', {}), sort_keys=True)
    core = doc.get('CoreTensors', {})
    for sym in ('Ξ', 'Ω', 'Λ', 'R', 'A', 'E', 'M', 'Ψ'):
        v, c = _val(core.get(sym, {}), '')
        seed_src += f'|{sym}:{v}:{c:.3f}'
    digest = hashlib.sha256(seed_src.encode()).digest()
    out['seed'] = int.from_bytes(digest[:4], 'big')

    # ── sampling temperature from attributes.temperature ─────────────────────
    attrs     = doc.get('Attributes', {})
    temp_v, temp_c = _val(attrs.get('temperature', {}), 0.7)
    base_temp = _num(temp_v, 0.1, 2.0, default=0.7)
    out['temperature'] = base_temp * temp_c + 0.7 * (1.0 - temp_c)

    # ── repetition penalty: agreeableness ↑ → less penalty (more coherent) ──
    pers = doc.get('PersonalityTensors', {})
    agree_v, agree_c = _val(pers.get('agreeableness', {}), 0.5)
    agree = _num(agree_v, 0.0, 1.0, 0.5) * agree_c + 0.5 * (1.0 - agree_c)
    out['rep_penalty'] = 1.0 + (1.0 - agree) * 0.6   # 1.0 – 1.6

    # ── max output length scaled by extraversion ─────────────────────────────
    extra_v, extra_c = _val(pers.get('extraversion', {}), 0.5)
    extra = _num(extra_v, 0.0, 1.0, 0.5) * extra_c + 0.5 * (1.0 - extra_c)
    out['length_scale'] = 0.6 + 0.8 * extra   # 0.6 – 1.4 × base length

    # ── prompt prefix: character name + interests ─────────────────────────────
    char_v, _   = _val(doc.get('Character', {}), '')
    texts       = [str(char_v)] if char_v else []
    for item in (attrs.get('interests') or []):
        v, c = _val(item, '')
        if v and c > 0.75:
            texts.append(str(v))
    for item in (attrs.get('skills') or []):
        v, c = _val(item, '')
        if v and c > 0.80:
            texts.append(str(v))
    out['char_prefix'] = '、'.join(str(t) for t in texts[:4])

    return out


# ── text generation ───────────────────────────────────────────────────────────

def generate(params, perms, D, S,
             prompt_bytes: bytes,
             n: int        = 300,
             temperature:   float = 0.8,
             rep_penalty:   float = 1.1,
             seed:          int   = 42) -> bytes:
    rng_local = np.random.default_rng(seed)
    h         = np.zeros(D, np.float32)
    out       = bytearray(prompt_bytes)
    # warm up hidden state from prompt
    for byte in prompt_bytes:
        u = h + params['E'][byte] * params['gin']
        for s in range(S):
            u = np.tanh(scatter(u[None], D)[0][perms[s]]
                        * params['g'][s] + params['b'][s])
        h = u
    # decaying frequency table for repetition penalty
    freq = np.zeros(V, np.float32)
    for _ in range(n):
        logits = params['W'] @ h + params['bo']
        # subtract scaled frequency for already-used tokens
        logits -= rep_penalty * np.minimum(freq, 3.0)
        adj = (logits - logits.max()) / max(temperature, 0.01)
        pr  = np.exp(adj); pr /= pr.sum()
        byte = int(rng_local.choice(V, p=pr))
        out.append(byte)
        freq     = freq * 0.92   # decay old counts
        freq[byte] += 1.0
        u = h + params['E'][byte] * params['gin']
        for s in range(S):
            u = np.tanh(scatter(u[None], D)[0][perms[s]]
                        * params['g'][s] + params['b'][s])
        h = u
    return bytes(out)


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    params, perms, D, S = load_model()

    char_path   = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    prompt_text = sys.argv[2] if len(sys.argv) > 2 else '吾輩は'
    base_len    = int(sys.argv[3]) if len(sys.argv) > 3 else 300

    gen = {}
    if char_path and char_path.exists():
        with open(char_path, encoding='utf-8') as f:
            doc = json.load(f)
        gen = derive_generation_params(doc)
        char_name = gen.get('char_prefix', '(unknown)')
        print(f'Character  : {char_name}')
        print(f'Temperature: {gen["temperature"]:.3f}')
        print(f'Rep-penalty: {gen["rep_penalty"]:.3f}')
        print(f'Len-scale  : {gen["length_scale"]:.2f}')
        # prepend character name as context (keeps it short)
        if gen['char_prefix']:
            prompt_text = gen['char_prefix'] + '。' + prompt_text
    else:
        if char_path:
            print(f'Warning: {char_path} not found, using defaults.')

    prompt_bytes = prompt_text.encode('utf-8')
    out_len      = int(base_len * gen.get('length_scale', 1.0))
    result       = generate(
        params, perms, D, S,
        prompt_bytes,
        n           = out_len,
        temperature = gen.get('temperature', 0.8),
        rep_penalty = gen.get('rep_penalty', 1.1),
        seed        = gen.get('seed', 42),
    )
    print('\n--- 生成テキスト ---')
    print(result.decode('utf-8', 'replace'))


if __name__ == '__main__':
    main()
