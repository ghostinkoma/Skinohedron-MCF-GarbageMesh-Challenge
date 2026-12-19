#!/usr/bin/env python3
"""JSON-weighted hybrid conditioning.

The character JSON document is the primary source (image trace +
internal tensors); normalized DB columns are only an index into it.
Generation parameters are derived from tensor values weighted by
their Confidence, so low-confidence fields influence output less.
"""
import hashlib, json, math

def _val(node, default=None):
    if isinstance(node, dict):
        v = node.get('Value', default)
        conf = node.get('Confidence')
        return v, (conf if isinstance(conf, (int, float)) else 0.5)
    return node, 0.5

def derive_params(doc):
    """doc: parsed character JSON -> generation parameters."""
    p = {}
    # seed from identity trace: CharacterID + core tensors
    seed_src = json.dumps(doc.get('CharacterID', {}), sort_keys=True)
    core = doc.get('CoreTensors', {})
    for sym in ('Ξ', 'Ω', 'Λ', 'R', 'A', 'E', 'M', 'Ψ'):
        v, conf = _val(core.get(sym, {}), '')
        seed_src += f'|{sym}:{v}:{conf}'
    p['seed'] = hashlib.sha256(seed_src.encode()).hexdigest()
    # palette from attributes, confidence-weighted
    attrs = doc.get('Attributes', {})
    temp_v, temp_c = _val(attrs.get('temperature', {}), 0.5)
    visc_v, visc_c = _val(attrs.get('viscosity', {}), 0.5)
    def num(v, d=0.5):
        try:
            return max(0.0, min(1.0, float(v)))
        except Exception:
            return d
    temperature = num(temp_v) * temp_c + 0.5 * (1 - temp_c)
    viscosity = num(visc_v) * visc_c + 0.5 * (1 - visc_c)
    p['warmth'] = temperature          # red/blue balance
    p['smoothness'] = viscosity        # spatial frequency (low = sharp)
    # personality -> saturation / contrast / motion
    pers = doc.get('PersonalityTensors', {})
    def trait(name, d=0.5):
        v, conf = _val(pers.get(name, {}), None)
        if v is None:
            return d
        return num(v, d) * conf + d * (1 - conf)
    p['saturation'] = 0.4 + 0.6 * trait('extraversion')
    p['contrast'] = 0.6 + 0.8 * trait('openness')
    p['calm'] = trait('agreeableness')          # animation speed inverse
    p['brightness'] = 0.5 + 0.5 * trait('emotionality')
    # abilities / faith / transcendence -> glow
    faith_v, faith_c = _val(pers.get('faith', {}), None)
    trans_v, trans_c = _val(pers.get('transcendence', {}), None)
    p['glow'] = max(faith_c if faith_v else 0, trans_c if trans_v else 0) * 0.5
    # interests/skills text joins the prompt trace
    texts = []
    for key in ('interests', 'skills'):
        for item in attrs.get(key, []) or []:
            v, conf = _val(item, '')
            if v:
                texts.append(str(v))
    name_v, _ = _val(doc.get('Character', {}), '')
    p['prompt_trace'] = ' '.join([str(name_v)] + texts)
    return p

def conditioned_image(doc, size=256):
    """Render image conditioned on the character JSON (JSON-weighted)."""
    import media_gen
    p = derive_params(doc)
    states = media_gen.scatter_state(p['seed'] + p['prompt_trace'], steps=48)
    freq = 0.02 + (1 - p['smoothness']) * 0.08
    rows = []
    for yy in range(size):
        row = bytearray()
        st = states[yy * len(states) // size]
        for xx in range(size):
            v = st[xx * media_gen.D // size]
            w = math.sin(xx * freq * 6 + yy * freq * 3 + v * 6.0 * p['contrast']) * 0.5 + 0.5
            r = int(255 * min(1, (p['warmth'] * 0.7 + w * 0.6) * p['saturation'] * p['brightness'] + p['glow'] * w))
            g = int(255 * min(1, (0.3 + (1 - w) * 0.5) * p['brightness']))
            b = int(255 * min(1, ((1 - p['warmth']) * 0.7 + abs(v) * 0.5) * p['saturation']))
            row += bytes((r, g, b))
        rows.append(bytes(row))
    return media_gen._png(size, size, rows), p
