#!/usr/bin/env python3
"""Generative media from the scatter-connect state (stdlib only).
Prompt bytes drive the scatter recurrence; the state field is rendered
as image / animation frames / melody. Abstract generative art, not
photorealistic generation (101k-param model on a Pi Zero 2)."""
import hashlib, math, struct, zlib, wave, io

D, S = 192, 6

def scatter_state(seed_text, steps=60):
    h = [0.0] * D
    data = seed_text.encode() or b'pizero'
    perms = []
    for s in range(S):
        stride = 1 << (s % 7)
        p = [((i + stride) % D if (i // stride) % 2 == 0 else (i - stride) % D) for i in range(D)]
        perms.append([(v + s * 37) % D for v in p])
    states = []
    for t in range(steps):
        b = data[t % len(data)]
        x = [h[i] + ((b >> (i % 8)) & 1) * 0.5 - 0.25 for i in range(D)]
        for s in range(S):
            y = [0.0] * D
            for c in range(0, D, 4):
                m = 0.5 * (x[c] + x[c+1] + x[c+2] + x[c+3])
                for k in range(4):
                    y[c+k] = m - x[c+k]
            x = [math.tanh(y[perms[s][i]]) for i in range(D)]
        h = x
        states.append(list(h))
    return states

def _png(width, height, rows):
    def chunk(tag, data):
        c = struct.pack('>I', len(data)) + tag + data
        return c + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)
    raw = b''.join(b'\x00' + row for row in rows)
    return (b'\x89PNG\r\n\x1a\n'
            + chunk(b'IHDR', struct.pack('>IIBBBBB', width, height, 8, 2, 0, 0, 0))
            + chunk(b'IDAT', zlib.compress(raw))
            + chunk(b'IEND', b''))

def image_png(prompt, size=256):
    states = scatter_state(prompt, steps=48)
    digest = hashlib.sha256(prompt.encode()).digest()
    base = [(digest[i] / 255.0) for i in range(3)]
    rows = []
    for yy in range(size):
        row = bytearray()
        st = states[yy * len(states) // size]
        for xx in range(size):
            v = st[xx * D // size]
            w = math.sin(xx * 0.05 + v * 6.0) * 0.5 + 0.5
            r = int(255 * min(1, base[0] * 0.4 + w * 0.8))
            g = int(255 * min(1, base[1] * 0.4 + (1 - w) * 0.7))
            bch = int(255 * min(1, base[2] * 0.5 + abs(v) * 0.6))
            row += bytes((r, g, bch))
        rows.append(bytes(row))
    return _png(size, size, rows)

def frames_ppm(prompt, n=24, size=192):
    """Yield PPM frames; caller encodes with ffmpeg to mp4/gif."""
    states = scatter_state(prompt, steps=n * 2)
    digest = hashlib.sha256(prompt.encode()).digest()
    base = [(digest[i] / 255.0) for i in range(3)]
    for f in range(n):
        st = states[f * 2]
        body = bytearray()
        for yy in range(size):
            for xx in range(size):
                v = st[(xx + yy) * D // (2 * size) % D]
                w = math.sin(xx * 0.06 + yy * 0.04 + f * 0.35 + v * 6.0) * 0.5 + 0.5
                body += bytes((int(255 * min(1, base[0]*0.4 + w*0.8)),
                               int(255 * min(1, base[1]*0.4 + (1-w)*0.7)),
                               int(255 * min(1, base[2]*0.5 + abs(v)*0.6))))
        yield b'P6\n%d %d\n255\n' % (size, size) + bytes(body)

def music_wav(prompt, seconds=8, rate=22050):
    states = scatter_state(prompt, steps=64)
    scale = [0, 2, 4, 7, 9, 12, 14, 16]  # major pentatonic-ish
    buf = io.BytesIO()
    with wave.open(buf, 'wb') as w:
        w.setnchannels(1); w.setsampwidth(2); w.setframerate(rate)
        note_len = rate // 4
        frames = bytearray()
        for i in range(seconds * 4):
            st = states[i % len(states)]
            idx = int(abs(st[i % D]) * 100) % len(scale)
            freq = 261.63 * (2 ** (scale[idx] / 12))
            for n in range(note_len):
                t = n / rate
                env = math.exp(-3 * t)
                val = int(12000 * env * (math.sin(2*math.pi*freq*t)
                                         + 0.3*math.sin(4*math.pi*freq*t)))
                frames += struct.pack('<h', max(-32767, min(32767, val)))
        w.writeframes(bytes(frames))
    return buf.getvalue()
