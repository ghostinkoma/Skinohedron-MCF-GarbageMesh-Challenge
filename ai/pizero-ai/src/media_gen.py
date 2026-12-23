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

# ---- procedural illustration (recognizable subjects) ----
class Canvas:
    def __init__(self, size=256, height=None):
        self.n = size
        self.h = height or size
        self.px = [[(245, 240, 230)] * size for _ in range(self.h)]
    def set(self, x, y, c):
        if 0 <= x < self.n and 0 <= y < self.h:
            self.px[y][x] = c
    def ellipse(self, cx, cy, rx, ry, c):
        for y in range(int(cy - ry), int(cy + ry) + 1):
            for x in range(int(cx - rx), int(cx + rx) + 1):
                if ((x - cx) / rx) ** 2 + ((y - cy) / ry) ** 2 <= 1:
                    self.set(x, y, c)
    def tri(self, a, b, cc, c):
        minx = int(min(a[0], b[0], cc[0])); maxx = int(max(a[0], b[0], cc[0]))
        miny = int(min(a[1], b[1], cc[1])); maxy = int(max(a[1], b[1], cc[1]))
        def sign(p, q, r):
            return (p[0] - r[0]) * (q[1] - r[1]) - (q[0] - r[0]) * (p[1] - r[1])
        for y in range(miny, maxy + 1):
            for x in range(minx, maxx + 1):
                p = (x, y)
                d1, d2, d3 = sign(p, a, b), sign(p, b, cc), sign(p, cc, a)
                if not ((d1 < 0 or d2 < 0 or d3 < 0) and (d1 > 0 or d2 > 0 or d3 > 0)):
                    self.set(x, y, c)
    def line(self, a, b, c, w=2):
        steps = int(max(abs(b[0] - a[0]), abs(b[1] - a[1]))) + 1
        for i in range(steps + 1):
            x = a[0] + (b[0] - a[0]) * i / steps
            y = a[1] + (b[1] - a[1]) * i / steps
            self.ellipse(x, y, w, w, c)
    def png(self):
        return _png(self.n, self.h, [b''.join(bytes(p) for p in row) for row in self.px])

def _scene_bg(cv):
    for y in range(cv.n):
        t = y / cv.n
        c = (int(190 + 50 * t), int(225 + 20 * t), 245)
        for x in range(cv.n):
            cv.px[y][x] = c
    cv.ellipse(128, 268, 170, 42, (150, 205, 140))  # ground
    cv.ellipse(215, 42, 24, 24, (255, 214, 90))     # sun
    for cx, cy in ((45, 45), (70, 38), (95, 46)):
        cv.ellipse(cx, cy, 22, 12, (255, 255, 255))

def draw_cat(cv):
    _scene_bg(cv)
    fur, dark, pink = (245, 170, 80), (60, 45, 35), (245, 150, 160)
    for i in range(24):  # tail curve
        t = i / 23
        x = 185 + 45 * math.sin(t * 2.2)
        y = 205 - 70 * t
        cv.ellipse(x, y, 9, 9, fur)
    cv.ellipse(128, 195, 58, 48, fur)          # body
    cv.ellipse(128, 205, 34, 32, (255, 240, 220))  # belly
    cv.tri((82, 88), (92, 38), (118, 72), fur)     # ears
    cv.tri((174, 88), (164, 38), (138, 72), fur)
    cv.tri((90, 80), (95, 52), (110, 70), pink)
    cv.tri((166, 80), (161, 52), (146, 70), pink)
    cv.ellipse(128, 105, 56, 50, fur)          # head
    for sx in (105, 128, 151):                 # forehead stripes
        cv.line((sx, 58), (sx, 74), (210, 130, 55), 3)
    cv.ellipse(106, 102, 8, 11, dark)          # eyes
    cv.ellipse(150, 102, 8, 11, dark)
    cv.ellipse(109, 98, 3, 4, (255, 255, 255))
    cv.ellipse(153, 98, 3, 4, (255, 255, 255))
    cv.tri((122, 118), (134, 118), (128, 126), pink)  # nose
    cv.line((128, 126), (118, 134), dark, 2)   # mouth
    cv.line((128, 126), (138, 134), dark, 2)
    for sgn in (-1, 1):                        # whiskers
        for dy in (-6, 0, 6):
            cv.line((128 + sgn * 28, 120 + dy // 2), (128 + sgn * 68, 116 + dy), dark, 1)
    cv.ellipse(96, 238, 20, 10, fur)           # paws
    cv.ellipse(160, 238, 20, 10, fur)
    return cv.png()

def draw_dog(cv):
    _scene_bg(cv)
    fur, dark = (190, 140, 95), (55, 40, 30)
    cv.ellipse(128, 198, 56, 46, fur)
    cv.ellipse(72, 108, 18, 38, (150, 105, 65))   # ears
    cv.ellipse(184, 108, 18, 38, (150, 105, 65))
    cv.ellipse(128, 105, 54, 48, fur)
    cv.ellipse(128, 128, 30, 22, (240, 215, 180)) # muzzle
    cv.ellipse(106, 98, 8, 10, dark)
    cv.ellipse(150, 98, 8, 10, dark)
    cv.ellipse(128, 118, 11, 8, dark)             # nose
    cv.line((128, 126), (128, 136), dark, 2)
    cv.ellipse(128, 146, 10, 8, (240, 130, 140))  # tongue
    cv.ellipse(96, 240, 20, 10, fur)
    cv.ellipse(160, 240, 20, 10, fur)
    return cv.png()

def draw_bird(cv):
    _scene_bg(cv)
    cv.line((30, 215), (226, 200), (130, 90, 55), 5)  # branch
    cv.ellipse(128, 150, 52, 58, (90, 165, 235))
    cv.ellipse(128, 168, 32, 38, (235, 245, 255))
    cv.ellipse(128, 88, 38, 36, (90, 165, 235))
    cv.ellipse(96, 150, 20, 34, (60, 130, 200))       # wing
    cv.tri((158, 88), (190, 98), (158, 106), (250, 170, 60))  # beak
    cv.ellipse(140, 82, 7, 9, (40, 35, 30))
    cv.ellipse(143, 79, 2, 3, (255, 255, 255))
    cv.line((115, 205), (115, 222), (250, 170, 60), 3)
    cv.line((142, 205), (142, 220), (250, 170, 60), 3)
    return cv.png()

def draw_flower(cv):
    _scene_bg(cv)
    cv.line((128, 240), (128, 150), (70, 160, 80), 5)
    cv.ellipse(105, 200, 24, 11, (90, 185, 95))
    cv.ellipse(152, 185, 24, 11, (90, 185, 95))
    for k in range(8):
        a = k * math.pi / 4
        cv.ellipse(128 + 42 * math.cos(a), 105 + 42 * math.sin(a), 26, 26, (245, 130, 170))
    cv.ellipse(128, 105, 24, 24, (255, 214, 90))
    return cv.png()

def draw_cow(cv):
    _scene_bg(cv)
    white, dark, pink = (245, 245, 245), (45, 40, 40), (245, 180, 190)
    cv.ellipse(128, 190, 62, 52, white)            # body
    cv.ellipse(100, 175, 26, 20, dark)             # spots
    cv.ellipse(155, 205, 22, 16, dark)
    cv.ellipse(70, 100, 16, 10, pink)              # ears
    cv.ellipse(186, 100, 16, 10, pink)
    cv.tri((78, 78), (60, 52), (92, 66), (230, 215, 180))   # horns
    cv.tri((178, 78), (196, 52), (164, 66), (230, 215, 180))
    cv.ellipse(128, 105, 52, 46, white)            # head
    cv.ellipse(105, 88, 18, 14, dark)              # head spot
    cv.ellipse(128, 132, 34, 22, pink)             # muzzle
    cv.ellipse(115, 132, 6, 8, (180, 110, 125))    # nostrils
    cv.ellipse(141, 132, 6, 8, (180, 110, 125))
    cv.ellipse(106, 102, 7, 9, dark)               # eyes
    cv.ellipse(150, 102, 7, 9, dark)
    cv.ellipse(92, 242, 16, 9, white)              # hooves
    cv.ellipse(164, 242, 16, 9, white)
    return cv.png()

def draw_rabbit(cv):
    _scene_bg(cv)
    white, pink, dark = (250, 250, 250), (250, 190, 205), (50, 45, 45)
    cv.ellipse(105, 55, 13, 42, white); cv.ellipse(105, 55, 6, 30, pink)
    cv.ellipse(151, 55, 13, 42, white); cv.ellipse(151, 55, 6, 30, pink)
    cv.ellipse(128, 205, 54, 42, white)
    cv.ellipse(128, 130, 48, 42, white)
    cv.ellipse(110, 122, 7, 9, dark); cv.ellipse(146, 122, 7, 9, dark)
    cv.ellipse(128, 140, 7, 5, pink)
    cv.ellipse(92, 242, 20, 10, white); cv.ellipse(164, 242, 20, 10, white)
    return cv.png()

def draw_fish(cv):
    _scene_bg(cv)
    body, fin, dark = (245, 150, 70), (220, 110, 50), (45, 40, 40)
    cv.tri((185, 128), (235, 88), (235, 168), fin)  # tail
    cv.ellipse(120, 128, 78, 46, body)
    cv.ellipse(120, 100, 30, 14, fin)
    cv.ellipse(78, 118, 8, 10, dark)
    cv.ellipse(81, 115, 3, 3, (255, 255, 255))
    cv.line((58, 140), (78, 146), dark, 3)
    return cv.png()

SUBJECTS = [('牛', draw_cow), ('うし', draw_cow), ('cow', draw_cow),
            ('兎', draw_rabbit), ('うさぎ', draw_rabbit), ('rabbit', draw_rabbit),
            ('魚', draw_fish), ('さかな', draw_fish), ('fish', draw_fish),
            ('猫', draw_cat), ('ねこ', draw_cat), ('cat', draw_cat),
            ('犬', draw_dog), ('いぬ', draw_dog), ('dog', draw_dog),
            ('鳥', draw_bird), ('とり', draw_bird), ('bird', draw_bird),
            ('花', draw_flower), ('flower', draw_flower)]

def render_scene_graph(doc):
    """Render an abstracted JSON object to PNG (RGB565 raster -> FHD)."""
    raster = doc.get('Raster565')
    if raster:
        aspect = raster.get('aspect') or 16 / 9
        if aspect >= 1:
            W, H = 1920, max(2, int(1920 / aspect))
        else:
            W, H = max(2, int(1080 * aspect)), 1080
        rw, rh = raster['width'], raster['height']
        rows = []
        for y in range(rh):
            row = []
            for run, v in raster['rows'][y]:
                r = ((v >> 11) & 31) * 255 // 31
                g = ((v >> 5) & 63) * 255 // 63
                b = (v & 31) * 255 // 31
                row.extend([(r, g, b)] * run)
            rows.append((row + [(0, 0, 0)] * rw)[:rw])
        # Trim letterbox margins (near-white border rows/columns).
        def blank_row(row):
            return sum(1 for p in row if p[0] > 245 and p[1] > 245 and p[2] > 245) > len(row) * 0.98
        top = 0
        while top < rh - 1 and blank_row(rows[top]):
            top += 1
        bottom = rh - 1
        while bottom > top and blank_row(rows[bottom]):
            bottom -= 1
        rows = rows[top:bottom + 1]
        rh = len(rows)
        left, right = 0, rw - 1
        def blank_col(x):
            return sum(1 for row in rows if row[x][0] > 245 and row[x][1] > 245 and row[x][2] > 245) > rh * 0.98
        while left < right and blank_col(left):
            left += 1
        while right > left and blank_col(right):
            right -= 1
        rows = [row[left:right + 1] for row in rows]
        rw = right - left + 1
        aspect = rw / rh
        if aspect >= 1:
            W, H = 1920, max(2, int(1920 / aspect))
        else:
            W, H = max(2, int(1080 * aspect)), 1080
        out = []
        for y in range(H):
            src = rows[min(y * rh // H, rh - 1)]
            line = bytearray()
            for x in range(W):
                line.extend(src[min(x * rw // W, rw - 1)])
            out.append(bytes(line))
        return _png(W, H, out)
    W, H = 640, 360
    cv = Canvas(W, H)
    sx, sy = W / 512, H / 512
    graph = doc.get('SceneGraph', [])
    cells = [n for n in graph if n.get('role') == 'cell']
    for node in (cells or graph):
        if node.get('role') in ('skeleton', 'contour'):
            continue  # analysis layers, not part of the picture
        color = tuple(node.get('color', [0, 0, 0]))
        if node.get('shape') == 'ellipse':
            cv.ellipse(node['cx'] * sx, node['cy'] * sy,
                       max(node['rx'] * sx, 1), max(node['ry'] * sy, 1), color)
        elif node.get('shape') == 'triangle':
            p = [(x * sx, y * sy) for x, y in node['points']]
            cv.tri(p[0], p[1], p[2], color)
        elif node.get('shape') == 'line':
            cv.line((node['a'][0] * sx, node['a'][1] * sy),
                    (node['b'][0] * sx, node['b'][1] * sy), color, node.get('w', 2))
    return cv.png()

def illustration_png(prompt):
    low = prompt.lower()
    if ('猫' in prompt or 'ねこ' in prompt or 'cat' in low) and any(
            w in prompt for w in ('リアル', '写実', '本物', '詳細', '黒', '白', '三毛')):
        return draw_cat_detailed(prompt)
    for key, fn in SUBJECTS:
        if key in low:
            return fn(Canvas())
    return None

def draw_cat_detailed(prompt):
    import random
    rng = random.Random(hashlib.sha256(prompt.encode()).hexdigest())
    n = 512
    cv = Canvas(n)
    # background gradient + soft vignette
    for y in range(n):
        t = y / n
        for x in range(n):
            d = ((x - 256) / 360) ** 2 + ((y - 240) / 360) ** 2
            cv.px[y][x] = (int(205 - 40 * d + 20 * t), int(228 - 35 * d), int(240 - 30 * d))
    cv.ellipse(256, 540, 340, 85, (140, 195, 135))
    # coat colors
    if '黒' in prompt:
        fur, fur2, belly = (70, 65, 70), (45, 42, 48), (120, 115, 120)
    elif '白' in prompt:
        fur, fur2, belly = (245, 242, 238), (210, 205, 198), (255, 252, 248)
    elif '三毛' in prompt:
        fur, fur2, belly = (245, 240, 232), (220, 140, 70), (255, 250, 242)
    else:
        fur, fur2, belly = (238, 165, 85), (205, 125, 55), (255, 238, 218)
    pink, dark = (240, 145, 155), (45, 35, 30)
    # tail with fur shading
    for i in range(60):
        t = i / 59
        x = 370 + 95 * math.sin(t * 2.1)
        y = 420 - 150 * t
        r = 20 - 6 * t
        cv.ellipse(x, y, r, r, fur)
        cv.ellipse(x - r * 0.3, y - r * 0.3, r * 0.6, r * 0.6, fur2)
    # body + shading
    cv.ellipse(256, 398, 118, 98, fur)
    cv.ellipse(220, 380, 95, 82, fur2)
    cv.ellipse(256, 398, 112, 92, fur)
    cv.ellipse(256, 420, 68, 62, belly)
    # ears
    cv.tri((162, 178), (182, 72), (238, 140), fur)
    cv.tri((350, 178), (330, 72), (274, 140), fur)
    cv.tri((180, 162), (190, 102), (222, 140), pink)
    cv.tri((332, 162), (322, 102), (290, 140), pink)
    # head with cheek shading
    cv.ellipse(256, 212, 114, 102, fur)
    cv.ellipse(200, 240, 55, 48, fur2)
    cv.ellipse(312, 240, 55, 48, fur2)
    cv.ellipse(256, 205, 108, 96, fur)
    cv.ellipse(256, 252, 58, 42, belly)  # muzzle
    if '三毛' in prompt:
        cv.ellipse(190, 160, 42, 34, (220, 140, 70))
        cv.ellipse(330, 190, 36, 42, (70, 60, 55))
        cv.ellipse(300, 380, 48, 40, (220, 140, 70))
    # tabby stripes
    for sx in (208, 256, 304):
        for k in range(3):
            cv.line((sx + (k - 1) * 14, 116), (sx + (k - 1) * 10, 150), fur2, 5)
    for sgn in (-1, 1):
        for k in range(3):
            cv.line((256 + sgn * 92, 210 + k * 22), (256 + sgn * 62, 218 + k * 20), fur2, 4)
    # fur strokes
    for _ in range(650):
        a = rng.uniform(0, 6.283); rr = math.sqrt(rng.random())
        cx = 256 + 112 * rr * math.cos(a); cy = 212 + 100 * rr * math.sin(a)
        if ((cx - 212) / 30) ** 2 + ((cy - 205) / 34) ** 2 < 1: continue
        if ((cx - 300) / 30) ** 2 + ((cy - 205) / 34) ** 2 < 1: continue
        c = fur2 if rng.random() < 0.5 else belly
        cv.line((cx, cy), (cx + rng.uniform(-3, 3), cy + rng.uniform(5, 11)), c, 1)
    for _ in range(550):
        a = rng.uniform(0, 6.283); rr = math.sqrt(rng.random())
        cx = 256 + 116 * rr * math.cos(a); cy = 398 + 96 * rr * math.sin(a)
        c = fur2 if rng.random() < 0.5 else belly
        cv.line((cx, cy), (cx + rng.uniform(-3, 3), cy + rng.uniform(5, 11)), c, 1)
    # eyes: iris + pupil + highlights
    for ex in (212, 300):
        cv.ellipse(ex, 205, 21, 25, (255, 255, 255))
        cv.ellipse(ex, 205, 17, 22, (95, 165, 90))
        cv.ellipse(ex, 205, 7, 18, dark)
        cv.ellipse(ex + 6, 194, 5, 7, (255, 255, 255))
        cv.ellipse(ex - 5, 216, 3, 4, (220, 255, 220))
        cv.line((ex - 20, 188), (ex + 20, 186), dark, 3)
    # nose + mouth
    cv.tri((242, 240), (270, 240), (256, 254), pink)
    cv.ellipse(250, 245, 5, 3, (255, 200, 205))
    cv.line((256, 254), (256, 264), dark, 3)
    cv.line((256, 264), (238, 274), dark, 3)
    cv.line((256, 264), (274, 274), dark, 3)
    # whiskers
    for sgn in (-1, 1):
        for dy, ln in ((-14, 120), (-4, 132), (6, 128), (16, 112)):
            cv.line((256 + sgn * 42, 248 + dy // 2), (256 + sgn * (42 + ln), 240 + dy), (90, 80, 75), 2)
    # paws with toes
    for px in (192, 320):
        cv.ellipse(px, 488, 42, 20, fur)
        for tx in (-18, 0, 18):
            cv.line((px + tx, 476), (px + tx, 492), fur2, 3)
    return cv.png()
