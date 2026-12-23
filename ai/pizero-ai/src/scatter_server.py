#!/usr/bin/env python3
"""Scatter-connect LM backend: generate + on-device training.
LAN/tailnet only (no auth), same trust level as the chat UI."""
import json, os, re, shutil, subprocess, urllib.request, urllib.parse, html
import xml.etree.ElementTree as ET
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

BASE = os.path.expanduser('~/scatter-lm')
import sys; sys.path.insert(0, BASE)
import self_memory, media_gen, character_condition, character_engine
self_memory.seed()
self_memory.init_character_schema()
self_memory.init_scene_schema()
MODEL = os.path.join(BASE, 'model-user.bin')
if not os.path.exists(MODEL):
    shutil.copy(os.path.join(BASE, 'model.bin'), MODEL)

UA = {'User-Agent': 'Mozilla/5.0 (pizero web search)'}
def _get(url):
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=20).read()

WMO = {0:'快晴',1:'晴れ',2:'晴れ時々曇り',3:'曇り',45:'霧',48:'霧',51:'小雨',53:'雨',55:'雨',
       61:'小雨',63:'雨',65:'大雨',66:'みぞれ',67:'みぞれ',71:'小雪',73:'雪',75:'大雪',
       77:'雪',80:'にわか雨',81:'にわか雨',82:'激しいにわか雨',85:'にわか雪',86:'にわか雪',
       95:'雷雨',96:'雷雨',99:'雷雨'}
COORDS = {'札幌':(43.06,141.35),'仙台':(38.27,140.87),'東京':(35.68,139.69),'横浜':(35.44,139.64),
'名古屋':(35.18,136.91),'京都':(35.01,135.77),'大阪':(34.69,135.50),'神戸':(34.69,135.20),
'広島':(34.39,132.46),'福岡':(33.59,130.40),'那覇':(26.21,127.68),'新潟':(37.90,139.06),
'金沢':(36.56,136.66),'静岡':(34.98,138.38),'千葉':(35.61,140.12),'さいたま':(35.86,139.65),
'川崎':(35.53,139.70),'北九州':(33.88,130.88),'熊本':(32.79,130.74),'鹿児島':(31.56,130.56),
'長野':(36.65,138.18),'岐阜':(35.42,136.76),'岡山':(34.66,133.92),'松山':(33.84,132.77),
'高松':(34.34,134.04),'青森':(40.82,140.74),'盛岡':(39.70,141.15),'秋田':(39.72,140.10),
'山形':(38.24,140.36),'福島':(37.75,140.47),'水戸':(36.34,140.45),'宇都宮':(36.57,139.88),
'前橋':(36.39,139.06),'富山':(36.70,137.21),'福井':(36.07,136.22),'甲府':(35.66,138.57),
'津':(34.73,136.51),'大津':(35.00,135.86),'奈良':(34.69,135.83),'和歌山':(34.23,135.17),
'鳥取':(35.50,134.24),'松江':(35.47,133.05),'山口':(34.19,131.47),'徳島':(34.07,134.56),
'高知':(33.56,133.53),'佐賀':(33.25,130.30),'長崎':(32.75,129.87),'大分':(33.24,131.61),
'宮崎':(31.91,131.42)}
PLACES = ['札幌','仙台','東京','横浜','名古屋','京都','大阪','神戸','広島','福岡','那覇','新潟','金沢','静岡','千葉','さいたま','川崎','北九州','熊本','鹿児島','長野','岐阜','岡山','松山','高松','青森','盛岡','秋田','山形','福島','水戸','宇都宮','前橋','富山','福井','甲府','津','大津','奈良','和歌山','鳥取','松江','山口','徳島','高知','佐賀','長崎','大分','宮崎']

def weather(q):
    place = next((p for p in PLACES if p in q), '東京')
    lat, lon = COORDS.get(place, COORDS['東京'])
    fc = json.loads(_get(f"https://api.open-meteo.com/v1/forecast?latitude={lat}"
                         f"&longitude={lon}&current=temperature_2m,weather_code,wind_speed_10m"
                         "&daily=weather_code,temperature_2m_max,temperature_2m_min,precipitation_probability_max"
                         "&timezone=Asia%2FTokyo&forecast_days=3"))
    cur, d = fc['current'], fc['daily']
    lines = [f"本日の{place}の天気は{WMO.get(d['weather_code'][0],'-')}、"
             f"{d['temperature_2m_min'][0]}〜{d['temperature_2m_max'][0]}℃、"
             f"降水確率{d['precipitation_probability_max'][0]}%です。",
             f"現在: {WMO.get(cur['weather_code'],'-')} {cur['temperature_2m']}℃ 風速{cur['wind_speed_10m']}km/h"]
    for i, label in enumerate(['今日','明日','明後日']):
        lines.append(f"{label}: {WMO.get(d['weather_code'][i],'-')} "
                     f"{d['temperature_2m_min'][i]}〜{d['temperature_2m_max'][i]}℃ "
                     f"降水確率{d['precipitation_probability_max'][i]}%")
    lines.append('ほかに調べたい都市があればおっしゃってください。')
    return '\n'.join(lines)

def web_search(q):
    # Google News RSS search for news-like queries, DuckDuckGo HTML otherwise
    lines = []
    try:
        if q.strip() in ('今日のニュース', 'ニュース', '最新ニュース', '速報'):
            url = 'https://news.google.com/rss?hl=ja&gl=JP&ceid=JP:ja'
        else:
            url = ('https://news.google.com/rss/search?hl=ja&gl=JP&ceid=JP:ja&q='
                   + urllib.parse.quote(q))
        root = ET.fromstring(_get(url))
        for item in root.iter('item'):
            t = item.findtext('title')
            if t:
                lines.append('・' + t.strip())
            if len(lines) >= 8:
                break
    except Exception:
        pass
    if not lines:
        try:
            s = _get('https://html.duckduckgo.com/html/?q=' + urllib.parse.quote(q)).decode('utf-8','replace')
            for m in re.finditer(r'class="result__a"[^>]*>(.*?)</a>', s):
                lines.append('・' + html.unescape(re.sub(r'<[^>]+>', '', m.group(1))).strip())
                if len(lines) >= 8:
                    break
        except Exception:
            pass
    if not lines:
        return '検索結果が取得できませんでした。'
    return f'「{q}」の検索結果:\n' + '\n'.join(lines)

def x_trends_text():
    s = _get('https://trends24.in/japan/').decode('utf-8', 'replace')
    names = [html.unescape(n).strip() for n in re.findall(r'class=trend-link>([^<]+)</a>', s)[:20]]
    return 'X日本のトレンド:\n' + '、'.join(names)

class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass
    def _bytes(self, body, ctype):
        self.send_response(200)
        self.send_header('Content-Type', ctype)
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)
    def _json(self, obj, code=200):
        body = json.dumps(obj, ensure_ascii=False).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        q = urllib.parse.parse_qs(u.query).get('q', [''])[0][:200]
        try:
            if u.path == '/weather':
                place = urllib.parse.parse_qs(u.query).get('place', [''])[0][:20]
                return self._json({'text': weather(place + ' ' + q if place else q)})
            if u.path == '/search':
                return self._json({'text': web_search(q)})
            if u.path == '/trends':
                return self._json({'text': x_trends_text()})
            if u.path == '/media/character-image':
                import sqlite3, json as _j
                c = sqlite3.connect(self_memory.DB)
                row = c.execute("SELECT doc FROM character WHERE name='pizero-mascot'").fetchone()
                c.close()
                doc = _j.loads(row[0]) if row else {}
                # enrich doc from normalized tensors (index -> doc trace)
                png, _params = character_condition.conditioned_image(doc)
                return self._bytes(png, 'image/png')
            if u.path == '/object_exists':
                import sqlite3
                c = sqlite3.connect(self_memory.DB)
                c.execute("CREATE TABLE IF NOT EXISTS object_json(name TEXT PRIMARY KEY, doc TEXT)")
                row = c.execute("SELECT name FROM object_json WHERE name=?", (q,)).fetchone()
                c.close()
                return self._json({'exists': bool(row), 'name': q})
            if u.path == '/media/image':
                # Stored abstract JSON objects take priority (e.g. 像の絵 -> object_json 像).
                try:
                    import sqlite3
                    c = sqlite3.connect(self_memory.DB)
                    # Query only the needed row: names first, then one doc.
                    names = [r[0] for r in c.execute("SELECT name FROM object_json")]
                    hit = next((n for n in names if n and n in (q or '')), None)
                    if hit:
                        doc_text = c.execute(
                            "SELECT doc FROM object_json WHERE name=?", (hit,)).fetchone()[0]
                        doc = json.loads(doc_text)
                        c.close()
                        return self._bytes(media_gen.render_scene_graph(doc), 'image/png')
                    c.close()
                except Exception:
                    pass
                return self._bytes(media_gen.illustration_png(q or 'pizero') or media_gen.image_png(q or 'pizero'), 'image/png')
            if u.path == '/media/music':
                return self._bytes(media_gen.music_wav(q or 'pizero'), 'audio/wav')
            if u.path == '/media/video':
                import tempfile
                with tempfile.TemporaryDirectory() as td:
                    for i, frame in enumerate(media_gen.frames_ppm(q or 'pizero')):
                        open(f'{td}/{i:03d}.ppm', 'wb').write(frame)
                    out = subprocess.run(
                        ['ffmpeg', '-y', '-framerate', '8', '-i', f'{td}/%03d.ppm',
                         '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-movflags',
                         'frag_keyframe+empty_moov', '-f', 'mp4', 'pipe:1'],
                        capture_output=True, timeout=120)
                    return self._bytes(out.stdout, 'video/mp4')
            if u.path == '/tts':
                # Open JTalk: Japanese prosody (accent phrases) from NAIST dictionary.
                # Female voice tohoku-f01 if present, else nitech atr503.
                import glob as _g, tempfile as _tf, os as _os
                voices = _g.glob('/usr/share/hts-voice/tohoku-f01/*neutral*.htsvoice') or _g.glob('/usr/share/hts-voice/tohoku-f01/*.htsvoice') or \
                    ['/usr/share/hts-voice/nitech-jp-atr503-m001/nitech_jp_atr503_m001.htsvoice']
                with _tf.NamedTemporaryFile(suffix='.wav', delete=False) as tf:
                    wav_path = tf.name
                try:
                    # Prosody: yofukashi F0 268Hz, pause 0.248s.
                    # -jf raises log-F0 variance (intonation), -fm shifts pitch.
                    # Sentence-final punctuation modulates pitch per sentence.
                    import re as _re, wave as _wave, io as _io
                    sents=[x for x in _re.split(r'(?<=[。！？!?])', q[:300]) if x.strip()] or [q[:300]]
                    frames=b''; params=None
                    for sent in sents:
                        fm='1.2' if sent.rstrip().endswith(('！','!')) else \
                           '0.8' if sent.rstrip().endswith(('？','?')) else '0.3'
                        subprocess.run(['open_jtalk','-x','/var/lib/mecab/dic/open-jtalk/naist-jdic',
                                        '-m',voices[0],'-r','0.92','-fm',fm,'-jf','1.6',
                                        '-ow',wav_path],
                                       input=sent.encode(),capture_output=True,timeout=60)
                        with _wave.open(wav_path,'rb') as w:
                            params=w.getparams(); frames+=w.readframes(w.getnframes())
                        # yofukashi pause 0.248s between sentences
                        if params:
                            frames+=b'\x00\x00'*int(params.framerate*0.248)*params.nchannels
                    buf=_io.BytesIO()
                    with _wave.open(buf,'wb') as w:
                        w.setparams(params); w.writeframes(frames)
                    data=buf.getvalue()
                except Exception:
                    out = subprocess.run(['espeak-ng', '-v', 'ja', '--stdout', q[:200]],
                                         capture_output=True, timeout=60)
                    data = out.stdout
                finally:
                    try: _os.unlink(wav_path)
                    except Exception: pass
                return self._bytes(data, 'audio/wav')
            if u.path == '/scene/search':
                qs = urllib.parse.parse_qs(u.query)
                return self._json({'objects': self_memory.search_objects(
                    qs.get('kind',[''])[0][:50],
                    float(qs.get('min_conf',['0'])[0]))})
            if u.path == '/scene/near':
                qs = urllib.parse.parse_qs(u.query)
                return self._json({'objects': self_memory.near_objects(
                    float(qs.get('x',['0'])[0]), float(qs.get('y',['0'])[0]),
                    float(qs.get('z',['0'])[0]), float(qs.get('r',['1'])[0]))})
            if u.path == '/memory/context':
                return self._json(self_memory.context(q=q))
            if u.path == '/rules':
                import sqlite3
                c = sqlite3.connect(self_memory.DB)
                c.execute("CREATE TABLE IF NOT EXISTS reply_rules(pattern TEXT PRIMARY KEY, reply TEXT, priority INTEGER DEFAULT 0)")
                seed = [
                    ('なぜはるか|なぜハルカ|名前の由来', 'ハルシネーションが多いから、ハルカと名付けてもらいました。', 10),
                    ('あなたの名前|名前を教えて|自己紹介', 'ハルカです。ラズパイZero 2の中で動いている小型AIです。よろしくお願いします。', 9),
                    ('宇宙人', '宇宙人がいるかどうかは、まだ分かっていません。見つかったら教えてくださいね。', 5),
                    ('疲れました|つかれました', 'お疲れさまでした。少し休みましょう。', 5),
                ]
                c.executemany("INSERT OR IGNORE INTO reply_rules VALUES(?,?,?)", seed)
                c.execute("CREATE TABLE IF NOT EXISTS persona(attr TEXT PRIMARY KEY, value TEXT)")
                # Registration: 登録：あなたの目の色はネイビーブルーです。
                mreg = re.match(r'\s*(?:DB登録|登録)[:：]?\s*(?:あなたは|ハルカは|私は)(.+?)が(好き|嫌い)(?:です|だ)?[。．.]?\s*$', q)
                if mreg:
                    attr = '好きなこと' if mreg.group(2) == '好き' else '嫌いなこと'
                    val = mreg.group(1).strip()
                    old = c.execute("SELECT value FROM persona WHERE attr=?", (attr,)).fetchone()
                    c.execute("INSERT OR REPLACE INTO persona VALUES(?,?)", (attr, val))
                    try:
                        c.execute("INSERT INTO persona_history(node_id,key,old_value,new_value,version,changed_at) VALUES(NULL,?,?,?,COALESCE((SELECT MAX(version) FROM persona_history WHERE key=?),0)+1,datetime('now','localtime'))", (attr, old[0] if old else None, val, attr))
                    except Exception:
                        pass
                    c.commit(); c.close()
                    return self._json({'reply': '登録しました。私の' + attr + 'は' + val + 'です。', 'pattern': '登録'})
                mreg = re.match(r'\s*(?:DB登録|登録)[:：]?\s*(?:あなたの|ハルカの|私の)?(.+?)は(.+?)(?:です|だ)?[。．.]?\s*$', q)
                if mreg:
                    attr, val = mreg.group(1).strip(), mreg.group(2).strip()
                    c.execute("INSERT OR REPLACE INTO persona VALUES(?,?)", (attr, val))
                    c.commit(); c.close()
                    return self._json({'reply': '登録しました。私の' + attr + 'は' + val + 'です。', 'pattern': '登録'})
                # Persona query: 目の色は？ / あなたの目の色を教えて
                persona = dict(c.execute("SELECT attr,value FROM persona"))
                if '好きなこと' in q and '嫌いなこと' in q:
                    parts = []
                    if '好きなこと' in persona: parts.append('好きなことは' + persona['好きなこと'])
                    if '嫌いなこと' in persona: parts.append('嫌いなことは' + persona['嫌いなこと'])
                    if parts:
                        c.close()
                        return self._json({'reply': '私の' + '、'.join(parts) + 'です。', 'pattern': 'persona:好き嫌い'})
                for attr, val in persona.items():
                    if attr in q and re.search(r'教えて|何|なん|ですか|は[？?]|色', q):
                        c.close()
                        return self._json({'reply': '私の' + attr + 'は' + val + 'です。', 'pattern': 'persona:' + attr})
                c.commit()
                rows = list(c.execute("SELECT pattern,reply,priority FROM reply_rules ORDER BY priority DESC"))
                for pat, reply, _p in rows:
                    if re.search(pat, q):
                        c.close()
                        return self._json({'reply': reply, 'pattern': pat})
                # Fuzzy fallback: keyword overlap between pattern alternatives and query.
                def keywords(s):
                    s = re.sub(r'[？?。．.、,！!]', '', s)
                    parts = re.split(r'は|が|を|に|の|です|ですか|教えて|ください|について', s)
                    return [p for p in parts if len(p) >= 2 and p not in ('あなた', 'ハルカ', '私')]
                qk = keywords(q)
                best, best_score = None, 0
                for pat, reply, _p in rows:
                    for alt in pat.split('|'):
                        score = sum(1 for k in keywords(alt) if k in q or any(k in w or w in k for w in qk))
                        if score > best_score:
                            best, best_score = (pat, reply), score
                if best and best_score >= 2 and any(len(k) >= 3 for k in qk):
                    c.close()
                    return self._json({'reply': best[1], 'pattern': 'fuzzy:' + best[0]})
                c.close()
                return self._json({'reply': None})
        except Exception as e:
            return self._json({'error': str(e)}, 502)
        return self._json({'error': 'not found'}, 404)
    def do_POST(self):
        try:
            length = min(int(self.headers.get('Content-Length', 0)), 8000000)
            req = json.loads(self.rfile.read(length) or b'{}')
        except Exception as e:
            return self._json({'error': str(e)}, 400)
        if self.path == '/object_image_url':
            url = str(req.get('url', ''))[:1000]
            if not url.startswith(('http://', 'https://')):
                return self._json({'error': 'url required'}, 400)
            import urllib.request, urllib.error, base64, time
            raw = None
            for attempt in range(4):
                try:
                    rq = urllib.request.Request(url, headers={
                        'User-Agent': 'PizeroScatter/1.0 (personal learning project)'})
                    raw = urllib.request.urlopen(rq, timeout=20).read(8000000)
                    break
                except urllib.error.HTTPError as e:
                    if e.code == 429 and attempt < 3:
                        time.sleep(2 ** attempt * 3)
                        continue
                    return self._json({'error': str(e)}, 502)
                except Exception as e:
                    return self._json({'error': str(e)}, 502)
            return self._json({'data': base64.b64encode(raw).decode()})
        if self.path == '/object_forget':
            name = str(req.get('name', ''))[:100]
            import sqlite3
            c = sqlite3.connect(self_memory.DB)
            cur = c.execute("DELETE FROM object_json WHERE name=? OR name LIKE ?",
                            (name, name + '%'))
            c.commit(); c.close()
            return self._json({'ok': True, 'deleted': cur.rowcount, 'name': name})
        if self.path == '/object_json':
            name = str(req.get('name', ''))[:100] or 'object'
            doc = req.get('doc') or {}
            import sqlite3
            c = sqlite3.connect(self_memory.DB)
            c.execute("CREATE TABLE IF NOT EXISTS object_json(name TEXT PRIMARY KEY, doc TEXT)")
            # Repeated memorization grows the tree as variants; poses are not averaged.
            row = c.execute("SELECT doc FROM object_json WHERE name=?", (name,)).fetchone()
            samples = 1
            variants = []
            if row:
                old = json.loads(row[0])
                samples = int(old.get('Meta', {}).get('Samples', 1)) + 1
                variants = old.get('Variants', [])
                # Keep the previous representative as a variant (capped).
                variants.append({'SceneGraph': [n for n in old.get('SceneGraph', [])
                                                if n.get('role') == 'cell']})
                variants = variants[-3:]
            doc['Variants'] = variants
            doc.setdefault('Meta', {})['Samples'] = samples
            doc['Meta']['Resolution'] = doc.get('Meta', {}).get('Grid', 16)
            c.execute("INSERT OR REPLACE INTO object_json VALUES(?,?)",
                      (name, json.dumps(doc, ensure_ascii=False)))
            c.commit(); c.close()
            return self._json({'ok': True, 'name': name, 'nodes': len(doc.get('SceneGraph', [])),
                               'samples': samples, 'resolution': doc['Meta']['Resolution']})
        if self.path == '/generate':
            prompt = str(req.get('prompt', ''))[:200]
            if req.get('model') == 'v02':
                out = subprocess.run([os.path.join(BASE, 'infer-v02'),
                                      os.path.join(BASE, 'model-v02.bin'), prompt, '240', '0.7'],
                                     capture_output=True, timeout=60,
                                     env={**os.environ, 'OMP_NUM_THREADS': '2'})
                return self._json({'text': out.stdout.decode('utf-8', 'replace'),
                                   'stats': out.stderr.decode('utf-8', 'replace').strip()})
            model = os.path.join(BASE, 'model-pc.bin') if req.get('model') == 'pc' else MODEL
            out = subprocess.run([os.path.join(BASE, 'infer'), model, prompt, '180', '0.7'],
                                 capture_output=True, timeout=60)
            return self._json({'text': out.stdout.decode('utf-8', 'replace'),
                               'stats': out.stderr.decode('utf-8', 'replace').strip()})
        if self.path == '/train':
            text = str(req.get('text', ''))[:20000]
            steps = max(1, min(int(req.get('steps', 300)), 2000))
            if len(text.encode()) < 12:
                return self._json({'error': 'text too short'}, 400)
            # repeat short teachings so BPTT windows see them often
            corpus = (text + '\n') * max(1, 3000 // max(1, len(text.encode())))
            path = os.path.join(BASE, 'teach-user.txt')
            open(path, 'w', encoding='utf-8').write(corpus)
            out = subprocess.run([os.path.join(BASE, 'train'), MODEL, path,
                                  str(steps), '0.003', MODEL],
                                 capture_output=True, timeout=300)
            return self._json({'log': out.stdout.decode('utf-8', 'replace')})

        if self.path == '/learn_url':
            url = str(req.get('url',''))[:500]
            if not url.startswith(('http://','https://')):
                return self._json({'error':'url required'},400)
            try:
                import urllib.request, re, html as htmlmod
                raw = urllib.request.urlopen(url, timeout=20).read(2000000)
                text = raw.decode('utf-8','replace')
                text = re.sub(r'<script.*?</script>|<style.*?</style>','',text,flags=re.S|re.I)
                text = htmlmod.unescape(re.sub(r'<[^>]+>',' ',text))
                text = re.sub(r'\s+',' ',text).strip()[:100000]
            except Exception as e:
                return self._json({'error':str(e)},502)
            if len(text.encode()) < 100:
                return self._json({'error':'text too short','chars':len(text)},400)
            path = os.path.join(BASE,'learn-url.txt')
            open(path,'w',encoding='utf-8').write(text)
            # background auxiliary learning (CPU, low priority)
            subprocess.Popen(['nice','-n','10',os.path.join(BASE,'train'),MODEL,path,'300','0.001',MODEL],
                             stdout=open(os.path.join(BASE,'learn-url.log'),'w'),
                             stderr=subprocess.STDOUT)
            return self._json({'ok':True,'chars':len(text),'note':'background learning started'})
        if self.path == '/scene/record':
            sid = self_memory.record_scene(
                str(req.get('name',''))[:100], str(req.get('place',''))[:100],
                req.get('objects', [])[:500], req.get('relations', [])[:500],
                req.get('doc'), float(req.get('confidence', 1.0)))
            return self._json({'ok': True, 'scene_id': sid})
        if self.path == '/memory/remember':
            self_memory.remember(str(req.get('role','user')), str(req.get('content','')))
            return self._json({'ok': True, 'db_bytes': self_memory.db_size()})
        if self.path == '/character/act':
            return self._json(character_engine.act(
                str(req.get('text',''))[:2000], str(req.get('user_text',''))[:500]))
        if self.path == '/reset':
            shutil.copy(os.path.join(BASE, 'model.bin'), MODEL)
            return self._json({'ok': True})
        return self._json({'error': 'not found'}, 404)

ThreadingHTTPServer(('127.0.0.1', 8082), Handler).serve_forever()
