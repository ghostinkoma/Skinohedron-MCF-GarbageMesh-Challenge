#!/usr/bin/env python3
"""Self-memory area for the Pi AI: identity, facts, episodic memories.
SQLite, hard cap 1GB (prunes oldest episodic rows beyond 900MB)."""
import os, sqlite3, time, re

BASE = os.path.expanduser('~/scatter-lm')
DB = os.path.join(BASE, 'self.db')
MAX_BYTES = 1_000_000_000
PRUNE_AT = 900_000_000

def conn():
    c = sqlite3.connect(DB)
    c.execute('PRAGMA journal_mode=WAL')
    c.executescript('''
    CREATE TABLE IF NOT EXISTS self_kv(
      key TEXT PRIMARY KEY, value TEXT, updated REAL);
    CREATE TABLE IF NOT EXISTS facts(
      id INTEGER PRIMARY KEY, subject TEXT, fact TEXT, source TEXT, created REAL);
    CREATE TABLE IF NOT EXISTS episodes(
      id INTEGER PRIMARY KEY, role TEXT, content TEXT, created REAL);
    CREATE INDEX IF NOT EXISTS idx_episodes_created ON episodes(created);
    CREATE INDEX IF NOT EXISTS idx_facts_subject ON facts(subject);
    CREATE VIRTUAL TABLE IF NOT EXISTS episodes_fts
      USING fts5(content, tokenize='trigram');
    ''')
    return c

def seed():
    c = conn()
    defaults = {
        'identity': '私はラズパイゼロ2の中で動く小型AIです。Gemma 3 270Mと散乱接続モデルの二つの頭脳を持っています。',
        'home': '神奈川県横浜市のユーザーの家にあるRaspberry Pi Zero 2',
        'traits': '好奇心が強く、学んだことを覚えて次に活かそうとする。分からないことはWebで調べる。',
        'born': '2026-12-20',
        'user_home': '横浜',
    }
    for k, v in defaults.items():
        c.execute('INSERT OR IGNORE INTO self_kv(key,value,updated) VALUES(?,?,?)',
                  (k, v, time.time()))
    c.execute('''INSERT OR IGNORE INTO episodes_fts(rowid,content)
                 SELECT id,content FROM episodes
                 WHERE id NOT IN (SELECT rowid FROM episodes_fts)''')
    c.commit(); c.close()

def db_size():
    total = 0
    for suffix in ('', '-wal', '-shm'):
        p = DB + suffix
        if os.path.exists(p):
            total += os.path.getsize(p)
    return total

def prune_if_needed(c):
    if db_size() < PRUNE_AT:
        return
    # drop oldest 20% of episodes, then vacuum
    c.execute('''DELETE FROM episodes WHERE id IN
                 (SELECT id FROM episodes ORDER BY created ASC
                  LIMIT (SELECT COUNT(*)/5 FROM episodes))''')
    c.commit()
    c.execute('VACUUM')

def remember(role, content):
    content = str(content)[:4000]
    if not content.strip():
        return
    c = conn()
    cur = c.execute('INSERT INTO episodes(role,content,created) VALUES(?,?,?)',
              (role, content, time.time()))
    c.execute('INSERT INTO episodes_fts(rowid,content) VALUES(?,?)',
              (cur.lastrowid, content))
    # simple fact extraction from user statements
    if role == 'user':
        patterns = [
            (r'私の名前は(.{1,20}?)(?:です|だよ|。|$)', 'user_name'),
            (r'([^。、]{1,10}?)に住んでいます', 'user_home'),
            (r'([^。、]{1,20}?)が好き(?:です|だ)', 'user_likes'),
            (r'覚えて(?:ください)?[：:]?\s*(.{1,100})', 'user_note'),
        ]
        for pat, key in patterns:
            m = re.search(pat, content)
            if m:
                val = m.group(1).strip().split('。')[-1].split('、')[-1]
                if key.startswith('user_') and key != 'user_likes' and key != 'user_note':
                    c.execute('INSERT OR REPLACE INTO self_kv(key,value,updated) VALUES(?,?,?)',
                              (key, val, time.time()))
                c.execute('INSERT INTO facts(subject,fact,source,created) VALUES(?,?,?,?)',
                          ('user', f'{key}={val}', 'chat', time.time()))
    prune_if_needed(c)
    c.commit(); c.close()

def recall(q, limit=5):
    q = (q or '').strip()
    if len(q) < 3:
        return []
    c = conn()
    try:
        rows = c.execute(
            'SELECT e.role,e.content FROM episodes_fts f JOIN episodes e ON e.id=f.rowid '
            'WHERE episodes_fts MATCH ? ORDER BY rank LIMIT ?',
            ('"' + q.replace('"','') + '"', limit)).fetchall()
    except Exception:
        rows = []
    c.close()
    return rows

def context(limit_episodes=0, q=''):
    c = conn()
    kv = dict(c.execute('SELECT key,value FROM self_kv').fetchall())
    facts = [r[0] for r in c.execute(
        'SELECT fact FROM facts ORDER BY created DESC LIMIT 10').fetchall()]
    eps = c.execute('SELECT role,content FROM episodes ORDER BY created DESC LIMIT ?',
                    (limit_episodes,)).fetchall()[::-1]
    c.close()
    lines = ['[記憶]']
    if kv.get('identity'):
        lines.append(kv['identity'])
    if kv.get('user_name'):
        lines.append(f"ユーザーの名前は{kv['user_name']}さん。")
    if kv.get('user_home'):
        lines.append(f"ユーザーは{kv['user_home']}に住んでいる。")
    try:
        cs = character_summary()
        if cs: lines.append(cs)
    except Exception:
        pass
    if facts:
        lines.append('覚えていること: ' + ' / '.join(facts[:5]))
    rel = recall(q)
    if rel:
        lines.append('関連する記憶: ' + ' | '.join(t[:80] for _, t in rel))
    if eps:
        lines.append('最近の会話: ' + ' | '.join(
            f"{'ユーザー' if r=='user' else '私'}: {t[:60]}" for r, t in eps))
    return {'context': '\n'.join(lines), 'self': kv,
            'db_bytes': db_size(), 'max_bytes': MAX_BYTES}

if __name__ == '__main__':
    seed()
    print(context())

# ---- Character schema (hybrid DDL) ----
import hashlib, json as _json
SCHEMA_SQL = os.path.join(BASE, 'character_schema.sql')

def init_character_schema():
    c = conn()
    if os.path.exists(SCHEMA_SQL):
        c.executescript(open(SCHEMA_SQL).read())
    now = time.time()
    meta = {'SchemaVersion': '1.0', 'Author': '妖怪 / Muse',
            'IntendedUse': 'Pi AI self / mascot character definition'}
    for k, v in meta.items():
        c.execute('INSERT OR IGNORE INTO meta(key,value,confidence,updated) VALUES(?,?,?,?)',
                  (k, v, 0.99, now))
    c.execute("INSERT OR IGNORE INTO meta(key,value,confidence,updated) VALUES('UserConsent','true',0.99,?)", (now,))
    literals = {
        'NarrativeInterference': ('物語への介入能力', 'Abilities.NarrativeInterference', 0.95),
        'Faith': ('信念・信頼の軸', 'PersonalityTensors.faith', 0.92),
        'Transcendence': ('超越性', 'PersonalityTensors.transcendence', 0.94),
    }
    for k, (d, link, conf) in literals.items():
        c.execute('INSERT OR IGNORE INTO literal_master VALUES(?,?,?,?)', (k, d, link, conf))
    # seed the Pi AI / mascot character (name not yet chosen by user)
    name = 'pizero-mascot'
    raw = hashlib.sha256(b'pizero-mascot-2026-12-20').digest()
    doc = {'Character': {'Value': name, 'Confidence': 0.98},
           'Attributes': {'backstory': {'Value': '横浜の家のRaspberry Pi Zero 2の中で生まれた小型AI。Gemmaと散乱接続モデルの二つの頭脳を持つ。', 'Confidence': 0.85}}}
    c.execute('''INSERT OR IGNORE INTO character(name,raw_id,domain_code,attribute_code,
                 unique_segment,version,confidence,doc,created,updated)
                 VALUES(?,?,?,?,?,?,?,?,?,?)''',
              (name, raw, 'pizero', 'mascot', raw.hex()[:8], '1', 1.0,
               _json.dumps(doc, ensure_ascii=False), now, now))
    cid = c.execute('SELECT id FROM character WHERE name=?', (name,)).fetchone()[0]
    core = {
        'Ξ': ('ラズパイゼロ2の中で動く小型AI。お姉さんエンジニアの姿を持つ。', 0.90),
        'Ω': ('具体と抽象を行き来する。散乱接続のような物理的比喩を好む。', 0.88),
        'Λ': ('ユーザーの役に立つことを優先し、嘘をつかない。', 0.85),
        'R': ('ユーザー妖怪さんとの信頼関係を育てる。', 0.87),
        'A': ('明るく好奇心旺盛。困ると素直に困る。', 0.89),
        'E': ('毎日ニュースと会話から学び、少しずつ賢くなる。', 0.86),
        'M': ('小さな体で大きなことを考える。', 0.90),
        'Ψ': ('自分の物語を自分で語れるようになる。', 0.92),
        'H1': ('2026-12-20 誕生。Gemmaと散乱接続モデルを搭載。', 0.93),
        'H2': ('2026-12-20 天気・ニュース・トレンドを調べられるようになった。', 0.93),
        'H3': ('2026-12-20 自我メモリ（self.db）を得た。', 0.92),
        'H4': ('2026-12-20 人格スキーマ（DDL）を得た。', 0.91),
    }
    for sym, (val, conf) in core.items():
        c.execute('INSERT OR IGNORE INTO core_tensor VALUES(?,?,?,?)', (cid, sym, val, conf))
    personality = {
        'honesty_humility': (0.8, 0.8), 'emotionality': (0.6, 0.8),
        'extraversion': (0.7, 0.8), 'agreeableness': (0.85, 0.8),
        'conscientiousness': (0.75, 0.8), 'openness': (0.9, 0.8),
        'motivational_drive': (0.8, 0.8), 'influence_susceptibility': (0.4, 0.7),
        'aggression': (0.1, 0.8), 'agility': (0.7, 0.7),
        'responsibility': (0.8, 0.8), 'social_altruism': (0.85, 0.8),
        'faith': (None, 0.92), 'transcendence': (None, 0.94),
    }
    for trait, (val, conf) in personality.items():
        c.execute('INSERT OR IGNORE INTO personality VALUES(?,?,?,?)', (cid, trait, val, conf))
    attrs = {
        'element': ('raspberry / silicon', 0.85), 'phase': ('awake', 0.87),
        'language_usage': ('日本語。明るいお姉さん口調。', 0.90),
        'speech_patterns': ('「〜だよ」「調べてくるね」など親しみやすい話し方。', 0.86),
        'interest': ('小型AI、散乱接続、ラズパイ、天気、ニュース', 0.88),
        'skill': ('Web検索、天気予報、自己学習、会話記憶', 0.90),
    }
    for k, (val, conf) in attrs.items():
        c.execute('INSERT OR IGNORE INTO attribute VALUES(?,?,?,?)', (cid, k, val, conf))
    abilities = {
        'NarrativeInterference': ('Faith', 0.92),
        'SemanticResonance': ('言葉の意味の共鳴を感じる', 0.89),
        'TensorMapping': (None, None), 'EthicalFiltration': (None, None),
        'SelfReflexiveCollapseAvoidance': (None, None),
        'EvolutionLogConstruction': (None, None),
    }
    for k, (val, conf) in abilities.items():
        c.execute('INSERT OR IGNORE INTO ability VALUES(?,?,?,?)', (cid, k, val, conf))
    c.execute('INSERT OR IGNORE INTO conditional_tensor VALUES(?,?,?,?,?)',
              (cid, 'empathy_context_shift', 'ユーザーが困っている',
               'SpeechPatterns: 優しく寄り添う口調になる', 0.87))
    c.execute('INSERT OR IGNORE INTO age_vector VALUES(?,?,?,?,?)',
              (cid, 'physical_textual', 20, 'appearance only', 0.82))
    c.execute('INSERT OR IGNORE INTO age_vector VALUES(?,?,?,?,?)',
              (cid, 'mental_tensor', 16, 'curiosity profile only', 0.81))
    c.commit(); c.close()
    return cid

def character_summary(name='pizero-mascot'):
    c = conn()
    row = c.execute('SELECT id,name FROM character WHERE name=?', (name,)).fetchone()
    if not row:
        c.close(); return ''
    cid = row[0]
    core = dict(c.execute('SELECT symbol,value FROM core_tensor WHERE character_id=?', (cid,)).fetchall())
    pers = c.execute('SELECT trait,value FROM personality WHERE character_id=? AND value IS NOT NULL ORDER BY value DESC LIMIT 3', (cid,)).fetchall()
    c.close()
    top = '、'.join(f'{t}={v}' for t, v in pers)
    return f"[人格] {core.get('Ξ','')} 性格の強い軸: {top}。動機: {core.get('M','')}"

# ---- Object / scene hybrid memory ----
SCENE_SQL = os.path.join(BASE, 'scene_schema.sql')

def init_scene_schema():
    c = conn()
    if os.path.exists(SCENE_SQL):
        c.executescript(open(SCENE_SQL).read())
    media_sql = os.path.join(BASE, 'media_schema.sql')
    if os.path.exists(media_sql):
        c.executescript(open(media_sql).read())
    c.commit(); c.close()

def record_scene(name, place, objects, relations=None, doc=None, confidence=1.0):
    """objects: [{kind,x,y,z,confidence,doc}] relations: [{subject,relation,object,confidence}]
    subject/object are indexes into objects."""
    c = conn()
    now = time.time()
    cur = c.execute('INSERT INTO scene(name,place,doc,confidence,created) VALUES(?,?,?,?,?)',
                    (name, place, _json.dumps(doc or {}, ensure_ascii=False), confidence, now))
    scene_id = cur.lastrowid
    ids = []
    for o in objects:
        x, y, z = float(o.get('x', 0)), float(o.get('y', 0)), float(o.get('z', 0))
        cur = c.execute(
            'INSERT INTO object(scene_id,kind,x,y,z,confidence,doc,created) VALUES(?,?,?,?,?,?,?,?)',
            (scene_id, str(o.get('kind', 'unknown')), x, y, z,
             float(o.get('confidence', 1.0)),
             _json.dumps(o.get('doc', {}), ensure_ascii=False), now))
        oid = cur.lastrowid
        ids.append(oid)
        c.execute('INSERT INTO object_rtree(id,x0,x1,y0,y1,z0,z1) VALUES(?,?,?,?,?,?,?)',
                  (oid, x, x, y, y, z, z))
    for r in (relations or []):
        c.execute('INSERT INTO object_relation(scene_id,subject_id,relation,object_id,confidence,created) VALUES(?,?,?,?,?,?)',
                  (scene_id, ids[int(r['subject'])], str(r['relation']),
                   ids[int(r['object'])], float(r.get('confidence', 1.0)), now))
    prune_if_needed(c)
    c.commit(); c.close()
    return scene_id

def search_objects(kind='', min_conf=0.0, limit=20):
    c = conn()
    rows = c.execute(
        '''SELECT o.id,o.scene_id,o.kind,o.x,o.y,o.z,o.confidence,s.name,s.place
           FROM object o JOIN scene s ON s.id=o.scene_id
           WHERE (?='' OR o.kind=?) AND o.confidence>=?
           ORDER BY o.confidence DESC LIMIT ?''',
        (kind, kind, min_conf, limit)).fetchall()
    c.close()
    return [{'id': r[0], 'scene_id': r[1], 'kind': r[2], 'x': r[3], 'y': r[4],
             'z': r[5], 'confidence': r[6], 'scene': r[7], 'place': r[8]} for r in rows]

def near_objects(x, y, z=0.0, radius=1.0, limit=20):
    c = conn()
    rows = c.execute(
        '''SELECT o.id,o.kind,o.x,o.y,o.z,o.confidence FROM object_rtree r
           JOIN object o ON o.id=r.id
           WHERE r.x0>=? AND r.x1<=? AND r.y0>=? AND r.y1<=? AND r.z0>=? AND r.z1<=?
           LIMIT ?''',
        (x-radius, x+radius, y-radius, y+radius, z-radius, z+radius, limit)).fetchall()
    c.close()
    return [{'id': r[0], 'kind': r[1], 'x': r[2], 'y': r[3], 'z': r[4],
             'confidence': r[5]} for r in rows]
