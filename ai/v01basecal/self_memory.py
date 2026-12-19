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
    c.execute('INSERT INTO episodes(role,content,created) VALUES(?,?,?)',
              (role, content, time.time()))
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

def context(limit_episodes=0):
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
    if facts:
        lines.append('覚えていること: ' + ' / '.join(facts[:5]))
    if eps:
        lines.append('最近の会話: ' + ' | '.join(
            f"{'ユーザー' if r=='user' else '私'}: {t[:60]}" for r, t in eps))
    return {'context': '\n'.join(lines), 'self': kv,
            'db_bytes': db_size(), 'max_bytes': MAX_BYTES}

if __name__ == '__main__':
    seed()
    print(context())
