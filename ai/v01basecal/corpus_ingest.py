#!/usr/bin/env python3
"""Register corpus assets (text/music/video/image) in hybrid DB.
Quota: 40GB tracked in corpus_quota; ingestion stops beyond quota."""
import os, hashlib, sqlite3, time, json
BASE = os.path.expanduser('~/scatter-lm')
DB = os.path.join(BASE, 'self.db')

def register(kind, title, source, path, doc=None):
    if not os.path.exists(path):
        return None
    size = os.path.getsize(path)
    c = sqlite3.connect(DB)
    max_b, used = c.execute('SELECT max_bytes,used_bytes FROM corpus_quota WHERE id=1').fetchone()
    if used + size > max_b:
        c.close()
        print(f'quota exceeded, skip {title}')
        return None
    h = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    if c.execute('SELECT id FROM media_asset WHERE sha256=?', (h,)).fetchone():
        c.close(); return None
    cur = c.execute(
        'INSERT INTO media_asset(kind,title,source,path,bytes,sha256,doc,created) VALUES(?,?,?,?,?,?,?,?)',
        (kind, title, source, path, size, h, json.dumps(doc or {}, ensure_ascii=False), time.time()))
    c.execute('UPDATE corpus_quota SET used_bytes=used_bytes+? WHERE id=1', (size,))
    c.commit(); c.close()
    print(f'registered {kind} {title} {size} bytes')
    return cur.lastrowid

if __name__ == '__main__':
    for kind, title, path in [
        ('text', 'news/X topics', os.path.join(BASE, 'topics.txt')),
        ('text', 'template corpus', os.path.join(BASE, 'corpus.txt')),
    ]:
        register(kind, title, 'local', path)
    c = sqlite3.connect(DB)
    print('quota', c.execute('SELECT max_bytes,used_bytes FROM corpus_quota').fetchone())
    print('assets', c.execute('SELECT kind,COUNT(*),SUM(bytes) FROM media_asset GROUP BY kind').fetchall())
