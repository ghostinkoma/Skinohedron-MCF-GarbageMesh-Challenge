#!/usr/bin/env python3
"""Fetch up to N Aozora Bunko works (新字新仮名) as training corpus.
Resumable: cached works in corpus/raw/ are skipped.
Usage: python fetch_corpus.py [count=300]"""
import urllib.request, re, html, os, sys, io, zipfile, csv, time

COUNT = int(sys.argv[1]) if len(sys.argv) > 1 else 300
os.makedirs('corpus/raw', exist_ok=True)
UA = {'User-Agent': 'Mozilla/5.0 (scatter-lm corpus fetcher)'}

def get(url):
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=60).read()

print('downloading catalog...')
raw = get('https://www.aozora.gr.jp/index_pages/list_person_all_extended_utf8.zip')
zf = zipfile.ZipFile(io.BytesIO(raw))
name = [n for n in zf.namelist() if n.endswith('.csv')][0]
text = zf.read(name).decode('utf-8-sig', 'replace')
rows = list(csv.DictReader(io.StringIO(text)))
print('catalog rows', len(rows), 'columns', list(rows[0].keys())[:8])

def pick(row, *keys):
    for k in keys:
        for col in row:
            if k in col and row[col]:
                return row[col]
    return ''

works = []
for row in rows:
    url = pick(row, 'XHTML/HTMLファイルURL', 'htmlファイルURL', 'ファイルURL')
    kana = pick(row, '文字遣い種別')
    if url and url.endswith('.html') and ('新字新仮名' in kana or not kana):
        works.append((pick(row, '作品名'), url))
# prefer longer works first is unknown; keep catalog order, dedupe
seen = set(); uniq = []
for t, u in works:
    if u not in seen:
        seen.add(u); uniq.append((t, u))
print('candidate works', len(uniq))

def clean(s):
    m = re.search(r'<div class="main_text">(.*?)<div class="bibliographical_information">', s, re.S)
    body = m.group(1) if m else s
    body = re.sub(r'<rt>.*?</rt>', '', body, flags=re.S)
    body = re.sub(r'<rp>.*?</rp>', '', body, flags=re.S)
    body = re.sub(r'<br\s*/?>', '\n', body)
    body = re.sub(r'</p>', '\n', body)
    body = re.sub(r'<[^>]+>', '', body)
    body = html.unescape(body)
    body = re.sub(r'［＃[^］]*］', '', body)
    return re.sub(r'\n{3,}', '\n\n', body).strip()

done = 0
for title, url in uniq:
    if done >= COUNT:
        break
    key = re.sub(r'[^0-9A-Za-z]+', '_', url.split('/')[-1].replace('.html', ''))
    path = f'corpus/raw/{key}.txt'
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        done += 1
        continue
    try:
        s = get(url).decode('shift_jis', 'replace')
        body = clean(s)
        if len(body) < 1000:
            continue
        open(path, 'w', encoding='utf-8').write(body)
        done += 1
        if done % 20 == 0:
            print(f'{done}/{COUNT} {title}')
        time.sleep(0.3)  # be polite
    except Exception as e:
        print('skip', title, e)

files = sorted(os.listdir('corpus/raw'))[:COUNT]
all_text = []
for f in files:
    all_text.append(open(f'corpus/raw/{f}', encoding='utf-8').read())
joined = '\n'.join(all_text)
cut = int(len(joined) * 0.97)
open('corpus/train.txt', 'w', encoding='utf-8').write(joined[:cut])
open('corpus/test.txt', 'w', encoding='utf-8').write(joined[cut:])
print(f'works={len(files)} train_bytes={len(joined[:cut].encode())} test_bytes={len(joined[cut:].encode())}')
