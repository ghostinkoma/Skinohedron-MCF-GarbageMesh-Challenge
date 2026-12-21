"""Download Aozora Bunko public-domain corpus.

Works on Windows and Linux.  All paths are relative to this script.
Downloads the full catalog (~300 works) and merges into train.txt / test.txt.

Usage:
    python fetch_corpus.py              # download up to 300 works
    MAX_WORKS=100 python fetch_corpus.py

After running, D:\\hobby\\AL\\rearn\\train.txt is ready for train_scatter.py.
"""

import sys, os, io, re, html, zipfile, csv, time, urllib.request, urllib.error
from pathlib import Path
import random

HERE = Path(__file__).parent
CORPUS_DIR = HERE / 'corpus'
CATALOG_URL = 'https://www.aozora.gr.jp/index_pages/list_person_all_extended_utf8.zip'
MAX_WORKS = int(os.environ.get('MAX_WORKS', '300'))
MIN_BYTES  = 5_000   # skip very short works
DELAY      = 0.6     # seconds between requests (polite)

# Fallback list in case the catalog download fails
FALLBACK_WORKS = [
    ('吾輩は猫である',  '夏目漱石', 'https://www.aozora.gr.jp/cards/000148/files/789_14547.html'),
    ('こころ',          '夏目漱石', 'https://www.aozora.gr.jp/cards/000148/files/773_14560.html'),
    ('坊っちゃん',      '夏目漱石', 'https://www.aozora.gr.jp/cards/000148/files/752_14964.html'),
    ('三四郎',          '夏目漱石', 'https://www.aozora.gr.jp/cards/000148/files/794_14946.html'),
    ('羅生門',          '芥川龍之介', 'https://www.aozora.gr.jp/cards/000879/files/127_15260.html'),
    ('蜘蛛の糸',        '芥川龍之介', 'https://www.aozora.gr.jp/cards/000879/files/92_14545.html'),
    ('藪の中',          '芥川龍之介', 'https://www.aozora.gr.jp/cards/000879/files/35_15161.html'),
    ('鼻',              '芥川龍之介', 'https://www.aozora.gr.jp/cards/000879/files/42_15228.html'),
    ('走れメロス',      '太宰治',    'https://www.aozora.gr.jp/cards/000035/files/1567_14913.html'),
    ('人間失格',        '太宰治',    'https://www.aozora.gr.jp/cards/000035/files/301_14940.html'),
    ('銀河鉄道の夜',    '宮澤賢治',  'https://www.aozora.gr.jp/cards/000081/files/456_15050.html'),
    ('注文の多い料理店','宮澤賢治',  'https://www.aozora.gr.jp/cards/000081/files/43754_17659.html'),
    ('舞姫',            '森鷗外',    'https://www.aozora.gr.jp/cards/000129/files/695_15138.html'),
    ('たけくらべ',      '樋口一葉',  'https://www.aozora.gr.jp/cards/000064/files/389_14868.html'),
    ('雪国',            '川端康成',  'https://www.aozora.gr.jp/cards/001316/files/50181_50807.html'),
]


def fetch_url(url: str, retries: int = 3) -> bytes:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, headers={'User-Agent': 'scatter-lm-corpus-fetch/1.0'})
            with urllib.request.urlopen(req, timeout=30) as resp:
                return resp.read()
        except Exception as exc:
            if attempt == retries - 1:
                raise
            print(f'  retry {attempt + 1}/{retries}: {exc}')
            time.sleep(2 ** attempt)


def parse_aozora_html(raw: bytes) -> str:
    """Extract plain text from Aozora Bunko Shift_JIS HTML."""
    s = raw.decode('shift_jis', 'replace')
    m = re.search(
        r'<div class="main_text">(.*?)'
        r'(?:<div class="bibliographical_information">|<div id="after_text">)',
        s, re.S)
    body = m.group(1) if m else s
    # keep base text of ruby, discard readings
    body = re.sub(r'<ruby>([^<]*)<rt>[^<]*</rt></ruby>', r'\1', body)
    body = re.sub(r'<ruby>([^<]*)<rp>[^<]*</rp><rt>[^<]*</rt><rp>[^<]*</rp></ruby>',
                  r'\1', body)
    body = re.sub(r'<rt>.*?</rt>', '', body, flags=re.S)
    body = re.sub(r'<rp>.*?</rp>', '', body, flags=re.S)
    body = re.sub(r'<br\s*/?>', '\n', body)
    body = re.sub(r'</p>', '\n', body)
    body = re.sub(r'<[^>]+>', '', body)
    body = html.unescape(body)
    # remove annotation markers
    body = re.sub(r'［＃[^］]*］', '', body)
    body = re.sub(r'《[^》]*》', '', body)
    body = re.sub(r'｜', '', body)
    body = re.sub(r'\n{3,}', '\n\n', body)
    return body.strip()


def load_catalog() -> list:
    """Return list of (title, author, html_url) from Aozora catalog."""
    cache = HERE / 'catalog.zip'
    if not cache.exists():
        print('Downloading Aozora Bunko catalog...')
        raw = fetch_url(CATALOG_URL)
        cache.write_bytes(raw)
        print(f'  catalog: {len(raw):,} bytes saved')
    print('Parsing catalog...')
    with zipfile.ZipFile(cache) as zf:
        csv_name = next(n for n in zf.namelist() if n.endswith('.csv'))
        raw_csv = zf.read(csv_name).decode('utf-8-sig')
    reader = csv.reader(io.StringIO(raw_csv))
    header = [h.strip() for h in next(reader)]

    def col(name: str, required: bool = True) -> int:
        if name in header:
            return header.index(name)
        for i, h in enumerate(header):
            if name in h:
                return i
        if required:
            raise KeyError(f'Column not found: {name} (header: {header})')
        return -1

    c_id     = col('作品ID')
    c_copy   = col('作品著作権フラグ')
    c_html   = col('HTMLファイルURL')
    c_title  = col('作品名')
    c_last   = col('姓')
    c_first  = col('名') if '名' in header else -1
    c_role   = col('役割フラグ', required=False)
    c_kana   = col('文字遣い種別', required=False)

    works, seen = [], set()
    for row in reader:
        if len(row) <= max(c_html, c_last):
            continue
        if row[c_copy].strip() != 'なし':
            continue
        if c_role >= 0 and row[c_role].strip() not in ('', '著者'):
            continue
        # modern orthography reads closest to today's Japanese
        if c_kana >= 0 and row[c_kana].strip() != '新字新仮名':
            continue
        wid = row[c_id].strip()
        if wid in seen:
            continue
        url = row[c_html].strip()
        if not url.startswith('http'):
            continue
        seen.add(wid)
        author = row[c_last].strip() + (row[c_first].strip() if c_first >= 0 else '')
        works.append((row[c_title].strip(), author, url))
    # catalog is sorted by author; shuffle so 300 works span many authors
    random.Random(20261221).shuffle(works)
    print(f'  {len(works):,} public-domain works with HTML available')
    return works


def download_works(works: list) -> int:
    CORPUS_DIR.mkdir(exist_ok=True)
    done = 0
    total_bytes = 0
    errors = 0
    for title, author, url in works:
        if done >= MAX_WORKS:
            break
        # safe filename
        safe = re.sub(r'[^\w\-]', '_', f'{author}_{title}')[:60]
        out_path = CORPUS_DIR / f'{safe}.txt'
        if out_path.exists():
            total_bytes += out_path.stat().st_size
            done += 1
            continue
        try:
            raw = fetch_url(url)
            text = parse_aozora_html(raw)
            byte_len = len(text.encode('utf-8'))
            if byte_len < MIN_BYTES:
                continue
            out_path.write_text(text, encoding='utf-8')
            total_bytes += byte_len
            done += 1
            print(f'[{done:3d}/{MAX_WORKS}] {author}「{title}」 {byte_len:,}B')
            time.sleep(DELAY)
        except Exception as exc:
            errors += 1
            print(f'  skip 「{title}」: {exc}')
            if errors > 30:
                print('Too many errors, stopping download.')
                break
    print(f'\n{done} works downloaded, {total_bytes / 1e6:.1f} MB total')
    return done


def build_split():
    """Merge corpus files into train.txt and test.txt."""
    files = sorted(CORPUS_DIR.glob('*.txt'))
    if not files:
        sys.exit('No corpus files found in corpus/')
    all_texts = [p.read_text(encoding='utf-8') for p in files]
    rng = random.Random(42)
    rng.shuffle(all_texts)
    split = max(1, int(len(all_texts) * 0.9))
    train_text = '\n\n'.join(all_texts[:split])
    test_text  = '\n\n'.join(all_texts[split:])
    (HERE / 'train.txt').write_text(train_text, encoding='utf-8')
    (HERE / 'test.txt').write_text(test_text,   encoding='utf-8')
    tb = len(train_text.encode('utf-8'))
    vb = len(test_text.encode('utf-8'))
    print(f'train.txt: {tb:,} bytes ({tb/1e6:.1f} MB)')
    print(f'test.txt:  {vb:,} bytes ({vb/1e6:.1f} MB)')
    print('\nDone.  Run train_scatter.py next.')


def main():
    try:
        works = load_catalog()
    except Exception as exc:
        print(f'Catalog unavailable ({exc}), using fallback list.')
        works = [(t, a, u) for t, a, u in FALLBACK_WORKS]
    download_works(works)
    build_split()


if __name__ == '__main__':
    main()
