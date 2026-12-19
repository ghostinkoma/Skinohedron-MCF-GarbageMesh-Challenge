import urllib.request, re, html
works = {
 'wagahai': 'https://www.aozora.gr.jp/cards/000148/files/789_14547.html',
 'rashomon': 'https://www.aozora.gr.jp/cards/000879/files/128_15261.html',
 'melos': 'https://www.aozora.gr.jp/cards/000035/files/1567_14913.html',
 'ginga': 'https://www.aozora.gr.jp/cards/000081/files/456_15050.html',
}
texts = {}
for name, url in works.items():
    raw = urllib.request.urlopen(url, timeout=60).read()
    s = raw.decode('shift_jis', 'replace')
    m = re.search(r'<div class="main_text">(.*?)<div class="bibliographical_information">', s, re.S)
    body = m.group(1) if m else s
    body = re.sub(r'<rt>.*?</rt>', '', body, flags=re.S)
    body = re.sub(r'<rp>.*?</rp>', '', body, flags=re.S)
    body = re.sub(r'<br\s*/?>', '\n', body)
    body = re.sub(r'</p>', '\n', body)
    body = re.sub(r'<[^>]+>', '', body)
    body = html.unescape(body)
    body = re.sub(r'［＃[^］]*］', '', body)
    body = re.sub(r'\n{3,}', '\n\n', body).strip()
    texts[name] = body
    print(name, len(body), 'chars', len(body.encode()), 'bytes')
    open(f'/home/hatch/workspace/scatter-lm/real/{name}.txt', 'w').write(body)
# train = wagahai first 85% + rashomon + melos ; test = wagahai last 15% + ginga (unseen work)
w = texts['wagahai']; cut = int(len(w) * 0.85)
train = w[:cut] + '\n' + texts['rashomon'] + '\n' + texts['melos']
test = w[cut:] + '\n' + texts['ginga']
open('/home/hatch/workspace/scatter-lm/real/train.txt', 'w').write(train)
open('/home/hatch/workspace/scatter-lm/real/test.txt', 'w').write(test)
print('train', len(train.encode()), 'test', len(test.encode()))
