#!/usr/bin/env python3
"""Fetch today's Japanese news headlines + X trends as corpus text.
Stdlib only. Appends dated lines to topics.txt next to this script."""
import urllib.request, re, html, os, datetime, xml.etree.ElementTree as ET

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'topics.txt')
UA = {'User-Agent': 'Mozilla/5.0 (pizero scatter-lm corpus fetcher)'}

def get(url):
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=30).read()

def news():
    lines = []
    for url in ('https://news.google.com/rss?hl=ja&gl=JP&ceid=JP:ja',
                'https://www.nhk.or.jp/rss/news/cat0.xml'):
        try:
            root = ET.fromstring(get(url))
            for item in root.iter('item'):
                t = item.findtext('title')
                if t:
                    lines.append(t.strip())
        except Exception as e:
            print('news fetch failed', url, e)
    return lines

def x_trends():
    try:
        s = get('https://trends24.in/japan/').decode('utf-8', 'replace')
        names = re.findall(r'class=trend-link>([^<]+)</a>', s)
        return [html.unescape(n).strip() for n in names[:30]]
    except Exception as e:
        print('trends fetch failed', e)
        return []

def main():
    today = datetime.date.today().isoformat()
    headlines = news()
    trends = x_trends()
    seen = set()
    if os.path.exists(OUT):
        seen = set(open(OUT).read().splitlines())
    new = []
    for h in headlines:
        line = f'{today} ニュース：{h}'
        if line not in seen:
            new.append(line)
    if trends:
        line = f"{today} Xトレンド：{'、'.join(trends)}"
        if line not in seen:
            new.append(line)
    with open(OUT, 'a') as f:
        for line in new:
            f.write(line + '\n')
    print(f'headlines={len(headlines)} trends={len(trends)} new_lines={len(new)}')

if __name__ == '__main__':
    main()
