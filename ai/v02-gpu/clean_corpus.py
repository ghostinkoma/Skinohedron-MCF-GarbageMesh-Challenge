"""Strip Aozora Bunko boilerplate from per-work text files and merge them.

Removes the 【テキスト中に現れる記号について】 legend block at the top and the
底本 bibliographic footer at the bottom of each work, normalizes newlines,
and writes one UTF-8 training file. Ruby (《》) is kept unless --strip-ruby.

Usage:
    python clean_corpus.py aozora_ruby corpus_clean.txt
    python clean_corpus.py aozora_ruby corpus_plain.txt --strip-ruby
"""
import re
import sys
from pathlib import Path

SEP = re.compile(r'^-{20,}\s*$', re.M)
FOOTER = re.compile(r'^\s*(底本：|底本:)', re.M)


def clean(text: str, strip_ruby: bool) -> str:
    text = text.replace('\r\n', '\n').replace('\r', '\n').lstrip('\ufeff')
    seps = [m.end() for m in SEP.finditer(text)]
    if len(seps) >= 2:
        title_block = text[:SEP.search(text).start()].strip()
        text = title_block + '\n\n' + text[seps[1]:]
    m = FOOTER.search(text)
    if m:
        text = text[:m.start()]
    text = re.sub(r'［＃[^］]*］', '', text)
    if strip_ruby:
        text = re.sub(r'《[^》]*》', '', text)
        text = text.replace('｜', '')
    text = re.sub(r'[ \t\u3000]+\n', '\n', text)
    text = re.sub(r'\n{3,}', '\n\n', text)
    return text.strip()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if len(args) != 2:
        sys.exit(__doc__)
    src, dst = Path(args[0]), Path(args[1])
    strip_ruby = '--strip-ruby' in sys.argv
    files = sorted(p for p in src.glob('*.txt') if p.name != 'all_ruby.txt')
    if not files:
        sys.exit(f'no .txt files in {src}')
    parts, before = [], 0
    for p in files:
        raw = p.read_text(encoding='utf-8', errors='replace')
        before += len(raw.encode('utf-8'))
        body = clean(raw, strip_ruby)
        if len(body) >= 200:
            parts.append(body)
    out = '\n\n\n'.join(parts) + '\n'
    dst.write_text(out, encoding='utf-8', newline='\n')
    after = len(out.encode('utf-8'))
    print(f'{len(parts)}/{len(files)} works, {before:,} -> {after:,} bytes -> {dst}')


if __name__ == '__main__':
    main()
