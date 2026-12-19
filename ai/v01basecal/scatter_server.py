#!/usr/bin/env python3
"""Scatter-connect LM backend: generate + on-device training.
LAN/tailnet only (no auth), same trust level as the chat UI."""
import json, os, shutil, subprocess
from http.server import BaseHTTPRequestHandler, HTTPServer

BASE = os.path.expanduser('~/scatter-lm')
MODEL = os.path.join(BASE, 'model-user.bin')
if not os.path.exists(MODEL):
    shutil.copy(os.path.join(BASE, 'model.bin'), MODEL)

class Handler(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass
    def _json(self, obj, code=200):
        body = json.dumps(obj, ensure_ascii=False).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)
    def do_POST(self):
        try:
            length = min(int(self.headers.get('Content-Length', 0)), 200000)
            req = json.loads(self.rfile.read(length) or b'{}')
        except Exception as e:
            return self._json({'error': str(e)}, 400)
        if self.path == '/generate':
            prompt = str(req.get('prompt', ''))[:200]
            out = subprocess.run([os.path.join(BASE, 'infer'), MODEL, prompt, '180', '0.7'],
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
        if self.path == '/reset':
            shutil.copy(os.path.join(BASE, 'model.bin'), MODEL)
            return self._json({'ok': True})
        return self._json({'error': 'not found'}, 404)

HTTPServer(('127.0.0.1', 8082), Handler).serve_forever()
