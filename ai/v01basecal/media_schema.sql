-- Media corpus (text/music/video/image) hybrid tables, 40GB quota tracked
CREATE TABLE IF NOT EXISTS media_asset(
  id INTEGER PRIMARY KEY,
  kind TEXT,              -- text / music / video / image / audio
  title TEXT, source TEXT, path TEXT,
  bytes INTEGER, sha256 TEXT,
  confidence REAL DEFAULT 1.0,
  doc TEXT,               -- JSON metadata (duration, resolution, tags...)
  created REAL);
CREATE INDEX IF NOT EXISTS idx_media_kind ON media_asset(kind, created);
CREATE TABLE IF NOT EXISTS corpus_quota(
  id INTEGER PRIMARY KEY CHECK(id=1),
  max_bytes INTEGER, used_bytes INTEGER);
INSERT OR IGNORE INTO corpus_quota(id,max_bytes,used_bytes)
  VALUES(1, 40000000000, 0);
