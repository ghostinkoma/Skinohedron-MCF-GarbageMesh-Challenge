-- Object / scene hybrid schema: normalized searchable columns + JSON doc
CREATE TABLE IF NOT EXISTS scene(
  id INTEGER PRIMARY KEY,
  name TEXT, place TEXT,
  doc TEXT,               -- full scene JSON (free-form)
  confidence REAL DEFAULT 1.0,
  created REAL);
CREATE INDEX IF NOT EXISTS idx_scene_created ON scene(created);
CREATE TABLE IF NOT EXISTS object(
  id INTEGER PRIMARY KEY,
  scene_id INTEGER REFERENCES scene(id),
  kind TEXT,              -- chair / person / cat / raspberry_pi ...
  x REAL, y REAL, z REAL,
  confidence REAL,
  doc TEXT,               -- per-object JSON (shape, attributes, tensors)
  created REAL);
CREATE INDEX IF NOT EXISTS idx_object_kind ON object(kind, confidence);
CREATE INDEX IF NOT EXISTS idx_object_scene ON object(scene_id);
CREATE VIRTUAL TABLE IF NOT EXISTS object_rtree
  USING rtree(id, x0, x1, y0, y1, z0, z1);
CREATE TABLE IF NOT EXISTS object_relation(
  id INTEGER PRIMARY KEY,
  scene_id INTEGER REFERENCES scene(id),
  subject_id INTEGER REFERENCES object(id),
  relation TEXT,          -- on / near / holding / looking_at ...
  object_id INTEGER REFERENCES object(id),
  confidence REAL, created REAL);
CREATE INDEX IF NOT EXISTS idx_relation_scene ON object_relation(scene_id);
