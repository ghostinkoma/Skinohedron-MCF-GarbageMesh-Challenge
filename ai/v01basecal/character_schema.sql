-- Character / self schema (hybrid: normalized searchable fields + JSON doc)
CREATE TABLE IF NOT EXISTS meta(
  key TEXT PRIMARY KEY, value TEXT, confidence REAL, updated REAL);
CREATE TABLE IF NOT EXISTS character(
  id INTEGER PRIMARY KEY,
  name TEXT UNIQUE,
  raw_id BLOB,               -- 32-byte hex CharacterID
  domain_code TEXT, attribute_code TEXT, unique_segment TEXT,
  version TEXT, confidence REAL DEFAULT 1.0,
  doc TEXT,                  -- full JSON document (free-form parts)
  created REAL, updated REAL);
CREATE TABLE IF NOT EXISTS core_tensor(
  character_id INTEGER REFERENCES character(id),
  symbol TEXT,               -- Ξ Ω Λ R A E M Ψ H1..H4
  value TEXT, confidence REAL,
  PRIMARY KEY(character_id, symbol));
CREATE TABLE IF NOT EXISTS personality(
  character_id INTEGER REFERENCES character(id),
  trait TEXT, value REAL, confidence REAL,
  PRIMARY KEY(character_id, trait));
CREATE INDEX IF NOT EXISTS idx_personality_trait ON personality(trait, value);
CREATE TABLE IF NOT EXISTS attribute(
  character_id INTEGER REFERENCES character(id),
  key TEXT, value TEXT, confidence REAL,
  PRIMARY KEY(character_id, key));
CREATE INDEX IF NOT EXISTS idx_attribute_key ON attribute(key, value);
CREATE TABLE IF NOT EXISTS literal_master(
  key TEXT PRIMARY KEY, definition TEXT, linked_to TEXT, confidence REAL);
CREATE TABLE IF NOT EXISTS ability(
  character_id INTEGER REFERENCES character(id),
  name TEXT, value TEXT, confidence REAL,
  PRIMARY KEY(character_id, name));
CREATE TABLE IF NOT EXISTS conditional_tensor(
  character_id INTEGER REFERENCES character(id),
  name TEXT, condition TEXT, effect TEXT, confidence REAL,
  PRIMARY KEY(character_id, name));
CREATE TABLE IF NOT EXISTS age_vector(
  character_id INTEGER REFERENCES character(id),
  kind TEXT, estimated_age REAL, use_scope TEXT, confidence REAL,
  PRIMARY KEY(character_id, kind));
CREATE TABLE IF NOT EXISTS tensor_history(
  id INTEGER PRIMARY KEY,
  character_id INTEGER REFERENCES character(id),
  tensor_name TEXT, event TEXT, state TEXT, note TEXT,
  confidence REAL, created REAL);
CREATE INDEX IF NOT EXISTS idx_tensor_history_char ON tensor_history(character_id, created);
