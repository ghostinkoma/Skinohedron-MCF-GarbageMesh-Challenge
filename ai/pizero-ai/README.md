# Pi Zero 2 AI

Raspberry Pi Zero 2（512MB RAM）で動く小型AIシステム。
少ないリソースから、適材適所の配置で実用性を絞り出す設計。

## 構成
- 対話: Gemma 3 270M Q8_0（約6 tok/s、gpu_mem=16MB前提）
- 研究: Sパラメータ四面体散乱＋疎結合の自作モデル（NEON推論）
- 記憶: SQLite構造化記憶（ルール、persona分木、画像JSON抽象オブジェクト）
- 表現: VRMアバター、Open JTalk読み上げ（韻律付き）

## ドキュメント
- [アーキテクチャ](docs/ARCHITECTURE.md)
- [SQL実装](docs/SQL_IMPLEMENTATION.md)
- [Gemma Q8_0実測レポート](docs/GEMMA_Q8_REPORT.md)
- [改善まとめ](docs/IMPROVEMENTS-2026-12-23.md)

## ソース
- `src/scatter_server.py` — バックエンド（生成、ルール、persona、画像、TTS）
- `src/media_gen.py` — 画像生成（JSON抽象オブジェクト描画）
- `src/character_engine.py` — 感情状態エンジン
- `src/infer_neon.c` — 散乱モデルNEON推論
- `src/gru_mix60.py` — GRU対照実験

## 注意
- UIは認証なし。LAN/Tailscale内のみで使用し、ポート開放しないこと
- モデルバイナリ、音声コーパス、個人データは含まない
- 学習データの利用条件（KokoroChat CC BY-NC-SA等）は各自確認すること
