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
- [これまでの結果まとめ 2026-12-24（散乱モデル評価・アブレーション・Gemma 実測・保留中の実験）](docs/STATUS_2026-12-24.md)
- [単語単位・学習接合部モデル計画と窓ブロック比較の設計](docs/WORD_JUNCTION_PLAN.md)
- [配合コーパス学習 Colab 手順書](docs/COLAB_GUIDE.md)
- [Gemma 3 270M の Pi 検証手順](docs/GEMMA_PI_CHECK.md)

## ソース
- `src/scatter_server.py` — バックエンド（生成、ルール、persona、画像、TTS）
- `src/media_gen.py` — 画像生成（JSON抽象オブジェクト描画）
- `src/character_engine.py` — 感情状態エンジン
- `src/infer_neon.c` — 散乱モデルNEON推論
- `src/gru_mix60.py` — GRU対照実験
- `src/window_bench.py` — 窓ブロック比較（四面体 vs MLP vs Transformer、PyTorch）
- `colab/AL_window_bench.ipynb` — 上の比較を Colab T4 で回す 1 セル完結ノートブック（T4 待ちで未実行）
- `tools/gemma_build/` — llama.cpp の Pi 向けクロスコンパイル（WSL＋zig cc、aarch64 静的リンク）、Gemma の GGUF 変換・量子化、Pi ベンチ用スクリプト

## 注意
- UIは認証なし。LAN/Tailscale内のみで使用し、ポート開放しないこと
- モデルバイナリ、音声コーパス、個人データは含まない
- 学習データの利用条件（KokoroChat CC BY-NC-SA等）は各自確認すること
