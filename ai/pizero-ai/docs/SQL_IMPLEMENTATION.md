# SQL実装まとめ（Pi Zero 2 / self.db）

作成: 2026-12-23。対象は Pi 上の SQLite `~/scatter-lm/self.db`（1GB上限、900MB超で古い20%を削除しVACUUM）。

## 目的

散乱モデルの弱点（質問の中身をすぐ忘れる、事実・計算・自己属性に答えられない）を、
モデルの外側の構造化記憶で補う。完全には補えない。自由会話の文脈保持はモデル側の問題として残る。

## テーブル構成（実機確認済み）

### 自己記憶
- `self_kv`：キー値ストア
- `facts`：正規表現抽出した事実（名前、住所、好きなもの等）
- `episodes` + `episodes_fts`：会話エピソードとFTS5 trigram索引（3文字以上の検索）
- 検索実測（200MB・約19.8万行時）：PK検索1.27ms、FTS 0.13ms、索引なしLIKE 538ms〜7s

### 返答ルール
- `reply_rules(pattern TEXT PRIMARY KEY, reply TEXT, priority INTEGER)`
- 正規表現パターンを優先度順に評価。完全一致に近い照合の後、キーワード重なり2つ以上の曖昧マッチ
- UIはモデル生成の前に `/scatter/rules` を照会し、ヒットすればモデルを使わない
- 計算・天気・ニュースは別ルーチンで処理（ルール表には入れない）

### persona（自己属性）
- `persona(attr TEXT PRIMARY KEY, value TEXT)`
- 登録文法：`DB登録　あなたの目の色はネイビーブルーです。` / `DB登録　あなたはエッチなことが嫌いです`
  - 後者は「好きなこと／嫌いなこと」属性へ正規化
- 照会：属性名を含む質問に「私のXはYです」と回答。好き嫌いの同時照会にも対応

### persona_tree（分木構造）
- `persona_tree(id, parent_id, key, value, confidence, version, property_type, valid_from, valid_to)`
- チャイルドレコード方式。`WITH RECURSIVE` で木全体を取得し、JSON形式へ変換可能
- `property_type`：`domestic`（固定型：目の色、身長、生まれた日）／`time_varying`（時間軸変化型：好きなこと、嫌いなこと）
- `persona_history`：変更履歴（旧値、新値、バージョン、変更時刻）。再登録でバージョンが上がる

### キャラクター・テンソル系
- `character`、`core_tensor`、`personality`、`attribute`、`ability`、`age_vector`、
  `conditional_tensor`、`literal_master`、`tensor_history`、`meta`
- JSON文書を主とし、正規化カラムを索引にするハイブリッド。横断検索はJSON走査比で約570倍速（実測）
- 数値テンソル（HEXACO+等）は生成パラメータへ写像：温度、繰り返しペナルティ、発話長
- 文字列フィールド（Ξ、M、backstory）はプロンプト注入と検索に使用

### オブジェクト・シーン
- `scene`、`object`、`object_rtree`（空間索引）、`object_relation`
- `object_json(name TEXT PRIMARY KEY, doc TEXT)`：画像から抽出した抽象オブジェクト
  - Meta / Character / CoreTensors / Attributes / SceneGraph（部品・輪郭・骨格ノード）
  - Raster565：RGB565ランレングス圧縮ラスタ（512×512解析、生成時FHD拡大）
  - Variants：違う姿勢を平均化せずバリエーションとして蓄積（最大10件）
  - Meta.Samples：記憶回数。回数でパレット色数と部品の細かさが上がる

### メディア・コーパス管理
- `media_asset`、`corpus_quota`：40GB上限、SHA-256重複排除

## 処理の流れ（チャット1ターン）

1. アバター指示（逆立ち等）→ VRMへ直接
2. 計算・天気・ニュース・画像 → 専用ルーチン
3. `/scatter/rules`：登録・persona照会・返答ルール・曖昧マッチ
4. ヒットしなければ散乱モデル生成（Q:/A:形式、次Q:で切り捨て）
5. ターンを `episodes` へ記録、事実抽出

## 補えること／補えないこと

補える：
- 自己属性、固定質問、計算、天気などの決定的な回答
- 登録した事実の正確な想起（モデル任せにしない）
- 画像オブジェクトの抽象記憶と再生成

補えない：
- 自由会話の文脈保持（質問の中身を忘れる問題はモデル構造側）
- 想定外の質問への意味のある応答
- ルールが増えるほど誤爆管理が必要（曖昧マッチの閾値調整で対処中）

## Claudeの懸念への回答

比較実験で「四面体散乱接続は同規模GRUより良くならない」という結果が出ている点は正しい。
SQL層は構造の弱点を消すものではなく、決定的な部分を外出しして実用性を上げるもの。
次に効くのは、同じ配合データ（mix60）でGRU版とint8版を学習して比較し、
構造の問題そのものに開発速度を使うことだと考える。
