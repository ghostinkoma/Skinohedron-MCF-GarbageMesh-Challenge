# PC training (Windows)

コーパス不足対策: PCで青空文庫300作品を学習し、model-scatter.npz を Pi へ転送します。

## 使い方
```
pip install numpy
python fetch_corpus.py 300     # 初回30-60分、再開可能
python train_scatter.py        # 80,000ステップ、500ごとにチェックポイント
python infer_char.py model-scatter.npz character.json "猫の絵を描いて"
```

転送 (Piのユーザーは sinhex):
```
scp model-scatter.npz sinhex@192.168.1.108:/home/sinhex/scatter-lm/
```

環境変数: D=384 S=8 SEED STEPS OUT
