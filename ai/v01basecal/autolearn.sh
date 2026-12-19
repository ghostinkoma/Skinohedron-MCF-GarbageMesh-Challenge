#!/bin/bash
# Daily auto-learning: fetch news/X topics, train scatter model on them.
set -e
cd "$(dirname "$0")"
python3 fetch_topics.py >> autolearn.log 2>&1
# repeat topics so BPTT windows are filled; keep last ~200KB
tail -c 200000 topics.txt > topics-recent.txt
python3 -c "
data = open('topics-recent.txt','rb').read()
rep = max(1, 60000 // max(1, len(data)))
open('topics-train.txt','wb').write(data * rep)
"
MODEL=model-user.bin
[ -f "$MODEL" ] || MODEL=model.bin
OMP_NUM_THREADS=4 ./train_mp "$MODEL" topics-train.txt 300 0.001 model-user.bin >> autolearn.log 2>&1
echo "$(date -Is) autolearn done" >> autolearn.log
