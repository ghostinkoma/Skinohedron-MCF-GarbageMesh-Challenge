#!/usr/bin/env python3
"""窓ブロック比較: 直近 W バイトから次の 1 バイトを予測（再帰なし）。

四面体（4 ポート散乱）を「窓に掛ける計算ブロック」として、密な MLP・小さな
Transformer と同じ課題・同じデータ・同じ学習量で比べる（WORD_JUNCTION_PLAN.md）。

前回の再帰型の比較実験（HANDOFF 2026-12-23 09:35, D768 K128, corpus_plain,
20000 ステップ × batch 32 × T64）とそろえるため:
  - 学習: 文脈の長さ j（1..64）を一様に選び、ランダムな位置から j バイトを
    文脈にする（足りない分は PAD）。予測する文字数は
    20000 × 2048 = 4,096 万で前回（20000 × 32 × 64）と同じ。
  - 評価 chunk64: test.txt 先頭 30000 B を 64 B ごとに区切り、区切りの中の
    1..64 B だけを文脈にする（generate.py --T 64 と完全に同じ位置・文脈長）。
  - 参考 slide: 区切りなしで直前 64 B を常に見せる（窓モデル本来の使い方）。

モデル（埋め込み 16 次元 × 64 位置 = 1024 ポート。共通の読み出し LN+Linear(1024→256)）
  linear      : ブロックなし（対照）
  mlp         : 密な残差 MLP 1 段（1024→112→1024）
  s4_L8       : 固定の四面体散乱（Y=1）を 8 層
  A1_L8       : 学習アドミタンス Y（定数）を 8 層
  A2_L8       : 入力依存アドミタンス Y=softplus(a·x+b) を 8 層（計算量≒mlp）
  A2_L16      : 同 16 層（パラメータ数≒mlp）
  transformer : d=128, 2 層, 4 ヘッド, FF 512。最後の位置から読み出す
四面体の 1 層: z=LN(h); z=tanh(g·z+b); 5 段のバタフライ散乱（4^5=1024 ポート
を全部つなぐ）; h=h+z。散乱は y=2·Y·Σ(Y·x)/ΣY − x（Y=1 なら y=2m−x）。

使い方:
  python window_bench.py --corpus corpus_plain.txt --test test.txt --out results.json
  python window_bench.py ... --models mlp,A2_L8 --steps 20000
  python window_bench.py ... --quick        # CPU で数十ステップの動作確認
数値は実測のみ。results.json に 1 モデルずつ追記し、済んだモデルは飛ばす（再開可）。
"""
import argparse, json, math, os, time

import torch
import torch.nn as nn
import torch.nn.functional as F

V, PAD, W, E = 256, 256, 64, 16
D = W * E  # 1024 = 4^5


# ---------------------------------------------------------------- blocks
class Common(nn.Module):
    """バイト埋め込み + 位置埋め込み → 1024 ポート、ブロック、LN → 256。"""
    def __init__(self, block):
        super().__init__()
        self.emb = nn.Embedding(V + 1, E)
        self.pos = nn.Parameter(torch.zeros(W, E))
        self.block = block
        self.ln = nn.LayerNorm(D)
        self.head = nn.Linear(D, V)

    def forward(self, x):                      # x: (B, W) long
        h = (self.emb(x) + self.pos).reshape(x.shape[0], D)
        if self.block is not None:
            h = self.block(h)
        return self.head(self.ln(h))


class MLPBlock(nn.Module):
    def __init__(self, hid):
        super().__init__()
        self.ln = nn.LayerNorm(D)
        self.fc1 = nn.Linear(D, hid)
        self.fc2 = nn.Linear(hid, D)

    def forward(self, h):
        return h + self.fc2(F.gelu(self.fc1(self.ln(h))))

    def macs(self):
        return 2 * D * self.fc1.out_features


def scatter_stage(z, Y, s):
    """z, Y: (B, 4,4,4,4,4)。軸 s+1 に沿った 4 ポート接合（各組で独立）。"""
    sy = (Y * z).sum(dim=s + 1, keepdim=True)
    sY = Y.sum(dim=s + 1, keepdim=True)
    return 2.0 * Y * sy / sY - z


class TetraLayer(nn.Module):
    NST = 5  # log4(1024)

    def __init__(self, mode):
        super().__init__()
        self.mode = mode
        self.ln = nn.LayerNorm(D)
        self.g = nn.Parameter(torch.ones(D))
        self.b = nn.Parameter(torch.zeros(D))
        if mode == "A1":
            self.yraw = nn.Parameter(torch.zeros(self.NST, D))
        elif mode == "A2":
            self.ya = nn.Parameter(torch.zeros(self.NST, D))
            self.yb = nn.Parameter(torch.zeros(self.NST, D))

    def forward(self, h):
        B = h.shape[0]
        z = torch.tanh(self.g * self.ln(h) + self.b)
        shp = (B, 4, 4, 4, 4, 4)
        z = z.reshape(shp)
        for s in range(self.NST):
            if self.mode == "s4":
                z = 2.0 * z.mean(dim=s + 1, keepdim=True) - z
                continue
            if self.mode == "A1":
                Y = (F.softplus(self.yraw[s]) + 1e-3).reshape(1, 4, 4, 4, 4, 4)
            else:
                Y = F.softplus(self.ya[s].reshape(1, 4, 4, 4, 4, 4) * z
                               + self.yb[s].reshape(1, 4, 4, 4, 4, 4)) + 1e-3
            z = scatter_stage(z, Y, s)
        return h + z.reshape(B, D)

    def macs(self):
        # 1 段あたり 1 ポート約 3 回（積・和・割り戻し）+ 入口のアフィン 1 回（目安）
        per = {"s4": 2, "A1": 3, "A2": 5}[self.mode]
        return D * (1 + self.NST * per)


class TetraBlock(nn.Module):
    def __init__(self, mode, L):
        super().__init__()
        self.layers = nn.ModuleList(TetraLayer(mode) for _ in range(L))

    def forward(self, h):
        for l in self.layers:
            h = l(h)
        return h

    def macs(self):
        return sum(l.macs() for l in self.layers)


class TinyTransformer(nn.Module):
    def __init__(self, d=128, layers=2, heads=4, ff=512):
        super().__init__()
        self.d = d
        self.emb = nn.Embedding(V + 1, d)
        self.pos = nn.Parameter(torch.zeros(W, d))
        enc = nn.TransformerEncoderLayer(d, heads, ff, dropout=0.0,
                                         activation="gelu", batch_first=True,
                                         norm_first=True)
        self.enc = nn.TransformerEncoder(enc, layers, enable_nested_tensor=False)
        self.ln = nn.LayerNorm(d)
        self.head = nn.Linear(d, V)
        self.nl, self.ff = layers, ff

    def forward(self, x):
        h = self.enc(self.emb(x) + self.pos)
        return self.head(self.ln(h[:, -1]))

    def macs(self):
        d, n = self.d, W
        per = n * (4 * d * d + 2 * d * self.ff) + 2 * n * n * d
        return self.nl * per + d * V


def build(name):
    if name == "transformer":
        return TinyTransformer()
    if name == "linear":
        return Common(None)
    if name == "mlp":
        return Common(MLPBlock(112))
    mode, L = name.split("_L")
    return Common(TetraBlock(mode, int(L)))


def macs_of(m):
    if isinstance(m, TinyTransformer):
        return m.macs()
    blk = m.block.macs() if m.block is not None else 0
    return blk + D * V


ALL = ["linear", "mlp", "s4_L8", "A1_L8", "A2_L8", "A2_L16", "transformer"]


# ---------------------------------------------------------------- data
def batch_train(data, B, gen, dev):
    """64 B の区切りの中の位置 j を選び、区切り先頭からの j バイトを文脈にする。"""
    n = data.numel()
    st = torch.randint(0, n - W - 1, (B,), generator=gen)
    j = torch.randint(1, W + 1, (B,), generator=gen)       # 文脈 1..64 B
    idx = st[:, None] + torch.arange(W)[None, :]            # (B, W)
    ctx = data[idx]
    # 位置 k (0..W-1) は区切り内の k 番目。右寄せ: 文脈 j バイトを末尾に置く
    keep = torch.arange(W)[None, :] >= (W - j)[:, None]
    shift = (torch.arange(W)[None, :] - (W - j)[:, None]).clamp(min=0)
    x = torch.where(keep, torch.gather(ctx, 1, shift), torch.full_like(ctx, PAD))
    y = data[st + j]
    return x.to(dev), y.to(dev)


def eval_windows(raw, mode):
    """全評価位置の (x, y) を作る。chunk64: 区切り内だけ / slide: 直前 64 B。"""
    data = torch.frombuffer(bytearray(raw), dtype=torch.uint8).long()
    xs, ys = [], []
    if mode == "chunk64":
        # generate.py --T 64 と同じ: range(0, n-T-1, T) の区切りで、
        # 区切り内の 1..64 バイトを文脈に次の 1 バイトを予測（文脈 0 は無い）
        for st in range(0, len(raw) - W - 1, W):
            for j in range(1, W + 1):
                x = torch.full((W,), PAD, dtype=torch.long)
                x[W - j:] = data[st:st + j]
                xs.append(x); ys.append(data[st + j])
    else:
        padded = torch.cat([torch.full((W,), PAD, dtype=torch.long), data])
        for t in range(len(raw)):
            xs.append(padded[t:t + W]); ys.append(data[t])
    return torch.stack(xs), torch.stack(ys)


@torch.no_grad()
def evaluate(model, X, Y, dev, bs=4096):
    model.eval(); tot = 0.0
    for i in range(0, len(X), bs):
        lg = model(X[i:i + bs].to(dev)).float()
        tot += F.cross_entropy(lg, Y[i:i + bs].to(dev), reduction="sum").item()
    model.train()
    return tot / len(X)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="corpus_plain.txt")
    ap.add_argument("--test", default="test.txt")
    ap.add_argument("--test-bytes", type=int, default=30000)
    ap.add_argument("--out", default="window_results.json")
    ap.add_argument("--models", default=",".join(ALL))
    ap.add_argument("--steps", type=int, default=20000)
    ap.add_argument("--batch", type=int, default=2048)
    ap.add_argument("--lr", type=float, default=2e-3)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--eval-every", type=int, default=5000)
    ap.add_argument("--quick", action="store_true",
                    help="動作確認: 60 ステップ, batch 256, 評価 3000 B")
    a = ap.parse_args()
    if a.quick:
        a.steps, a.batch, a.test_bytes, a.eval_every = 60, 256, 3000, 30

    dev = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", dev, torch.__version__, flush=True)
    data = torch.frombuffer(bytearray(open(a.corpus, "rb").read()),
                            dtype=torch.uint8).long()
    raw = open(a.test, "rb").read()[:a.test_bytes]
    print(f"corpus {data.numel()} B, test {len(raw)} B", flush=True)
    evsets = {m: eval_windows(raw, m) for m in ("chunk64", "slide")}

    res = {}
    if os.path.exists(a.out) and not a.quick:
        res = json.load(open(a.out, encoding="utf-8"))
    for name in a.models.split(","):
        if name in res and res[name].get("done"):
            print("skip (done)", name, flush=True); continue
        torch.manual_seed(a.seed)
        gen = torch.Generator().manual_seed(a.seed)   # 全モデルで同じ学習データ列
        model = build(name).to(dev)
        npar = sum(p.numel() for p in model.parameters())
        mac = macs_of(model)
        print(f"== {name}: params {npar:,}  MACs/予測 {mac:,} (目安)", flush=True)
        opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=0.01)
        use_amp = dev == "cuda" and not name.startswith(("A1", "A2", "s4"))
        t0 = time.time(); hist = []
        for step in range(1, a.steps + 1):
            warm = min(1.0, step / 200)
            lr = a.lr * warm * 0.5 * (1 + math.cos(math.pi * step / a.steps))
            for g in opt.param_groups:
                g["lr"] = lr
            x, y = batch_train(data, a.batch, gen, dev)
            with torch.autocast("cuda", enabled=use_amp):
                loss = F.cross_entropy(model(x).float(), y)
            opt.zero_grad(set_to_none=True); loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            if step == 1 or step % 500 == 0:
                print(f"  step {step} loss {loss.item():.4f} lr {lr:.5f} "
                      f"{time.time()-t0:.0f}s", flush=True)
            if step % a.eval_every == 0 or step == a.steps:
                ev = {m: round(evaluate(model, *evsets[m], dev), 4) for m in evsets}
                hist.append({"step": step, **ev})
                print(f"  EVAL step {step} chunk64 {ev['chunk64']} "
                      f"slide {ev['slide']}", flush=True)
        res[name] = {"params": npar, "macs": mac, "steps": a.steps,
                     "batch": a.batch, "lr": a.lr, "seed": a.seed,
                     "test_bytes": len(raw), "train_sec": round(time.time() - t0),
                     "device": dev, "chunk64": hist[-1]["chunk64"],
                     "slide": hist[-1]["slide"], "history": hist, "done": True}
        json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)

    print("\n結果（nats/byte, test 先頭 %d B）" % len(raw))
    print(f"{'model':12s} {'params':>9s} {'MACs':>9s} {'chunk64':>8s} {'slide':>8s}")
    for k, r in res.items():
        print(f"{k:12s} {r['params']:9,d} {r['macs']:9,d} {r['chunk64']:8.4f} {r['slide']:8.4f}")
    print("参考（再帰, chunk64 相当 T=64）: GRU 1.4415 / none 1.4509 / s4 1.4538〜1.4614")


if __name__ == "__main__":
    main()
