#!/usr/bin/env python3
"""Byte-level GRU baseline matched to mix60 scatter D=2048/K=256.

Fairness contract (same as the mix60 scatter run):
  corpus corpus_mix60.txt (59,998,950 B, sha256 b65b432c...),
  T=256, batch=32, steps=20000, lr=0.001 (warmup 200 + cosine),
  seed=20261221, and the *identical* hashed sampler as train_core.cu
  (splitmix64 sample_start), so both models see the same windows in
  the same order.
Params: scatter D2048/K256/S8 = 1,607,936.
        GRU embed=hidden=476   = 1,606,280  (-0.10%).

Usage (Colab T4 or PC with torch):
  python gru_mix60.py --corpus corpus_mix60.txt --out gru_mix60_h476.pt
  python gru_mix60.py --eval-only gru_mix60_h476.pt \
      --heldout heldout_mix.txt heldout_mix_realpersona.txt ...
Dry run (no torch needed): validates corpus, sampler, param count.
  python gru_mix60.py --dry-run --corpus corpus_mix60.txt
"""
import argparse, hashlib, math, os, sys, time

V = 256
MASK = (1 << 64) - 1

def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return (x ^ (x >> 31)) & MASK

def sample_start(seed, gstep, seq, n, T):
    # identical to train_core.cu sample_start()
    h = splitmix64(seed ^ splitmix64((gstep * 0x100000001B3 + seq * 7919) & MASK))
    return h % (n - T - 1)

def gru_params(h):
    return V * h + (3 * h * h + 3 * h * h + 6 * h) + V * h + V

def scatter_params(D=2048, K=256, S=8):
    return V * D + V * D + V + S * D + S * D + D + D * K

PROBES = [
    "Q: 私の名前はタロウです。私の名前は何ですか？\nA: ",
    "Q: 好きな色は青です。好きな色は何ですか？\nA: ",
    "Q: りんごを3個買いました。何個買いましたか？\nA: ",
    "Q: こんばんは\nA: ",
    "Q: 今日は雨ですね。\nA: ",
]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="corpus_mix60.txt")
    ap.add_argument("--out", default="gru_mix60_h476.pt")
    ap.add_argument("--hidden", type=int, default=476)
    ap.add_argument("--T", type=int, default=256)
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--steps", type=int, default=20000)
    ap.add_argument("--lr", type=float, default=0.001)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--checkpoint-every", type=int, default=500)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--eval-only", metavar="CKPT")
    ap.add_argument("--heldout", nargs="*", default=[])
    ap.add_argument("--eval-bytes", type=int, default=50000,
                    help="bytes per heldout file (state this with any loss)")
    args = ap.parse_args()

    sp, gp = scatter_params(), gru_params(args.hidden)
    print(f"scatter params {sp}  GRU H={args.hidden} params {gp} "
          f"({(gp-sp)/sp*100:+.2f}%)")

    if args.dry_run:
        data = open(args.corpus, "rb").read()
        print(f"corpus {len(data)} bytes sha256 "
              f"{hashlib.sha256(data).hexdigest()}")
        starts = [sample_start(args.seed, 1, s, len(data), args.T)
                  for s in range(4)]
        print(f"step1 first-4 sample starts {starts}")
        print("dry-run OK (torch not imported)")
        return

    import torch
    import torch.nn as nn
    torch.manual_seed(args.seed)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    print("device", dev, torch.__version__)

    class ByteGRU(nn.Module):
        def __init__(self, h):
            super().__init__()
            self.emb = nn.Embedding(V, h)
            self.gru = nn.GRU(h, h, batch_first=True)
            self.head = nn.Linear(h, V)
        def forward(self, x, hidden=None):
            y, hidden = self.gru(self.emb(x), hidden)
            return self.head(y), hidden

    model = ByteGRU(args.hidden).to(dev)
    assert sum(p.numel() for p in model.parameters()) == gp
    opt = torch.optim.Adam(model.parameters(), lr=args.lr)
    start_step = 0

    def save(step):
        tmp = args.out + ".tmp"
        torch.save({"step": step, "hidden": args.hidden,
                    "model": model.state_dict(),
                    "opt": opt.state_dict()}, tmp)
        os.replace(tmp, args.out)

    def evaluate(path):
        raw = open(path, "rb").read()[: args.eval_bytes]
        model.eval(); tot, cnt = 0.0, 0
        with torch.no_grad():
            for i in range(0, len(raw) - 1, args.T):
                hidden = None  # reset per chunk, same as scatter eval
                chunk = raw[i:i + args.T + 1]
                if len(chunk) < 2:
                    break
                x = torch.tensor([list(chunk[:-1])], device=dev)
                y = torch.tensor([list(chunk[1:])], device=dev)
                logits, hidden = model(x, hidden)
                tot += nn.functional.cross_entropy(
                    logits.reshape(-1, V), y.reshape(-1),
                    reduction="sum").item()
                cnt += y.numel()
        model.train()
        print(f"EVAL {os.path.basename(path)} bytes={len(raw)} "
              f"loss={tot/cnt:.4f}")
        return tot / cnt

    def probes():
        model.eval()
        with torch.no_grad():
            for p in PROBES:
                ids = list(p.encode())
                hidden = None
                x = torch.tensor([ids], device=dev)
                logits, hidden = model(x)
                out = []
                for _ in range(60):
                    nxt = int(logits[0, -1].argmax())
                    if nxt == 10:
                        break
                    out.append(nxt)
                    logits, hidden = model(
                        torch.tensor([[nxt]], device=dev), hidden)
                print("PROBE", p.replace("\n", "\\n"), "->",
                      bytes(out).decode("utf-8", "replace"))
        model.train()

    if args.eval_only:
        ck = torch.load(args.eval_only, map_location=dev)
        model.load_state_dict(ck["model"])
        print("loaded step", ck["step"])
        for h in args.heldout:
            evaluate(h)
        probes()
        return

    data = open(args.corpus, "rb").read()
    print(f"corpus {len(data)} bytes sha256 "
          f"{hashlib.sha256(data).hexdigest()}")
    if args.resume and os.path.exists(args.out):
        ck = torch.load(args.out, map_location=dev)
        model.load_state_dict(ck["model"]); opt.load_state_dict(ck["opt"])
        start_step = ck["step"]; print("resumed at step", start_step)

    t0 = time.time()
    for step in range(start_step + 1, args.steps + 1):
        warm = step / 200 if step < 200 else 1.0
        lr = args.lr * warm * 0.5 * (1 + math.cos(math.pi * step / args.steps))
        for g in opt.param_groups:
            g["lr"] = lr
        xs, ys = [], []
        for s in range(args.batch):
            st = sample_start(args.seed, step, s, len(data), args.T)
            w = data[st:st + args.T + 1]
            xs.append(list(w[:-1])); ys.append(list(w[1:]))
        x = torch.tensor(xs, device=dev); y = torch.tensor(ys, device=dev)
        logits, _ = model(x)
        loss = nn.functional.cross_entropy(logits.reshape(-1, V),
                                           y.reshape(-1))
        opt.zero_grad(); loss.backward()
        nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        if step == 1 or step % 100 == 0:
            print(f"STEP {step} loss {loss.item():.4f} lr {lr:.6f} "
                  f"elapsed {time.time()-t0:.0f}s", flush=True)
        if step % args.checkpoint_every == 0:
            save(step); print("checkpoint", step, "->", args.out, flush=True)
    save(args.steps)
    print("DONE", args.out)
    for h in args.heldout:
        evaluate(h)
    probes()

if __name__ == "__main__":
    main()
