import collections, math
train = open('/home/hatch/workspace/scatter-lm/real/train.txt','rb').read()
test = open('/home/hatch/workspace/scatter-lm/real/test.txt','rb').read()
for n in (3,5,7,9):
    ctx = collections.defaultdict(collections.Counter)
    for i in range(len(train)-n):
        ctx[train[i:i+n-1]][train[i+n-1]] += 1
    tot = 0.0; cnt = 0
    for i in range(n-1, min(len(test), 60000)):
        c = ctx.get(test[i-n+1:i])
        if c:
            p = (c[test[i]] + 0.01) / (sum(c.values()) + 0.01*256)
        else:
            p = 1/256
        tot -= math.log(p); cnt += 1
    print(f'{n}-gram test loss {tot/cnt:.3f} ppl {math.exp(tot/cnt):.2f}')
