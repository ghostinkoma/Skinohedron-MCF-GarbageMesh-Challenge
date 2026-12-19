import random
random.seed(7)
subjects=["私は","彼女は","ラズパイは","マスコットは","エンジニアは","小さなコンピュータは","波は","信号は","回路は","プログラムは","妖怪は","猫は","学生は","先生は"]
places=["東京で","家で","机の上で","小さな部屋で","ネットワークの中で","基板の上で","画面の中で","静かな夜に","朝の光の中で"]
actions=["計算を続けます","歌を歌います","本を読みます","回路を調べます","波を送ります","質問に答えます","絵を描きます","音を聞きます","光を集めます","夢を見ます","仕事をします","散歩をします"]
objects=["小さな基板を","新しい本を","温かいお茶を","古い手紙を","青い空を","静かな海を","速い信号を","小さなモデルを","美しい絵を","大切な記憶を"]
verbs=["見つけました","作りました","調べました","覚えました","送りました","受け取りました","描きました","聞きました"]
qa=[("日本の首都はどこですか？","日本の首都は東京です。"),("ラズパイとは何ですか？","ラズパイは小さなコンピュータです。"),
("こんにちは","こんにちは。何か聞いてね。"),("あなたの名前は？","私はラズパイのマスコットです。"),
("富士山の高さは？","富士山の高さは3776メートルです。"),("計算は速いですか？","散乱と接続で速く計算します。"),
("波とは何ですか？","波はエネルギーを運びます。"),("ありがとう","どういたしまして。")]
lines=[]
for _ in range(9000):
    r=random.random()
    if r<0.35: lines.append(random.choice(subjects)+random.choice(places)+random.choice(actions)+"。")
    elif r<0.65: lines.append(random.choice(subjects)+random.choice(objects)+random.choice(verbs)+"。")
    elif r<0.85:
        q,a=random.choice(qa); lines.append(q+"\n"+a)
    else: lines.append(random.choice(subjects)+random.choice(places)+random.choice(objects)+random.choice(verbs)+"。"+random.choice(subjects)+random.choice(actions)+"。")
text="\n".join(lines)+"\n"
open('/home/hatch/workspace/scatter-lm/corpus.txt','w').write(text)
print(len(text.encode()),'bytes')
