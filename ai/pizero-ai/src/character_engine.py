"""Character engine: persona state -> avatar state protocol.

The engine decides how the character feels/acts; the terminal renders
the avatar with GLSL from this state JSON:
  {emotion, speech, mouth_speed, blink_rate, pose, energy}
Emotion is inferred from reply text + simple state decay, independent
of which model (Gemma / scatter) produced the text.
"""
import re
import time

_state = {"emotion": "idle", "energy": 0.5, "updated": 0.0}

_RULES = [
    ("happy", r"！|嬉|楽|ありがとう|できた|成功|すごい|やった"),
    ("troubled", r"ごめん|失敗|エラー|できない|困|残念|すみません"),
    ("thinking", r"考え|調べ|ちょっと待|うーん|検討"),
]


def act(text, user_text=""):
    emotion = "idle"
    for name, pat in _RULES:
        if re.search(pat, text or ""):
            emotion = name
            break
    if re.search(r"\?|？|なぜ|どうして", user_text or "") and emotion == "idle":
        emotion = "thinking"
    energy = {"happy": 0.9, "thinking": 0.6, "troubled": 0.3,
              "idle": 0.5}[emotion]
    _state.update(emotion=emotion, energy=energy, updated=time.time())
    return {
        "emotion": emotion,
        "speech": (text or "")[:60],
        "mouth_speed": 11.0 if emotion == "happy" else 8.0,
        "blink_rate": 3.4,
        "pose": emotion,
        "energy": energy,
    }
