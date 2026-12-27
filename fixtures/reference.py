"""Generate a synthetic cross-language CDVP v1 compatibility vector."""
import hashlib
from pathlib import Path
import struct

identity = bytes(range(16))
sections = [
    (b"META", 24, identity + struct.pack("<II", 1, 40)),
    (b"BASE", 16, struct.pack("<4f", 110, 140, 160, 0.2)),
    (b"CHRT", 8, struct.pack("<II", 1, 3)),
    (b"VERT", 4, struct.pack("<2f", 0.75, 1)),
    (b"SIMP", 8, struct.pack("<II", 0, 1)),
    (b"INDX", 4, struct.pack("<II", 0, 1)),
    (b"RSNS", 12, struct.pack("<6f", 400, 1300, 2600, 600, 1500, 2700)),
    (b"GLOT", 32, struct.pack("<16f", *([0.125] * 16))),
    (b"NOIS", 4, b""),
    (b"TRAN", 4, b""),
    (b"SAFE", 8, struct.pack("<2f", 2, 0.98)),
    (b"HASH", 32, bytes(32)),
]
data = bytearray(64 * (1 + len(sections)))
for index, (tag, stride, payload) in enumerate(sections, start=1):
    data.extend(bytes(-len(data) % 64))
    struct.pack_into("<4sIQQQII", data, 64 * index, tag, 0, len(data),
                     len(payload), len(payload) // stride, stride, 1)
    data.extend(payload)
struct.pack_into("<4sHHIIIIQQ16s", data, 0, b"CDVP", 1, 0, 64, 0, 48000,
                 len(sections), 64, len(data), identity)
data[-32:] = hashlib.sha256(data).digest()
Path(__file__).with_name("reference.cdvp").write_bytes(data)
