#!/usr/bin/env python3
# race_matrix.py -- 对版本查询 0x0305 穷举帧约定组合, 找有响应的那个
# 用法: python3 race_matrix.py COM5 [115200]
import serial, sys, time, itertools

PORT = sys.argv[1] if len(sys.argv) > 1 else 'COM5'
BAUD = int(sys.argv[2]) if len(sys.argv) > 2 else 115200
s = serial.Serial(PORT, BAUD, timeout=0.5)

IDV = 0x0305  # version code get, 无 payload

# 长度语义: (名字, 计算函数)  -- idb=2字节ID, payload=b''
LEN_DEFS = [
    ('id+pay',       lambda idb, pl: 2 + len(pl)),
    ('type+id+pay',  lambda idb, pl: 3 + len(pl)),
    ('chan+type+id+pay', lambda idb, pl: 4 + len(pl)),
    ('bodyincl_chan', lambda idb, pl: 4 + len(pl)),  # 同上别名
]
# 校验范围: (名字, 计算函数)  packet 变量见 build
def chk_type_id(pl_=None): return None
CHK_DEFS = ['type+id', 'chan+type+id', 'id+pay']

hit = []
tries = 0
for len_name, len_fn in LEN_DEFS:
    for id_be in (False, True):
        for chk_name in ('type+id', 'chan+type+id', 'id+pay'):
            tries += 1
            idb = IDV.to_bytes(2, 'big' if id_be else 'little')
            payload = b''
            L = len_fn(idb, payload)
            chan = 0x05
            typ = 0x5A
            body = bytes([typ]) + idb + payload          # type, id, payload
            packet = bytes([chan]) + body                # chan + body
            if chk_name == 'type+id':
                chk = (typ + int.from_bytes(idb, 'little')) & 0xFFFF
            elif chk_name == 'chan+type+id':
                chk = (chan + typ + int.from_bytes(idb, 'little')) & 0xFFFF
            else:
                chk = sum(idb) & 0xFFFF
            chkb = chk.to_bytes(2, 'little')
            lenb = L.to_bytes(2, 'little')
            # 帧结构: [05][5A][LEN 2B][ID 2B][payload][CHK 2B]
            frame = bytes([chan, typ]) + lenb + idb + payload + chkb
            s.reset_input_buffer()
            s.write(frame)
            time.sleep(0.4)
            r = s.read(96)
            got = bool(r) and len(r) > 2
            mark = ' <<< 有响应' if got else ''
            print(f"len={len_name:20s} chk={chk_name:14s} idbe={int(id_be)} frame={frame.hex()} resp={r.hex() if r else '(无)'}{mark}")
            if got:
                hit.append((len_name, id_be, chk_name, frame.hex(), r.hex()))
            time.sleep(0.2)

print("\n=== 有响应的组合 ===")
for h in hit:
    print(h)
if not hit:
    print("(全部无响应 —— 把你实测有响应的一个完整帧 hex 发我)")
