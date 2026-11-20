#!/usr/bin/env python3
# race_diag.py -- RACE 链路三步隔离诊断
# 用法: python3 race_diag.py COM5 [115200]
import serial, sys, time

PORT = sys.argv[1] if len(sys.argv) > 1 else 'COM5'
BAUD = int(sys.argv[2]) if len(sys.argv) > 2 else 115200
s = serial.Serial(PORT, BAUD, timeout=0.5)

def frame(cmd_id, payload=b'', chk_with_header=False):
    pkt = bytes([0x05, 0x5A]) + cmd_id.to_bytes(2, 'little') + payload
    body = bytes([0x05, 0x5C, len(pkt) & 0xFF, len(pkt) >> 8]) + pkt
    if chk_with_header:
        chk = sum(body) & 0xFFFF
    else:
        chk = sum(pkt) & 0xFFFF
    return body + chk.to_bytes(2, 'little')

def try_send(f, note):
    s.reset_input_buffer()
    s.write(f)
    time.sleep(0.4)
    r = s.read(128)
    print(f"{note}: sent={f.hex()} resp={r.hex() if r else '(无响应)'}")
    return r

print("=== 1. 版本查询 0x0305 (标准 Airoha 心跳命令, 必响应)")
v_ok = False
for conv in ("payload-sum", "header-sum"):
    r = try_send(frame(0x0305, b'', conv == "header-sum"), f"版本查询[{conv}]")
    if r and (b'\x5b' in r.lower() or len(r) > 10):
        v_ok = True
        print(f"   >>> 校验和约定确认: {conv}")
        global_conv = conv
        break
if not v_ok:
    print("   两种校验和约定都无响应 → 串口链路问题(波特率/COM口/接线), 不是 RACE 层")
    sys.exit(1)

def F2(x):
    return frame(x, b'', global_conv == "header-sum")

print("=== 2. loopback change_time 0x1001 (周期 10s/100ms)")
try_send(F2(0x1001) if False else frame(
    0x1001, bytes([0x64, 0x00, 0x64, 0x00, 0x01, 0x00]),
    global_conv == "header-sum"), "change_time")

print("=== 3. loopback start 0x1000 mode=0x02 (ADC0 模拟)")
try_send(frame(0x1000, bytes([0x02]), global_conv == "header-sum"), "start ADC0")
time.sleep(1)
print("   换 DMIC 再试:")

print("=== 4. loopback start 0x1000 mode=0x0B (DMIC_L)")
try_send(frame(0x1000, bytes([0x0B]), global_conv == "header-sum"), "start DMIC_L")

print("=== 5. loopback start 0x1000 mode=0x0D (DMIC_DUAL)")
try_send(frame(0x1000, bytes([0x0D]), global_conv == "header-sum"), "start DMIC_DUAL")

print("""
判读:
  - 版本查询有响应 → 链路 OK
  - change_time 响应 00 → 场景框架接受
  - start 响应 00 → 场景打开成功, 听喇叭/看结果通知
  - start 响应 FF → 看具体原因(interval 0 / 测试进行中 / 场景 open 失败)
  - 全部无响应但版本查询有 → AIR_MHA_KERNEL_ENABLE / MTK flag 编译问题
""")
