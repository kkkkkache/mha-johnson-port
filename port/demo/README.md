# openMHA web-GUI demo

3 steps, 3 terminals (or use the one-liner below):

```bash
# 1. start mha with a demo chain (silent realtime loop, TCP 33337)
cd port/demo
MHA_LIBRARY_PATH=~/.local/lib/openmha-plugins \
DYLD_LIBRARY_PATH=~/work/openMHA/mha/libmha/arm64-Darwin-clang \
  ~/work/openMHA/mha/frameworks/arm64-Darwin-clang/mha "?read:demo.cfg" &

# 2. start the web GUI (HTTP 8080, proxies to TCP 33337)
python3 webgui.py          # from the repo root

# 3. open http://127.0.0.1:8080/
```

The page auto-generates one control per parser entry: sliders from `?range`,
checkboxes for bools, collapsible sections per plugin, the active chain shown
at the top.  Dragging a slider sends `path=value` over the TCP interface --
the same configuration language the .cfg files use -- and the change takes
effect at the next audio block boundary.

Useful bases:
- `python3 webgui.py 127.0.0.1 33337 8080 mha`         (plugins only, default)
- `python3 webgui.py 127.0.0.1 33337 8080 ""`          (add io/cmd framework entries)
- `python3 webgui.py 127.0.0.1 33337 8080 mha.dc_simple` (one plugin only)

 Audible variant: in demo.cfg set `iolib = MHAIOPortAudio` (and pick a device
 via `io.name` if you have several), then re-run step 1.

 Stop everything: `pkill -f webgui.py; pkill -f "Darwin-clang/mha"`.
