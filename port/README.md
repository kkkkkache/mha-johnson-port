# openMHA 算法内核剥离（HiFi 5 移植准备）

从 openMHA 插件框架剥离出的独立 float32 DSP 内核，已与原插件**逐位对拍验证**
（host 上原插件离线输出 vs 移植实现，max|diff| = 0）。

## 目录

```
port/
├── common/mhaport.h        共享工具：dB SPL 换算、一阶滤波器系数、denormal 清零
├── gain/                   静态增益（原 mha/plugins/gain，161 行）
├── delay/                  整数采样延迟线（原 mha/plugins/delay + MHASignal::delay_t）
├── dc_simple/              单带动态压缩（原 mha/plugins/dc_simple，402 行
│                           + libmha 的 o1flt_lowpass/o1flt_maxtrack/o1_lp_coeffs）
└── tests/
    ├── gen_input.py        生成覆盖压缩/限制/扩展三个工作区的测试输入
    ├── ref_*.cfg           原插件参考运行配置
    ├── run_all.sh          一键对拍：./run_all.sh /path/to/openMHA
    ├── harness.c           用移植内核处理 wav（64 样本/块，与原 fragsize 一致）
    └── compare.py          逐样本比对
```

## 内核接口约定（全部一致）

```c
int  <algo>_init(<algo>_t **s, ...);          // 无异常，返回状态码；显式传格式参数
void <algo>_process(<algo>_t *s, float *inplace_buf, unsigned frames);
void <algo>_set_params(...);                  // 热参数；块边界生效语义见各头文件注释
void <algo>_free(<algo>_t *s);
```

- 数据布局：交错（`buf[ch + channels*k]`），**原地处理**（与原版 in-place 一致）
- 无动态分配在 process 路径、无异常、无字符串；C99，仅依赖 libm（exp/log10/pow/fabs）
- 所有参数在 `*_init` 时一次给定，热更新走 `*_set_params`

## 已验证语义细节（移植时最容易踩的坑，均已逐位复现）

1. **dc_simple 电平级联是串联而非并联**：`level = maxtrack(lowpass(pa2dbspl(|x|)))`
   —— maxtrack 的输入是 attack 低通的**输出**（不是原始电平）。
2. **滤波器系数在 double 域计算后截断到 float**（`exp(-1.0/(tau*fs))` 的
   1.0 是 double 字面量）；`10^(g/20)` 同理用 double pow。
3. **每个滤波步骤后做 denormal 清零**（原 make_friendly_number：亚常量→0，
   inf/nan→0）。HiFi 5 上如启用 FTZ/DAZ 硬件模式，可删掉此步并复核对拍。
4. **dc_simple 的 dB SPL 参考是 5e4**（20·log10(5e4·max(|x|,1e-10))，底噪
   -106 dB）；压缩规则为 dB 域分段线性（expansion/comp/limiter 三段，
   连续拼接，g 上限 maxgain）。
5. **参数热更新语义**（原版用 push_config/poll_config 在块边界原子切换）：
   - `dc_simple_set_params` 会重置电平滤波器状态到 65 dB（对应 openMHA 中
     改 tau 后 push 新 level_smoother 的行为）；
   - `dc_simple_set_lines` 只重算折线、`dc_simple_reset_state` 只重置滤波器，
     供需要精确复刻"改 g50 不重置滤波器"语义的场景；
   - `delay_set_delays` 重建延迟线（历史清零，对应原版行为，会有一次不连续）。

## 对拍复现

```bash
cd port/tests
./run_all.sh /path/to/openMHA
# 输出 3 个 PASS（gain/delay/dc_simple，max|diff|=0）
```

## HiFi 5 移植注意事项

- **float32 直移**：HiFi 5 矢量 FP32 性能充足；上述内核为标量 C，
  移植后可用 XO? 矢量化（增益是纯乘法，dc_simple 主循环是乘加+分支）
- **数学函数**：exp/log10/pow 仅出现在参数初始化（set_params）路径，
  process 路径纯乘加——把系数计算留在控制侧，process 保持乘加即可
  （dc_simple 的 `10^(g/20)` 在音频路径上，需用查表或 HiFi 5 数学库）
- **分支**：dc_simple 的三段规则和 maxtrack 的比较分支在 HiFi 5 上
  可用 Select/predication 无分支化（可用幅值大者替代 maxtrack 分支：
  `d = max(a, c1_r*d + c2_r*a)` 数学上不等价，需验证；保守做法保留分支）
- **块大小**：dc_simple 的 levels 缓冲按 `max_block_frames` 预分配
  （对应 openMHA fragsize）；HiFi 5 固定块大小后传同一常量
- **对拍**：移植到 Xtensa 后建议先在 host 上用同一 harness 的输入数据
  跑仿真器（Xtensa ISS），与 port/tests 的参考输出比对（容差 1e-5，
  若启用 FMA/重结合会引入 ~1ulp 级差异）

## 第二批（iir / softclip / levelmeter）

对拍结果（`port/tests/run_all.sh`）：

| 内核 | 最大偏差 | 说明 |
|---|---|---|
| iir | 0 | 逐位一致（含 double 系数/状态与 float 累加顺序） |
| softclip | 1.5e-8 | 1 ulp，来自跨 libm 的 `pow` 差异 |
| levelmeter | 4e-6 dB | float 累加器舍入；用 `compare_lm.py` 独立复算校验（两条分支：环形缓冲 <块长 与 >块长） |

## DSP 侧集成的两个坑（血泪）

### 1. 框架给的是「每声道独立缓冲」，不是交织

```c
/* 一个声道一个缓冲，size 是「单声道」字节数 */
cb[c] = stream_function_get_inout_buffer(para, c + 1);
size  = stream_function_get_output_size(para);   /* per-channel bytes! */
```

移植内核保持**交织 float** 契约（`buf[ch + channels*k]`），由胶水层做
gather（planar→interleaved）/ scatter（interleaved→planar）：

```c
for (c = 0; c < ch; c++)
    for (k = 0; k < n; k++)
        fbuf[k * ch + c] = (float)s[off + k] * (1/32768.0f) * pa_per_fs;
```

另两个同源坑：`stream_function_get_output_size()` 返回单声道字节数（不是总字节数）；
块长可能超过自建 `frames_cap`，必须分块处理。

### 2. 单位：Pa vs 满量程（dc_simple 在板上出噪声的根因）

openMHA 插件工作在**帕斯卡**域（`dB SPL = 20log10(pa*5e4)`），DSP 流是 ±1.0 满量程。
把满量程样本直接喂给电平类算法，所有阈值都失去意义——这就是 `dc_simple` 首次上板
"强噪声 + 音乐被衰减"的原因（它的 g50/g80/expansion_threshold 都在 dB SPL 上）。

胶水层因此提供标定常数：

```c
volatile float g_mha_pa_per_fs = 1.0f;   /* 1.0 FS 读作 94 dB SPL */
```

gather 时 `FS * pa_per_fs → Pa`，scatter 时反向。真实标定：
`pa_per_fs = 10^(dB_SPL@FS/20) / 5e4`，例如满量程 110 dB SPL → 6.31。

启用 `dc_simple` 前必须先把 `pa_per_fs` 标定对，否则保持关闭（默认关闭）。

## 频域线（stft + fftfb）

### port/stft/ — STFT 容器（kissfft 后端）

复刻 openMHA `overlapadd` 容器的全部语义：`1/N` 前置缩放、`n_pad1=(unsigned)(wndpos*(N-M))`、
窗 `w[k]=fun(-1+2k/M)`（分母 M）、`prewnd*=scale_fac`、`postwnd*=1/scale_postfac`、
窗型修正因子（rect ×2 / hamming ×1.08 / blackman ×0.847585）、负移零填充、重叠相加顺序。

两个必须记住的布局差异（照抄 openMHA）：

| 域 | 布局 |
|---|---|
| wave | 交织 `buf[ch + C*k]` |
| spec | **channel-major** `buf[ch*nbins + bin]` |

kissfft 的 plan 分配用 `-include kiss_fft_alloc_cfg.h` 重定向到自建 bump 分配器
（`KISS_FFT_MALLOC=mhp_kiss_alloc`），plan 只从工作缓冲切，**不碰堆**。

对拍（vs 原版 `overlapadd` + identity，fftlen=512/wndlen=256/fragsize=64/hann/pos=0.5）：

```
channels=2 samples=286650  max|ref|=0.299998  max|diff|=1.49012e-07  PASS
```

### port/fftfb/ — FFT 滤波器组分析

移植 `MHAOvlFilter::fspacing_t` + `fftfb_t`（`fftfilterbank`/`fftfbpow` 的基类，
也是多带 `dc` / `multibandcompressor` 的前端）：

- 频率刻度：linear / bark(analytic) / log(=octave) / erb
- 频带布局：center | edge + plateau
- 频带形状：rect / linear / hanning（exp/gauss 未移植，各两行）
- 权重 `w(bin,band)=shape(filtershapefun(scale(bin*srate/nfft)))`、`bin1/bin2` 有效区间
- 带功率 `P=Σ factor·w²·|X|²`（DC 与 Nyquist 的 factor=1，其余 2），`dB=10log10(P/4e-10)`
- `normalize` 时 `w *= nfft/(2·Σw)`

对拍方法：用 `acsave` 把 openMHA 的 `fbpow` AC 变量导出成 txt，与本实现逐帧比较
（`mha.mhachain.acsave.fileformat = txt`）：

```
compared 16632 finite values, 0 inf mismatches, max |diff| = 0.000291824 dB  PASS
```

踩过的坑：`filtershapefun` 的第三段是 `0.5*(f-f_pl_h)/(ef_h-f_pl_h)`（**没有** +0.5），
第四段才是 `0.5*(f-ef_h)/(f_co_h-ef_h)+0.5`，最后必须 throw（不可达）。写错会偏 27 dB。

### 下一步

`overlap_save_filterbank_t`（`fftfilterbank` 的基类，窗形带通 + overlap-save 卷积）
→ `fftfilterbank` → `dc`（多带）/ `multibandcompressor`。

### port/fftbank/ — 时间域 FIR 滤波器组（fftfilterbank 本体）

移植 `overlap_save_filterbank_t` + `smoothspec_t::spec2fir` + `fftfilterbank_t`：

- 带权重当作实数谱 → `spec2fir`（线性相位：逆 FFT、汉宁窗跨 IR 首尾切分、`×1/fftlen`、a-causal 移位）
- `set_ir`：IR 零填充到 fftlen、FFT、**`Hs *= fftlen`**（抵消 FFT 包装的 1/N）
- `process`：块零填充 → FFT(1/N) → 逐带乘 `Hs` → 逆 FFT → **tail 累加型 overlap-add**
  （tail 长度 `fftlen-fragsize`，边界用 `max/min(fftlen-fragsize, fragsize)` 计算）

输出通道布局 `oc = in_channel*firchannels + band`，与 `fftfilterbank_t` 一致。

对拍（vs 原版 `mhachain:[fftfilterbank]`，fftlen=128/fragsize=64/3 带/center/linear/hann/plateau 0，
2 声道进 6 声道出）：

```
channels=6 samples=286650  max|ref|=0.214494  max|diff|=9.68575e-08  PASS
```

两个必须照抄的坑：

1. **`Hs` 要乘 `fftlen`**。`mha_fft_wave2spec` 带 1/N，`update_coeffs` 用 `Hs *= fftlen` 抵消；
   漏掉会让整个滤波器组小 `fftlen` 倍（128 倍，一眼能看出来）。
2. **IR 分割不对称**（openMHA 自身的写法差异，必须照抄）：
   `internal_fir` 里 `wnd2b=W/2, wnd2a=W-wnd2b`，而 `spec2fir` 里 `wnd2a=W/2, wnd2b=W-wnd2a`。
   W 为奇数时这会让窗化阶段头部多 1 个样本、拷贝阶段尾部多 1 个，成品 IR 比对称实现早 1 个样本。
   一开始按对称写，对拍差 14%；交叉相关在 lag=-1 处误差降到 1e-6，从而定位到这个不对称。

未移植：`phasemodel=minimal`（倒谱最小相位）；插件默认是 `linear`，例子链也全用 linear。

### port/dc/ — 多带动态压缩（增益表版，dc 插件）

移植 `dc` 插件（180 行）+ `MHATableLookup::linear_table_t`。

与 `dc_simple` 的关键差异（移植时最容易搞混）：

| | dc_simple | dc |
|---|---|---|
| 电平检测 | `pa2dbspl(\|x\|)` 后 attack→decay | **`x²` 先过一阶低通**（tau_rmslev），再 `pa22dbspl`，再 attack→decay |
| 增益规则 | dB 域三段折线（g50/g80/扩展/限制） | **每通道一张增益表** + 线性插值（表外线性外推） |
| 起始状态 | 电平滤波器 65 dB | rms 滤波器 `10^(65*0.1)*4e-10` Pa²、attack/decay 65 dB |

`pa22dbspl(x) = 10*log10(25e8 * x)`（因为 x 已是平方值）。
`log_interp=yes` 时表项按 dB 存、插值后 `10^(g/20)`；默认 `no` 时表项先转线性增益。

对拍（vs 原版 `mhachain:[dc]`，2 通道 × 1 带，5 点表，linear interp）：

```
channels=2 samples=286650  max|ref|=7.5797  max|diff|=9.53674e-07  PASS
```

坑：`log_interp=yes` 且表范围窄时，沉默段的表外推会把增益放大到 8000 倍以上（原版同样如此），
对拍时要选一张增益有界的表，否则绝对误差没有意义。

未移植：`dc` 的频域处理路径（`dc_t::process(mha_spec_t*)`，需要 `colored_intensity`）；
DSP 链里 dc 在时间域滤波器组之后，走的是 wave 路径。

### port/mband/ — 多带压缩器组合（multibandcompressor）

`multibandcompressor` 不是新 DSP，而是**组合器**：

```
频谱 → per-band 电平(√带功率) → 喂给子压缩器(dc_simple/dc) → 得到带增益
     → dc_afterburn → fftfb_apply_gains 合成回频谱
```

移植后保持同样的分解，复用已验证的 `dc_simple` / `fftfb` 内核，调用方只需把压缩器的
输出交回来。新增了 `fftfb_apply_gains`（合成）与 `dc_afterburn`（drain/conflux/maxgain/mpo
+ 增益平滑低通，参数按 log 频轴插值）。

对拍（vs 原版 `overlapadd → multibandcompressor → dc_simple`，3 带 / 2 声道）：

| dc_simple 设置 | max abs diff |
|---|---|
| unity 增益（g50=g80=0） | 1.5e-7 |
| 真实压缩（g50=10, g80=-10, 展开 3, 限制 75） | 9.1e-7 |

两个坑：

1. **子插件的采样率是「块率」且是 float**：`multibandcompressor` 给子插件
   `fragsize=1, srate = audio_srate/fragsize`。`44100/64 = 689.0625`，传整数 689 会让
   `dc_simple` 的滤波器系数有偏差，对拍从 9e-7 劣化到 2.3e-5。因此 `dc_simple_init`
   的采样率参数改成了 `float`。
2. **afterburn 增益平滑低通起始值为 0**（`o1flt_lowpass_t(tau, srate)` 用默认 startval），
   所以参考实现开机有 0.2 s 的增益爬升，这一步不能省。

### 频域线完成情况

`stft` / `fftfb` / `fftbank` / `dc` / `mband` 全部移植并逐一对拍通过。
`multibandcompressor` 本体即 `mband`，其压缩器由已移植的 `dc_simple` 或 `dc` 承担。

## 第三批（sine / fader_wave）

| 内核 | 源插件 | 对拍偏差 |
|---|---|---|
| `sine/sine_port.c` | sine（163 行） | 3.0e-8（`sin()` 的 libm 差异） |
| `fader/fader_port.c` | fader_wave（144 行） | **0（逐位）** |

**sine**（正弦发生器，板上自测用，不依赖麦克风）
- `phase_inc = f/srate`、`amplitude = 2e-5*10^(lev/20)*√2`（都用 double）
- 块内幅度从上一块末值线性斜坡到当前值（防咔哒）；相位 `+= inc` 后 `-= floor()`；
  `f=0` 时相位归零
- `mix` 语义：`x = x*mix + tone`（mix=0 替换、mix=1 叠加）
- 只写入配置的声道（0 基索引列表）

**fader_wave**（汉宁交叉淡化，调增益无咔哒）
- `ilen = max(1, (unsigned)(srate*ramplen))`，`w[k]=0.5+0.5cos(πk/ilen)`（k<ilen）
- fade 位置从 `ilen-1` 递减到 0，`gain = w[pos]*new + (1-w[pos])*old`
- **上一次 fade 未走完时新目标被挂起**（`can_update(): pos==0` 才采纳），这个延迟语义要照抄

### 两个不需要新内核的插件

- `identity` —— 直通，无代码
- `attenuate20` —— 恒 `×0.1`，等价于 `gain` 固定 −20 dB

### 未移植且不建议强求：`noise`

`noise` 的随机数来自 `std::default_random_engine` + `uniform_real_distribution<float>`，
其具体序列依赖 C++ 标准库实现（libstdc++ / libc++ 不同），无法与参考实现逐位对拍。
需要噪声源时建议用 `sine` 叠几个正弦，或在 DSP 侧自带一个平台内的 PRNG 并接受
"统计等价、非逐位一致"。

## 第四批（equalize / complex_scale_channel）

| 内核 | 源插件 | 对拍偏差 |
|---|---|---|
| `specops/specops_port.c`（equalize） | equalize（140 行） | 8.9e-8 |
| `specops/specops_port.c`（complex_scale） | complex_scale_channel（182 行） | 1.2e-7 |

两者都是逐 bin 的频谱操作，前提仍是那个布局：**spec 是 channel-major** `buf[ch*nbins+b]`
（与波形交织相反）。

- `equalize`：`X *= gains[ch*nbins + b]`，`gains` 是插件那套「每声道一行、fftlen/2+1 项」的线性因子矩阵
- `complex_scale_channel`：选定声道逐 bin 乘复数 `(0.5+0.3i)` 这类因子

配置语法备忘（踩过）：
- 配置语言里矩阵用 **`;`** 分隔行：`gains = [[r0...]; [r1...]]`
- 复数必须带括号：`factor = (0.5+0.3i)`，裸写 `0.5+0.3i` 会报
  "parenthesis '()' missing, or complex number has a space in it"

## 第五批（fir_lp 设计 + level_matching）

| 内核 | 源 | 对拍偏差 |
|---|---|---|
| `firdesign/firdesign_port.c` | MHAFilter::fir_lp + smoothspec_t::spec2fir | 经 level_matching 端到端验证 |
| `levelmatch/levelmatch_port.c` | level_matching（245 行） | 1.8e-7 |

`fir_lp` 的设计手法很特别：**在 fftlen = fs 的 FFT 网格上做**（1 bin = 1 Hz），
谱为 `1`（通带）→ 汉宁过渡带 → `0`（阻带），再逆变换 + 汉明窗截断到 `order` 抽头。
代价是 44100 点变换，**DSP 上应离线设计、以系数表形式烧进固件**，不要在运行时算。

`level_matching` 本身就三步：FIR 低通 → 逐通道对算 dB 差并低通 → 缩放第二个通道。

两个必须照抄的细节（都踩过）：

1. **失配滤波器跑在块率上**，不是采样率
   （openMHA: `channel_pair(..., cfg_.srate/cfg_.fragsize, level_tau_)`）。
   用了采样率会让时间常数慢 64 倍：ref 立刻到 6 dB，我的实现每块只涨 0.0136 dB。
2. **失配滤波器初值是 1 dB**（`o1flt_lowpass_t(..., 1.0f)`），不是 0。

顺带说明：`level_matching` 端到端 1.8e-7 也就间接验证了 `fir_lp` 与参考一致
（FIR 设计错了这里立刻会偏）。

## 第六批（resampling）

`resample/resample_port.c` —— 有理多相重采样器，对拍 **8.9e-8**。

来源：`MHAFilter::polyphase_resampling_t` + `blockprocessing_polyphase_resampling_t`
+ `resampling_factors`/`gcd`/`sinc` + `MHASignal::ringbuffer_t`，也就是 `resampling` 插件的全部。
插件本身只是用两个转换器把子插件夹在中间（outer→inner、inner→outer），移植后由调用方做这个循环，
与 `mband` 对压缩器的处理方式一致。

要点：
- 有理因子 `up/down = resampling_factors(src,tgt)`（gcd 约分）。44100→14700 得 `up=1, down=3`；
  44100→16000 得 `up=160, down=441`，内插率会被抬到 7.056 MHz，滤波器长度随之爆炸——选目标率时留意
- 抗混叠滤波器在**内插率**上设计：`q = nyquist_ratio/max(up,down)`，
  `h[k] = w[k]*sinc(pi*q*(k-(n-1)/2))`，再归一化 `h *= up/sum(h)`（补偿内插后 1/up 的占空比）
- 多相读：`input = now/up`，`conv = now - input*up`，累加 `h[conv]*x[input]` 直到 `conv >= n_irs`，
  然后 `now += down`；读完后丢弃已消费的输入并重基 `now`
- `readable_frames = (contained*up - now + down - 1)/down`，`can_read()` 用它判断

关键坑：**两个方向的 `add_delay` 取值不同**——`outer2inner = true`、`inner2outer = false`
（`resampling.cpp` ctor 里写死的）。都用同一个值会导致整段音频错位（我一开始两边都用 false，
对拍差 0.57，是纯延迟偏移）。

## 第七批（gtfb_analyzer）

`gtfb/gtfb_port.c` —— 复数伽马通滤波器组分析器，对拍 **2.7e-7**（128 输出声道）。

好消息是它的 DSP 很简单，整个插件就是：

```
x0        = norm_phase[band] * x          (复数乘实数)
state[i]  = state[i]*coeff[band] + (i==0 ? x0 : state[i-1])
y         = state[order-1]
```

即 `order` 级**复数一阶滤波器串联**（原实现用递归 `filter_complex()`），每帧每声道每带跑一遍。

**系数不在插件里算**：`coeff` / `norm_phase` 是配置数据（通常由 Matlab 验配/分析脚本离线生成），
所以 DSP 上同样是一张表。测试用的 32 带系数取自 `examples/35-hearing-loss-simulation`
（`gtfb_coeff.txt` / `gtfb_norm.txt`）。

输出打包（插件文档 gtfb_analyzer_cpp:49）：
```
ch0_b0_re ch0_b0_im ch0_b1_re ch0_b1_im ... 
```
即 `out_channel = (channel*bands + band)*2 + {0,1}`，2 声道 × 32 带 → 128 声道。

`gtfb_simd`（523 行）是同一算法的 SIMD 优化版，`gtfb_simple_bridge`（473 行）是桥接版；
两者都能用这个内核 + 各自的打包逻辑拼出来。

## 第八批（adaptive_feedback_canceller）

`afc/afc_port.c` —— 声反馈自适应消除器（预测误差法），整批里最难的一个。
对拍两层：**层1** 1:1 转录 `tests/afc_ref.c` 对 openMHA 原插件：ERR/power/estim 三个 AC 变量
**4134 块逐位一致**，B 系数差 ~4e-9（参考 .so 的 FP contraction/FMA 不可复现，见下）；
**层2**（自动化）移植 vs 转录：闭环自适应 6.5s 全文件 **max|diff| = 0**（run_all 已接入）。

算法结构（`afc_forward` / `afc_backward` 两段 API，中间留给 DSP 的前向通路）：

```
ERR = MIC - FB_est(上帧)  →  delay_fwd  →  [前向通路: 增益/压缩...]  →  LS
LS → white_LS = delay_update(LS)  →  NLMS 更新 B[tap]（环形窗 + power 归一）
LS → delay_roundtrip → FIR_B → FB_est(下帧)      输出 = LS（无附加延迟）
```

本批抓到的坑（按毒性排序）：

1. **B 初始为全零，不是 identity**。`filter_t(1,1,ntaps)` 构造是 identity，但插件 ctor 里
   `FBfilter_estim[ch].B[0] = 0.0`（afc.cpp:82）显式清零。B=identity 时 FIR 直接透传 LS，
   闭环会临界不稳定（ERR[k]=MIC[k]-ERR[k-L] 极点在单位圆上），对拍必然炸。定位手段：
   用 `debug_mode=yes` + `acsave` 插件把 ERRsig/current_power/estim_err/FBfilter_estim
   逐块 dump 成 txt，与转录版逐变量找首发散块。
2. **延迟线的读位置必须跨块持久**。`MHASignal::delay_t::pos` 是成员状态；移植第一版把
   `pos` 写成 delay_inplace 的局部变量——每块从 0 重来。delay=16/64（整除块长 64）时碰巧
   正确，delay=127 时整个白化通路错位。这是「块率处理的状态生命周期」坑的又一例。
3. **memsize 必须与 init 布局严格一致**。CARVE 序列每段有对齐垫，memsize 手工加总曾少算
   3 个 delay 线的 +1 槽位。现已改为 `afc_layout()` 单一布局函数，memsize 和 init 共用。
4. **闭环自适应的对拍标准**：任何 1ulp 级数值差（编译器 FMA 契约不同）会被闭环指数放大，
   6 秒后输出完全失相关。所以参考必须是同语义的转录（层2），层1 用 AC 变量逐块比对来锁定
   语义正确性。纯开环（blocks_no_update 巨大）的配置本身是临界不稳定回路，也不能做判据。

配置语义：`delay_roundtrip = measured_roundtrip_latency - fragsize`，
`delay_update = measured_roundtrip_latency - 1`（per-channel 向量在移植里统一为单值）。
`use_lpc_decorr` 在参考里是未完成的 stub（白化滤波器恒等、white_ERR 恒零 → 不更新系数），
移植如实保留。调试变量 FBfilter_estim/ERRsig 经 AC 空间发布的机制未移植（DSP 上无意义）。

## 第九批（noise_psd_estimator + smooth_cepstrum 降噪对）

`nr/npest_port.c` + `nr/nsc_port.c` —— 官方示例 07 的单通道降噪链，对拍 **PASS @1e-6**
（16kHz 单声道、overlapadd 512/256、全部默认参数；残差 ~1e-8 是 alpha_prev 长平滑链的
1ulp 漂移）。

`npest`（Gerkmann-Hendriks SPP 噪声 PSD 估计，246 行）逐元素纯标量，很直白：
`pow = 0.0025·|X|²·5.2429e7`，前 5 帧累加平均，之后 GLR 决策（先验 q、xiOpt=15dB）得到
语音存在概率 PH1，`noisePow = 0.8·noisePow + 0.2·(PH1·noisePow + (1-PH1)·pow)`。
内部每元素 double 累加、float 存储。

`nsc`（cepstral smoothing，465 行）是本批的复杂点，链路：

```
gamma_post → xi_ml → λml = log(noisePow·max(xi,xi_min)) → IFFT → 倒谱
→ win_f0 窗平滑 → 基频搜索（q∈[fs/300, fs/70]，选 alpha=0.15 的倒谱带）
→ alpha_hat = 0.96·alpha_prev + 0.04·alpha_const（分段稳态值）
→ lambda_ceps = α·prev + (1-α)·ceps（时间平滑）→ FFT → exp(κ+·) → λspec
→ xi_est = max(λspec/noisePow, xi_min) → Wiener 增益（min -17dB）→ 频谱逐 bin 乘
```

坑与要点：

1. **`mha_fft` 缩放约定**：`forward_scale` = 不缩放的正变换，`backward_scale` = ×1/N
   （mha_signal.cpp 1332/1164）。 kissfft 对应 `kiss_fftr`（正，不缩放）/`kiss_fftri`
   （逆，无 1/N，需自乘）。
2. **`kiss_fftr` 只能正向**——逆变换误用它会在每帧报 "improper alloc"（kiss_fftr.c:70
   检查 substate->inverse）。逆用 `kiss_fftri`，且只吃 0..N/2 的半谱（实信号 Hermitian
   隐含镜像），镜像不用手工填。
3. **arena 不能共用**：stft 和 nsc 各自 `mhp_kiss_arena_reset` 会互相擦掉对方的 plan；
   每个 FFT 使用者要独立 arena。
4. **q_high 频率上限**：搜索范围 [fs/f0_high, fs/f0_low] 必须落在 nbins 内
   （fs=16000/fftlen=512 → q_high=228 < 257 ✓；44.1k/512 会越界——原插件直接越界读，
   移植里 clamp 到 nfreq-1）。
5. lambda_ml 里 log 的入参恒正（noisePow>0、xi≥xi_min>0），`mhaport_friendly` 兜底 NaN/Inf。

参考配置（官方示例 07 原样）：16kHz、fftlen=512、wnd 512 exp 0.5、fragsize=256、
`overlapadd` 框架 + `[noise_psd_estimator smooth_cepstrum]` 链，全部默认参数。
两插件间的 AC 空间 `noisePow` 传递在移植里是 `npest_noise_pow()` 指针直连。

## 第十批（adm 波束形成 + windnoise 风噪检测）

### adm —— 自适应一阶差分麦克风

`adm/adm_port.c` + `adm/adm_design.c`（源码 `adm.cpp` 438 + `adm.hh` 397 行）。
每输出通道一个 ADM（一对前/后麦）：

```
delayed_front = SubDelay(front)      # 间距 dist/340*fs，整数部分走延迟线，
delayed_back  = SubDelay(back)       # 小数部分走一阶递归低通（@2000Hz 设计）
front_facing  = front - delayed_back
back_facing   = back  - delayed_front
comb          = front_facing - beta * back_facing
beta 自适应（每 adaptation_ratio 帧）：
    lp_bf  = LP_FIR(back_facing);  lp_res = LP_FIR(comb)
    power  = power*pc + (1-pc)*lp_bf^2      pc = exp(-1/fs/tau_beta)
    beta  += mu * lp_bf * lp_res / power;   beta = clamp(|beta|,0,1)
out = Decomb_FIR(comb)
```

系数设计复用已验证的 `firdesign_spec2fir`（同一套 spec2fir 语义）：
LP 是 5 kHz 通带 / 5–6 kHz cos² 过渡 / 6 kHz 以上全阻，decomb 是
`1/max(1-k/f_min, max(1.9*sin(0.5πk/f_max), k>f_max))` 的去梳状补偿，
两者都 hamming 窗、设计栅格 fftlen = fs（一 bin 一 Hz）。

抓到的坑：

1. **`spec2fir` 输出长度 = 窗长，不是 order+1**。`MHAWindow::fun_t(order,...)`
   的 num_frames 是 `order`，所以 `adm_fir_lp` 返回 `order` 个系数；而
   `Linearphase_FIR(order)` 只取前 `order/2+1` 个且按 order 阶对称处理。
   移植里照抄（fir 缓冲给 order+1 也不会错，多出的那个不被读）。
2. **对拍基准必须是「裸 ADM<> 类」，不是插件**。插件跑在 `transducers` 里，
   定标增益的 float 往返会在 beta 这个混沌闭环里被放大：插件 vs 裸类在
   6.5 s 处差 1.4e-2，而裸类 vs 移植全程只差 **9e-8**。为此写了个 C++ 探针
   （直接 `#include "adm.hh"` 实例化 `ADM<float>`，链接 `libopenmha.dylib`）
   取逐帧 beta 真值：**152434 帧最大漂移 3.0e-8**，从第 1676 帧起才有 1 ulp 差。
3. **自动化基线用 mu_beta=0 冻结 beta**（`ADM_MU=0`）：闭环一冻结，浮点误差
   不再放大，全文件 2.98e-7 稳定通过，管线（延迟线/两级 LP/去梳状）得到精确覆盖；
   自适应数学由上面的 beta 轨迹单独覆盖。
4. 延迟线读位置、memsize/init 布局一致性同 afc 批的教训（本次一次写对：
   布局全部由 `adm_memsize` 一处推导）。

配置语义（官方示例 02）：4 麦 → 2 ADM，`front=[0 1] rear=[2 3]`，
`distances=[0.0149 0.0149]`，`lp_order = decomb_order = 128`，
`mu_beta=1e-4`，`tau_beta=50e-3`，`beta=-1`（自适应），`adaptation_ratio=1`。
`beta>=0` 时固定 beta 不更新（照抄）。

### windnoise —— 风噪检测与通道替换

`windnoise/wn_port.c`（211 行），频域原地处理，对拍 **1.2e-7**。

```
pow  = 0.0025*|X|^2                       # MHASignal waveform_t::powspec
PSD  = alpha*PSD + (1-alpha)*pow           alpha = exp(fragsize/-(tau*srate))
quotient[ch] = sum_low(PSD) / sum_broadband(PSD)
    broad-band 权重：内部 bin 1，两端 bin 0.5（梯形）
    low     权重：k < ceil(freq2bin(fc)) 时为梯形权重，否则 0
detected[ch] = quotient[ch] > 10^(threshold_dB/20)
替换：若各通道 quotient 不全等，用 quotient 最小的通道频谱覆盖其它所有通道；
      全等则不动
```

默认：`tau=1 s`、`fc=500 Hz`、`threshold=-1 dB`、`diffsum` 检测器。
原插件的 `UseChannel_LF_attenuation` / `LowPassWindGain` 在默认 diffsum 路径里
不参与，未移植（如需 LF 衰减可补，逻辑已明确）。
接入位置：STFT 之后、降噪/压缩之前；`detected` 可作为下游（指向性退回全向）的开关。

## 第十一批（mha_chain —— 算法集合与标准处理链）

`chain/mha_chain.{h,c}` 把前面的内核按**助听器标准处理链**装起来，每个算法一个独立开关：

```
in (input_channels)
  +- [BEAM]      自适应差分麦克风            in_ch -> channels   (adm)
  +- [DC]        dc_simple                                        (dc_simple)
  +- [AFC]       反馈消除，前半                 afc_forward
  +- [STFT]      分析                        |
  |    +- [WINDNOISE]  风噪检测+通道替换      | 共用一次
  |    +- [NOISE_RED]  npest + nsc           | FFT 对
  |    +- [BANDS]      fftfb->mband->apply   |
  +- [STFT]      合成                        |
  +- [AFC]       反馈消除，后半                 afc_backward
  +- [LIMITER]   softclip
out (channels)
```

### 三个设计决定（都有代价，写清楚）

1. **频域阶段共用一次 STFT**，而不是每级各跑一次 overlap-add。这样是 1 次 FFT 对
   而不是 3 次、1 次窗叠加而不是 3 次——真实助听器就是这样做的。代价：它不再等价于
   「串三个独立 `overlapadd` 实例」的 openMHA 配置。各阶段单独已对过各自插件，
   整链用 `chain_test` 的集成测试覆盖。

2. **`pa_per_unit` 是链级的**，入口换算成 Pa、出口换算回去，所有电平域阶段
   （dc_simple / 频带压缩 / 限幅前的电平判断）都在 Pa 域工作。默认 1.0 表示
   1.0 FS = 94 dB SPL；实际标定取 `10^(dB_SPL@FS/20)/5e4`。

3. **限幅器在出口换算之后**（FS 域）。输出保护必须对 DAC 满量程，而不是对 Pa。
   softclip 的 `start_db` 是相对 2e-5 Pa 的 dB，所以 0.6 FS 的阈值写 89.5 dB。

### 本批抓到的 bug（两个是真的内核 bug，不是接线问题）

1. **`nsc_memsize()` 少算一个数组**：layout 按 10 个 `nfreq*ch` 浮点区算，init 里实际
   carve 了 11 个（`noise_pow ... lambda_spec`）。nsc 因此每次越界写，在 chain 里正好
   覆盖相邻的 fftfb 权重表 → band1 的权重变成 NaN。这个 bug 在对拍里没暴露，因为
   harness 里 nsc 是单独 `malloc`，越界写进了分配器的 slack。**教训：只要内核被
   拼进一块大内存，每个 `*_memsize()` 都必须和 init 的 carve 列表逐项核对。**

2. **`gain_init_inplace()` 把增益清成 0**（memset 后没设 identity），默认是静音而不是
   0 dB。任何忘记调 `gain_set_gains()` 的链路会变哑。已改为 identity。

3. **STFT 不能无条件跑**：全关时必须跳过频域块，否则窗叠加带来延迟和整形，
   「全关 = 直通」不成立。

4. **AFC / STFT 要求块长严格等于 hop**：它们没有 frames 参数，实例是按 fragsize 建的。
   caller 给的块不是 hop 整数倍时，尾块必须补零到 hop 再处理，否则越界。

### 产品级鲁棒性（DSP 上必需）

- **非有限值兜底**：一个 NaN 进了递归状态（STFT 的 overlap-add 历史、滤波器状态、
  AFC 的 tap）就永远出不来。链出口把非有限值换成静音并计数
  （`mha_chain_nfc_count()`），让坏参数降级而不是毁掉整场会话。
- **AFC 发散阀**：tap 超过 1e3 就重启消除器（`mha_chain_afc_recoveries()`）。
  注意 **AFC 只在真实声反馈闭环里收敛**；离线开环驱动时它追一个不存在的反馈信号，
  这个计数会涨，属于预期。

### 验证

`tests/chain_test.c`：
- 全关 → **逐位直通**（硬断言，`pa_per_unit=1` 时才能精确可逆）
- 逐阶段单开 → 有限、有界、无兜底触发
- AFC → 闭环测试（注入 0.35 / 263 样本延迟的反馈），断言「发散 ≠ 失控」
- 整链 → 全程有限、输出在输出域内、兜底计数为 0

内存：4 带 + 全部阶段 2 通道 = **96.8 KB + 65.7 KB kissfft arena**（16 kHz / fftlen 512）。
这是给 DSP 侧 `FUNCTION_MHA_KERNEL_MEMORY_SIZE` 用的实测数字，不再是 16 KB。

### 与 DSP 框架的接线

`mha_chain` 是纯 C、无堆、单块内存。`sdk_stage/mha_kernel/mha_kernel_stream.c` 里
planar gather/scatter、i16/i32 转换、`g_mha_pa_per_fs`、RACE 实时增益都保留，
把中间那段硬编码的 `gain -> delay -> iir -> softclip` 换成 `mha_chain_process()`，
并用 `mha_chain_set_enabled()` 暴露每级开关（RACE 命令加一个阶段位掩码即可）。

## 第十二批（按标准链校正）

上一批的 chain 结构对了，但有三处实质不符合。逐条修完。

### ① WDRC 原来是空的 —— 已接入 `dc`

`cout` 之前是 `lvl` 的复制，所以增益恒为 1，压缩根本没发生。现在：

```
fftfb 分带电平 ──→ dc（逐带压缩规则：按听力图增益表 + RMS/attack/decay）
                   ──→ gains = cout/lvl ──→ [可选 mband_burn: MPO/drain]
                   ──→ 逐 bin 应用到频谱
```

增益表是**验配数据**（`bands.gain_table_db`，`table_len × bands × channels`，
输入电平栅格 `gt_min_db`/`gt_step_db`）。默认无表 = unity。

实测（prescription +30dB@0-30、+10@60、0@90、−10@120 dB SPL）：

| 输入 | 增益 |
|---|---|
| 20 dB SPL | +30.0 dB |
| 40 dB SPL | +28.4 dB |
| 70 dB SPL | +12.0 dB |
| 95 dB SPL | +0.9 dB |

**`mband_burn` 改为可选**（`bands.mpo_stage`，默认关）。它的
`drain/conflux/maxgain/mpo` 也是验配数据，用编造的值会让 `limited` 恒饱和到
`maxgain` 并当成增益施加（实测 +40 dB 的错误提升）。MPO 安全由末级 `softclip` 兜住。

### ② 启动 200ms 淡入 —— 已消除

`mband_burn` 的 `lp_state` 和 `dc` 的 RMS 状态都从 0 起，导致每块会话开头静音并
淡入（实测第 0 块 −175 dB、第 1 块 −24 dB）。现在 `lp_state` 种为 1.0、`dc`
调 `dc_reset_state()` 种到 65 dB SPL。实测第 1 块即满幅。

### ③ 延迟超标 —— 默认值已改

STFT 往返延迟 = hop = fftlen/2（实测）。默认按采样率选窗：

| 采样率 | fftlen | hop | 实测延迟 |
|---|---|---|---|
| 16 kHz | 256 | 128 | **8.00 ms** |
| 32 kHz | 512 | 256 | **8.00 ms** |
| 48 kHz | 512 | 256 | **5.33 ms** |

延迟断言已进 `chain_test`（三个采样率都 ≤ 10 ms）。

### ④ 顺序 —— DC 与风噪检测前置

新顺序：`DC → 风噪检测 → BEAM → AFC → STFT(NR/BANDS) → LIMITER`

- **DC 移到最前**，在麦克风通道上做（直流偏置会污染自适应波束形成器）。
- **风噪检测移到 BEAM 之前**：差分波束形成器会放大低频风噪并据此错误收敛。检测走
  独立的**只分析不重建** STFT，因此**不增加音频延迟**，只有一帧控制滞后；检出风噪时
  波束形成退回全向（前麦直通）。这是产品里的标准做法。

### 本批抓到的一个真 bug（第三次同类）

`dc_memsize()` 少算了 `nch * sizeof(dc_table_t)` 描述符数组（只算了增益表存储），
在 chain 里 `dc` 越界写坏相邻块。症状是**偶发**的：同一份代码有时输出 −22 dB、
有时 1e9，因为越界写落在哪取决于分配布局。

定位手段值得记下来：
- ASan/UBSan **抓不到**（越界仍在同一个 `malloc` 块内）
- 金丝雀在 init 期也抓不到（越界发生在 process 期）
- 有效的是**块间金丝雀**：chain init 里在每个阶段块尾放 64 字节 0xA5，process 入口
  校验 → 直接点名「slot 9 尾被后一个阶段覆盖」

同类问题此前已出现两次（`nsc_memsize` 10→11、`afc_memsize` delay+1）。结论：
**只要内核被拼进一块大内存，每个 `*_memsize()` 都必须与 init 的 carve 列表逐项核对**，
最好由 layout 函数统一推导（chain 本身已是这样，但被复用的内核不是）。

### 现在的状态

`chain_test` 全部断言：

```
ok   全关 -> 逐位直通
ok   逐阶段单开 -> 有限、兜底 0 次
skip AFC 开环（闭环另行验证）
ok   AFC 闭环：发散不等于失控
ok   延迟 @16k/32k/48k: 8.00 / 8.00 / 5.33 ms
ok   WDRC: 轻声 28.4 dB > 大声 3.0 dB
ok   整链：全程有限、峰值在输出域内、兜底 0 次
```

14 个内核对拍数字与改动前**完全一致**，说明这些改动没有动任何内核的数值语义。

## 第十三批（补 DC 阻断 + 修正命名）

### 更正：`MHA_STAGE_DC` 原来是错的

`dc_simple` 是**宽带动态压缩器**（规则含扩展区/压缩区/限幅区），不是去直流。
我之前把它当 DC 阻断、并按「直流会污染自适应滤波器」给它排到最前，论证是对的，
但论证的对象根本不是这个阶段。已改名：

- `MHA_STAGE_DC` → **`MHA_STAGE_COMP`**（`cfg.dc` → `cfg.comp`）
- 新增 **`MHA_STAGE_HPF`**：真正的 DC 阻断/亚音速高通，链的第一级

顺带明确：**「安静环境扩展」不是缺口** —— 它在 `dc_simple` 的规则里
（`expansion_threshold` / `expansion_slope`），开 `MHA_STAGE_COMP` 就有。

### 新增 `MHA_STAGE_HPF`

用已对拍验证的 `iir` 内核做一阶高通：

```
R = 1 - 2*pi*fc/fs,  b = [1, -1],  a = [1, -R],  fc 默认 20 Hz
```

实测（`chain_test` 已固化断言）：

| 输入 | 输出 |
|---|---|
| 纯直流 0.300 | **rms 2e-6（−104.6 dB）** |
| 1 kHz，0.1 幅值 | **+0.03 dB**（通带无损失）|
| 20 Hz 转角 | **−3.0 dB**（转角正确）|

为什么必须有它：麦克风/ADC 的直流偏置**不共模**，两个麦各自的偏置不同，波束形成的
差分**不会抵消**；而 `dc` 压缩规则量的是电平，直流会把测量电平抬高造成系统性过压缩。

注意这不是移植件：**openMHA 没有 DC-blocker 插件**，所以这一级没有「与原插件对拍」
这一说，它按标准一阶高通实现并在链内做了行为断言。

### 现在的阶段顺序

```
HPF（DC 阻断）→ COMP（宽带压缩）→ [风噪检测] → BEAM → AFC → STFT(NR/BANDS) → LIMITER
```

### 剩余缺口（准确版）

| 项 | 是否标准链的 signal-path 块 | 状态 |
|---|---|---|
| DC 阻断 | 是，必备 | ✅ 本批已补 |
| 频率下移 | 可选（重度高频损失机型） | `fshift` 已移植，未接入 |
| AGC-O | 多数现代架构无独立一级，WDRC+MPO 覆盖该职能 | 不算缺口 |
| 安静环境扩展 | 是 | ✅ 在 `dc_simple` 规则内 |
| 场景分类/程序切换 | **否**，是控制层 | 不属于链路缺口 |
| 麦克风标定/失配补偿 | 是运行前提，非算法块 | 配置项，需产线数据 |

`chain_test` 现有 11 条断言全过，14 个内核对拍数字仍与改动前完全一致。
