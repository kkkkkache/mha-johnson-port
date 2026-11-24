# openMHA Port 算法内核说明

> 本文档说明 `port/` 目录下的 C99 算法内核:每个内核对应哪个 openMHA 插件、实现了什么算法、
> 在标准助听器链路中处于什么位置、参数多少、验证到什么程度。
>
> 验证口径统一为**逐样本对拍**:同一输入 wav 分别驱动"原 openMHA 插件(离线)"与"移植内核",
> 比对各采样点差的绝对值最大值(`port/tests/compare.py`,容差 1e-4)。
> 常见残差 1e-7~7e-7 来自 FFT 实现不同(kissfft vs libmha 自带 FFT)的舍入差异。

---

## 1. 总览

`port/` 把 openMHA 的插件框架剥掉,只留 DSP:无框架、无异常、无堆分配(process 路径)、
C99 + libm。目标平台是 Cadence HiFi 5 DSP,先在宿主(PC/macOS)验证数值一致性和实时可行性。

### 1.1 三层结构

```
port/
├── chain/          mha_chain:标准助听器处理链(把下面各内核按真实 HA 顺序编排)
├── rt/             rt_chain:JACK 实时壳(采集 -> 链 -> 播放,本机试听/实测)
├── common/         共享工具:dB SPL 换算、一阶滤波器系数、denormal 清零
├── tests/          对拍测试(生成输入 / 参考配置 / 逐样本比对 / 集成测试)
└── <算法名>/       各算法内核(见下节)
```

### 1.2 内核统一接口

```c
int  <algo>_init[_inplace](void *mem, size_t bytes, <algo>_t **s, ...);
void <algo>_process(<algo>_t *s, float *inplace_buf, unsigned frames);
int  <algo>_set_params(<algo>_t *s, ...);   /* 热参数,块边界生效 */
void <algo>_free(<algo>_t *s);              /* 多为空:内存由调用方 arena 提供 */
```

- 内存:调用方给 arena(`*_memsize()` 返回所需字节),内核不在 process 中分配
- 布局:时域**交错**(`buf[ch + channels*k]`),频域**channel-major**(`buf[ch*nbins+bin]`)
  ——两者刻意区分,与原 openMHA 的 `mha_wave_t` / `mha_spec_t` 一致
- 数值:float32 运算,但系数、IIR 状态、部分中间量按原版保留 **double**(见第 5 节坑位)

---

## 2. 标准助听器链路(mha_chain)

### 2.1 信号流

```
in (input_channels)
  |
  +- [HPF]        抗直流/次声高通 1 阶          ← 自研(openMHA 无对应插件)
  +- [BEAM]       自适应差分麦克风(ADM)        in_ch -> channels
  +- [COMP]       dc_simple 宽带动态压缩        Pa/SPL 域
  +- [AFC]        自适应反馈消除,前半段
  |
  +- [STFT]       分析(一次)                    \
  |    +- [WINDNOISE]   风噪检测 + 干净通道回退     |
  |    +- [COHERENCE]   双耳相干滤波(ex17 coh)     | 共享同一对
  |    +- [NOISE_RED]   PSD 估计 + 倒谱 Wiener      | 分析/合成变换
  |    +- [BANDS]       fftfb -> WDRC -> 逐带应用   |
  |    +- [FSHIFT]      量化频移(抗啸叫)          |
  +- [STFT]       合成(一次)                    /
  |
  +- [AFC]        自适应反馈消除,后半段
  +- [LIMITER]    softclip 软限幅
out (channels)
```

设计要点:

- **共享 STFT**:频域五级共用一对 FFT(真实助听器做法),省 2/3 的 FFT 和窗重叠加
- **AFC 横跨前向路径**:前半在频域块前、后半在后,中间整段是它要学习的"前向传递函数"
- **每级独立开关**:`mha_chain_set_enabled(stage, on/off)`,只在执行层门控,
  内存布局在 init 时定型,运行时不移动
- **确定性内存**:`mha_chain_memsize()` + `mha_chain_arena_memsize()` 描述全部占用,
  `mha_chain_init()` 从调用方内存中切分,无堆
- **非有限值护栏**:输出端 NaN/Inf 替换为静音并计数(`mha_chain_nfc_count()`),
  坏参数退化为静音段而不是污染整个会话

### 2.2 级与内核的对应

| 级 | 内核 | 说明 |
|---|---|---|
| `MHA_STAGE_HPF` | iir | 自研:1 阶高通。openMHA 无 DC-blocker 插件,但 ADM 的差分不抵消共模直流偏移,必须加 |
| `MHA_STAGE_BEAM` | adm | 需 ≥2 组麦克风前/后配对 |
| `MHA_STAGE_COMP` | dc_simple | 宽带压缩(含扩展区/压缩区/限幅区三段) |
| `MHA_STAGE_AFC` | afc + nlms | 反馈消除,样本域延迟参数需按实测环路标定 |
| `MHA_STAGE_WINDNOISE` | windnoise | 风噪检测(保护逻辑,本身不改音色) |
| `MHA_STAGE_COHERENCE` | coherence + fftfb | 严格 2 通道;频带划分复用 BANDS 的 fftfb 实例 |
| `MHA_STAGE_NOISE_RED` | nr(npest+nsc) | 单通道 PSD 估计 + 倒谱平滑 Wiener |
| `MHA_STAGE_BANDS` | fftfb + mband + dc | 分频 → 带功率 → 查增益表 → 逐带应用;无表则单位增益 |
| `MHA_STAGE_FSHIFT` | fshift | 频域 bin 搬移 + 相位累积 |
| `MHA_STAGE_LIMITER` | softclip | 输出保护,阈值在调用方满度域 |

### 2.3 采样率

全链无硬编码采样率,所有内核在 init 时用 `cfg.srate` 参数化。换采样率 = 改一个参数重新 init。
但以下几处是**样本域**参数,换率必须同步重算:

| 项 | 说明 |
|---|---|
| `cfg.afc.d_forward / d_roundtrip / d_update` | 单位是样本数,随采样率折算 |
| ADM 的 `lp_fir / decomb_fir` | 离线按目标采样率设计(`adm_design_*`),换率需重新设计后烧表 |
| FFT 长度 | `cfg_default` 已自适应:≥32k 用 512 点,否则 256 点;两者 hop 都满足 COLA |
| rt_chain 的 `HOP/FFTLEN` | 编译期常量;要求 JACK period 能整除 hop |

不支持运行中改采样率(结构参数,init 时定型)。

---

## 3. 内核清单

### 3.1 时域内核

| 内核 | 源插件 | 算法 | 验证 |
|---|---|---|---|
| `gain` (115 行) | gain | 逐通道静态增益,dB 转线性 | max\|diff\| = 0 |
| `delay` (130 行) | delay / `MHASignal::delay_t` | 逐通道整数采样延迟环 | 0 |
| `fader` (122 行) | fader_wave | 无咔嗒声的增益交叉淡变(Hann 斜坡) | 0 |
| `iir` (115 行) | iirfilter / `iir_filter_t` | 通用 IIR,直接 II 型;**系数与延迟线保持 double** | 0 |
| `softclip` (103 行) | softclip | 软限幅(增益滤波部分) | ≤3e-7 |
| `sine` (88 行) | sine | 正弦测试信号发生器 | 0 |
| `levelmeter` (117 行) | levelmeter / `async_rmslevel_t` | 宽带 RMS / 峰值表(环形缓冲) | 同族 ≤3e-7 |
| `levelmatch` (138 行) | level_matching | 通道对之间电平匹配(低通测电平 + 增益) | 同族 ≤3e-7 |
| `resample` (280 行) | resampling / 多相重采样 | 有理数多相采样率转换(含 gcd/sinc 因子设计) | ≤3e-7 |
| `gtfb` (120 行) | gtfb_analyzer | 复数 Gammatone 滤波器组(级联一阶复极点) | ≤3e-7 |
| `dc_simple` (300 行) | dc_simple | 宽带动态压缩(三段折线:扩展/压缩/限幅) | 0 |
| `dc` (222 行) | dc + `linear_table_t` | 带增益表的多带压缩(按带电平查表) | 0 |
| `nlms` (215 行) | nlms_wave | NLMS 自适应滤波(AC 变量换成显式参数) | 0 |

### 3.2 频域内核

| 内核 | 源插件 | 算法 | 验证 |
|---|---|---|---|
| `stft` (912 行) | overlapadd + `MHASignal::fft_t` | STFT 分析/综合(**kissfft** 后端),窗/缩放逐条复刻 | 间接(nr/adm/wn/coh/fshift) |
| `fftfb` (274 行) | `MHAOvlFilter::fspacing_t/fftfb_t` | FFT 滤波器组:频率尺度/带形/权重/带功率/逐带应用 | 经 BANDS、COHERENCE |
| `fftbank` (278 行) | fftfilterbank / `overlap_save_filterbank_t` | 由 fftfb 权重驱动的时域 FIR 滤波器组 | ≤3e-7(独立对拍) |
| `specops` (32 行) | equalize + complex_scale_channel | 逐 bin 谱域增益/复数缩放 | 同族 ≤3e-7 |
| `mband` (166 行) | multibandcompressor | 多带压缩胶水层(带电平 <-> 伪样本 <-> 逐带增益) | 经 BANDS |
| `windnoise` (103 行) | windnoise | 风噪检测(低频能量比)+ 干净通道替换 | 1.2e-7 |
| `fshift` (135 行) | fshift | 量化谱频移:bin 搬移 + 每块相位累积 | **3.0e-7**(df 正负两向) |
| `coherence` (293 行) | coherence | 双耳相干滤波:IPD/谱两种平均 → 映射 → 增益 → 延迟环 | **6.7e-7** |

### 3.3 空间与自适应

| 内核 | 源插件 | 算法 | 验证 |
|---|---|---|---|
| `adm` (284 行) | adm | 自适应差分麦克风:双麦差分 + 自适应 beta 梯度 | 3.0e-7(mu_beta=0) |
| `afc` (262 行) | adaptive_feedback_canceller | 反馈消除:预测误差法 + 逐带 NLMS | 0(1:1 转录对拍) |
| `firdesign` (158 行) | `fir_lp` / 谱域设计 | ADM 用的 FIR 离线设计(host 侧,结果烧表) | 间接(ADM 使用) |

### 3.4 支撑

| 内核 | 作用 |
|---|---|
| `nr` (378 行) | `npest`(噪声 PSD 估计,递归平滑 + 判决引导) + `nsc`(倒谱平滑 Wiener) |
| `common/mhaport.h` | dB SPL 换算、一阶低通系数、denormal/nan 清零——所有内核共用,语义逐条对应 libmha |

---

## 4. 验证状态

### 4.1 单级对拍(`port/tests/run_all.sh`)

17 项,全部 PASS:gain、delay、dc_simple、iir、softclip、sine、fader、lmatch、resample、
gtfb、afc、nr、adm、wn、**fshift**、**fshiftdn**、**coherence**。

### 4.2 链级集成(`port/tests/chain_test.c`)

| 检查 | 结果 |
|---|---|
| 全级关闭 → 逐位直通 | PASS(硬断言) |
| 单级开启 → 有限值、护栏不触发 | PASS(9 级) |
| AFC 闭环 → 发散时降级而非毒化 | PASS |
| 延迟预算(16k/32k/48k) | 8.0 / 8.0 / 5.3 ms,均 ≤ 10 ms |
| WDRC 压缩比(静音 +28.4dB vs 大声 +3.0dB) | PASS |
| HPF 抗直流(-104.6dB 残余)、1kHz 通带、20Hz 转折 -3dB | PASS |
| 全链稳定 + 双耳冒烟(BEAM+COH+FSHIFT+全部) | PASS,护栏 0 次 |

### 4.3 回归

新级(COHERENCE/FSHIFT)关闭时,输出与补全前基线**逐位一致**(max|diff| = 0)。

### 4.4 宿主实时(`port/rt`)

JACK 实时壳,完整链 44.1kHz/64 帧周期 × 12 s:7835 次回调、**0 xruns**、非有限值 0。
主观 A/B(`--no-nr`)可明确听出降噪效果。

---

## 5. 移植坑位(已逐条复现并写进代码注释)

1. **dc_simple 电平级联是串联而非并联**:`maxtrack(lowpass(pa2dbspl(|x|)))`,
   maxtrack 的输入是 attack 低通的**输出**
2. **滤波器系数在 double 域算完再截断 float**(`exp(-1.0/(tau*fs))` 的 `1.0` 是 double 字面量)
3. **每步滤波后做 denormal 清零**,并把 inf/nan 归零(对应 `make_friendly_number`);
   HiFi 5 若启用 FTZ/DAZ 硬件模式可删掉此步,但需重新对拍
4. **dc_simple 的 dB SPL 参考是 5e4**(`20·log10(5e4·max(|x|,1e-10))`,底噪 -106 dB)
5. **fshift 的相位角是全 float 表达式**:`(fragsize*df)*(float)pi*2/srate` 逐 float 算完再
   cos/sin。用 double 算同一角度,相位累积器每块差 1 ulp,750 块后输出漂移 2.6e-4。
   另两个界:df<0 时 `fr < kmax`(不含)、idx 上界是 `num_frames = fftlen/2+1` 不是 fftlen
6. **coherence 的 cipd 是定向共轭积**:`c.im = xl.im*xr.re - xl.re*xr.im`;
   `abs(complex) = (float)sqrt(double(re²+im²))`;插件的 `limit` 成员存的是 `2*limit_db/pi`;
   改参(push_config)= 平滑状态清零
7. **热更新语义**:原版用 push_config/poll_config 在块边界原子切换,移植版拆成显式接口
   (如 `dc_simple_set_lines` 只重算折线、`dc_simple_reset_state` 只重置滤波器),
   以便精确复刻"改某参数是否重置状态"的差别

---

## 6. 与 openMHA 插件链(ex04/ex17)的差异

| 项 | 插件链 | port |
|---|---|---|
| STFT | 每个频域插件各自 overlapadd 往返 | 五级共享一对(不承诺与多 overlapadd 逐位一致) |
| 校准 | transducers 完整链路 | 单个 `pa_per_unit` 标量 |
| 直流阻断 | 无 | HPF 级(自研) |
| 风噪 | 独立插件,无前置守卫 | 检测在波束形成**之前**,风起时回退全向 |
| 运行时换链 | altplugs/altconfig | 每级 on/off 开关(布局不变) |
| 路由 | route/matrixmixer/split | 固定 2 通道(COHERENCE 的要求) |
| 参数系统 | 解析器变量树 + 字符串 | 显式结构体 + init/set_params |

---

## 7. 复现验证

```bash
cd port/tests
./run_all.sh /path/to/openMHA      # 17 项单级对拍 + 链集成,期望全 PASS

cd port/rt                         # 本机实时试听(需 qjackctl/jackd 运行中)
./rt_chain                         # 完整链
./rt_chain --no-nr                 # A/B 任一级
./rt_chain --fitting               # 装夸张验配表,听 WDRC 压缩
./rt_chain --fshift-df 300         # 全频段频移 300Hz(明显降调)
```

编译命令与 jackd 设备匹配注意事项见 `port/README.md`。

---

## 8. HiFi 5 DSP 迁移待办清单

### 8.1 现状体检(已核实)

| 项 | 现状 | 迁移含义 |
|---|---|---|
| 语言/依赖 | 全部 C99,**仅标准头**(stdlib/string/math/stdint/float/stddef)+ libm | 交叉编译无障碍 |
| process 路径堆分配 | 无。唯一 `malloc` 在 `kiss_fft.c` 的 plan 分配,且仅在 `_init` 期 | 需确认 `KISS_FFT_MALLOC` 走 arena(本仓库已用 `stft_alloc.c` 包装) |
| `double` 使用 | 仅 3 处:stft 13、adm 10、nr 5(全部在 init/系数计算,不在每样本内层循环) | HiFi 5 的 double 是软件模拟,**必须核对是否真的只在 init 期** |
| SIMD | **零**(除 kissfft 自带的少量宏) | 全部 DSP 内层循环待向量化 |
| 全链内存(44.1k,4 带,全级) | **172.7 KB**(链 108.5 KB + kissfft 64.2 KB) | HiFi 5 片上 RAM 量级匹配,需核对具体芯片 |
| 窗/系数表 | 每级自带,`MAX_BANDS 16` / `MAX_GAIN_POINTS 32` 定长 | 已适合静态分配 |

### 8.2 待办(按优先级)

**P0 — 阻塞项,不做无法上板**

1. **`double` 审计与定点化决策**
   - stft(13 处):窗函数与缩放系数计算——确认全在 `stft_init`,可保留 double 或改 float 后重对拍
   - adm(10 处):**已核实全在 init 路径**(`delay_coeff` 设计延迟补偿 FIR、`exp(-1/(fs*tau))`
     算 beta 平滑系数),process 内层无 double。因此可直接保留,不影响实时性能
   - nr(5 处):倒谱平滑的中间量
   - 做法:在每处加 `#ifdef MHA_PORT_NO_DOUBLE` 走 float 路径,用现有对拍套件量化精度损失

2. **kissfft → HiFi 5 原生 FFT**
   - 替换点已被 `stft_port.c` 隔离(只有 `stft_wave2spec/spec2wave` 调 kissfft)
   - 需保持:实数 FFT、1/N 前向预缩放、往返恒等(这几条是对拍一致性的前提)
   - 备选先做 kissfft 的 SIMD 化(`_kiss_fft_guts.h` 有宏钩子),再换硬件库

3. **内存布局核对**:HiFi 5 的 XT 向量 load 要求对齐(通常 8/16 字节),
   当前 `chain_layout` 已按 8 字节对齐切分(`(sz[i]+7)&~7`),需按目标 ISA 调整对齐粒度

**P1 — 性能,决定能否实时**

4. **内层循环向量化**(按收益排序,基于循环数统计)
   - `fftfb`/`mband`(17 个循环):带权重累加、逐带增益应用——**逐 bin 独立,最易 SIMD**
   - `coherence`(12):每带的 bin 累加(复数共轭积 + 功率加权)——占用频域块主要算力
   - `nr/nsc`(8):逐 bin Wiener 增益
   - `dc_simple`/`dc`(6/4):逐通道一阶滤波——可多通道并行
   - `adm`(5):FIR 卷积——**HiFi 5 有专门的 FIR/复数 MAC 指令,收益最大**
   - 参照:openMHA 自带 `gtfb_simd` 插件(把标量 Gammatone 改成 SIMD 的官方范例),
     port 的 `gtfb` 可照此改造

5. **AFC 的 NLMS**:逐 tap 更新是向量化的理想对象,但**收敛路径对舍入敏感**
   (闭环自适应会放大差异),需在改完后用**闭环测试**而不是开环对拍验证

**P2 — 集成与工程化**

6. **采样率/参数标定接口**:把 `adm` 的 FIR 设计(`firdesign`,host 侧)产物固化成 const 表烧进固件;
   AFC 的 `d_forward/d_roundtrip` 需实测环路延迟后配置
7. **SDK 集成**:`port/sdk_stage/patch_sdk.sh` 已具备把 `mha_kernel` 注册为 `FUNC_MHA_KERNEL`
   的机制(需在装 AB159x SDK 的 Windows 环境执行)
8. **实时调度**:`rt_chain` 的"累积 hop 再处理"模式需换成 DSP 侧的帧中断驱动;
   hop 与 DSP 帧长必须对齐(当前 hop=128 @16k / 256 @44.1k)
9. **护栏与降级**:`nfc_count` / `afc_recoveries` 的计数需要接到日志或状态上报,
   板上无法像 PC 一样"看输出波形"判断异常

### 8.3 迁移验证清单

| 阶段 | 验收标准 |
|---|---|
| double → float | 现有 17 项对拍仍 PASS(容差可能需要从 1e-4 放宽,需逐项记录) |
| FFT 替换 | 往返恒等测试 + nr/adm/wn/coh/fshift 五项对拍 PASS |
| SIMD 化(逐内核) | 该内核单级对拍 PASS;AFC 改闭环测试 |
| 内存对齐调整 | 全链集成 + 实时无 xrun |
| 上板 | 延迟实测 ≤10ms、CPU 占用留 30% 余量、长时运行 nfc=0 |

### 8.4 风险提示

- **最大的行为风险仍是 AFC 的闭环自适应**(不是 adm):NLMS tap 更新若改 float 或 SIMD,
  闭环会放大任何舍入差异,必须用闭环测试验证而非开环对拍;
  adm 的 double 已确认只在 init,风险解除
- **kissfft 的归一化约定**:1/N 前向预缩放 + 无后缩放,替换 FFT 时必须严格匹配,
  否则全链电平会差常数倍(且所有基于绝对电平的级都会错)
- **不要为了性能动 denormal 清零**:HiFi 5 若启用 FTZ/DAZ,该步可删但要重新对拍;
  若未启用而未清零,递归状态会被 denormal 拖成性能悬崖
