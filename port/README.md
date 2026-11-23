# openMHA 算法内核剥离(HiFi 5 移植准备)

从 openMHA 插件框架剥离出的独立 float32 DSP 内核,已与原插件**对拍验证**
(原插件离线输出 vs 移植实现,逐样本比对;单级差异 ≤ 7e-7,与 FFT 实现
噪声同量级,容差 1e-4)。

## 标准助听器处理链(mha_chain)

```
in (input_channels)
  |
  +- [HPF]       抗直流/次声高通(1 阶,openMHA 无对应插件,自研)
  +- [BEAM]      adaptive differential microphone      in_ch -> channels
  +- [COMP]      dc_simple                             (Pa/SPL 域)
  +- [AFC]       自适应反馈消除,前半
  |
  +- [STFT]      分析                                   \
  |    +- [WINDNOISE]  风噪检测 + 干净通道回退            | 共享一次
  |    +- [COHERENCE]  双耳相干滤波(ex17 coh)           | 变换
  |    +- [NOISE_RED]  npest + nsc(倒谱/Wiener)         |
  |    +- [BANDS]      fftfb -> mband WDRC -> apply      |
  +- [STFT]      合成                                   /
  |
  +- [AFC]       自适应反馈消除,后半
  +- [LIMITER]   softclip
out (channels)
```

每个级独立 on/off(`mha_chain_set_enabled`,只在执行层门控,内存布局
init 时定型);频域三级共享一对分析/合成 FFT(真实助听器做法,省 2/3
FFT 与窗重叠加)。链级不承诺与"多个独立 overlapadd 组合"逐位一致——
每级单独对拍 + 链级对拍单一配置。

## 已移植内核(全部对拍)

| 内核 | 原插件 | 对拍结果 |
|---|---|---|
| gain | mha/plugins/gain | max\|diff\| = 0 |
| delay | mha/plugins/delay | 0 |
| dc_simple | mha/plugins/dc_simple | 0 |
| iir / softclip / sine / fader / levelmatch / resample / gtfb | 对应插件 | ≤ 3e-7 |
| stft | overlapadd 容器 | (nr/adm/wn 间接覆盖) |
| fftfb / mband / dc | fftfilterbank / mband / dc(ex04 频域压缩) | 经 BANDS 级 |
| afc | adaptive_feedback_canceller | 0(1:1 转录 afc_ref.c) |
| nr(npest + nsc) | noise_psd_estimator + smooth_cepstrum | 3.0e-7 |
| adm | ex02 自适应差分麦克风 | 3.0e-7(mu_beta=0) |
| windnoise | windnoise | 1.2e-7 |
| **fshift** | mha/plugins/fshift | **3.0e-7**(df 正负两向) |
| **coherence** | mha/plugins/coherence(ex17 coh) | **6.7e-7** |

`run_all.sh` 输出:fshift / fshiftdn / coherence 单级对拍 PASS,
chain_test 全链集成 PASS(含 BEAM+COHERENCE+FSHIFT 双耳冒烟、
WDRC 压缩比、HPF 转折、延迟预算、AFC 闭环退化容忍)。

## 目录

```
port/
├── common/mhaport.h        共享工具:dB SPL 换算、一阶滤波器系数、denormal 清零
├── chain/                  mha_chain:标准助听器链(见上图),完整链集成
├── gain/ delay/ dc_simple/ dc/ iir/ softclip/ sine/ fader/ levelmatch/
│   resample/ gtfb/         时域小内核
├── stft/                   分析/综合变换(kissfft)
├── fftfb/ fftbank/ specops/ mband/   频域带处理(权重/带功率/WDRC)
├── adm/ afc/ nr/ windnoise/ fshift/ coherence/   空间/反馈/降噪/新移植
├── firdesign/              ADM FIR 设计(host 上离线跑,结果烧表)
├── nlms/                   NLMS 参考(AFC/链路自适用共用)
├── demo/                   webgui 实时演示配置(dc_simple + gain)
├── rt/                     JACK 实时壳:完整 mha_chain 在本机实时跑
├── sdk_stage/              DSP 集成骨架
└── tests/
    ├── gen_input.py        测试输入(压缩三区/风噪/双耳相干覆盖)
    ├── ref_*.cfg           原插件参考运行配置
    ├── run_all.sh          一键对拍:./run_all.sh /path/to/openMHA
    ├── harness.c           用移植内核处理 wav(64 样本/块,与原 fragsize 一致)
    ├── chain_test.c        mha_chain 集成测试(passthrough/单级/闭环/延迟/WDRC/双耳)
    └── compare.py          逐样本比对
```

## 内核接口约定(全部一致)

```c
int  <algo>_init(<algo>_t **s, ...);          // 无异常,返回状态码;显式传格式参数
void <algo>_process(<algo>_t *s, float *inplace_buf, unsigned frames);
void <algo>_set_params(...);                  // 热参数;块边界生效语义见各头文件注释
void <algo>_free(<algo>_t *s);
```

- 数据布局:交错(`buf[ch + channels*k]`;谱域为 channel-major SoA),
  **原地处理**(与原版 in-place 一致)
- 无动态分配在 process 路径、无异常、无字符串;C99,仅依赖 libm
- 热更新走 `*_set_params`;链路的布局与内存在 `mha_chain_init` 一次定型

## 已验证语义细节(移植时最容易踩的坑,均已复现)

1. **dc_simple 电平级联是串联而非并联**:`level = maxtrack(lowpass(pa2dbspl(|x|)))`
   —— maxtrack 的输入是 attack 低通的**输出**(不是原始电平)。
2. **滤波器系数在 double 域计算后截断到 float**(`exp(-1.0/(tau*fs))` 的
   1.0 是 double 字面量);`10^(g/20)` 同理用 double pow。
3. **每个滤波步骤后做 denormal 清零**(原 make_friendly_number:亚常量→0,
   inf/nan→0)。HiFi 5 上如启用 FTZ/DAZ 硬件模式,可删掉此步并复核对拍。
4. **dc_simple 的 dB SPL 参考是 5e4**(20·log10(5e4·max(|x|,1e-10)),底噪
   -106 dB);压缩规则为 dB 域分段线性(expansion/comp/limiter 三段,
   连续拼接,g 上限 maxgain)。
5. **参数热更新语义**(原版用 push_config/poll_config 在块边界原子切换):
   - `dc_simple_set_params` 会重置电平滤波器状态到 65 dB(对应 openMHA 中
     改 tau 后 push 新 level_smoother 的行为);
   - `dc_simple_set_lines` 只重算折线、`dc_simple_reset_state` 只重置滤波器,
     供需要精确复刻"改 g50 不重置滤波器"语义的场景;
   - `delay_set_delays` 重建延迟线(历史清零,对应原版行为,会有一次不连续)。
6. **fshift 的相位角是全 float 表达式**:`(fragsize*df)*(float)pi*2/srate`
   逐 float 计算后再 cos/sin。用 double 算同一个角度,相位累积器每块差
   1 ulp,750 块后输出漂移 2.6e-4。另有两个易错界:df<0 时 `fr < kmax`
   (不含 kmax);idx 以 num_frames(= fftlen/2+1)为界,不是 fftlen。
7. **coherence 的 cipd 是共轭积的一种定向**:`c.im = xl.im*xr.re - xl.re*xr.im`;
   `abs(complex) = (float)sqrt(double(re²+im²))`(双精度 sqrt 截断);
   插件的 limit 成员存的是缩放值 `2*limit_db/pi`;push_config 改参 = 平滑
   状态清零(新实例)。

## 对拍复现

```bash
cd port/tests
./run_all.sh /path/to/openMHA
# 17 项单级对拍 + chain 集成测试,全部 PASS
```

## 本机实时试听(rt/rt_chain)

完整 mha_chain 以 JACK 客户端形式实时运行(需 qjackctl/jackd 已启动):

```bash
cd port/rt
cc -O2 -std=c99 -w -I../common -I../chain -I../fftfb -I../stft -I../fftbank \
   -I../dc -I../mband -I../sine -I../fader -I../specops -I../iir -I../firdesign \
   -I../levelmatch -I../resample -I../gtfb -I../afc -I../nr -I../adm -I../windnoise \
   -I../fshift -I../coherence -I/opt/homebrew/include rt_chain.c ../chain/mha_chain.c \
   ../gain/gain_port.c ../dc_simple/dc_simple_port.c ../dc/dc_port.c ../iir/iir_port.c \
   ../afc/afc_port.c ../adm/adm_port.c ../stft/stft_port.c ../stft/stft_alloc.c \
   ../windnoise/wn_port.c ../nr/npest_port.c ../nr/nsc_port.c ../fftfb/fftfb_port.c \
   ../mband/mband_port.c ../softclip/softclip_port.c ../firdesign/firdesign_port.c \
   ../fshift/fshift_port.c ../coherence/coherence_port.c \
   -include ../stft/kiss_fft_alloc_cfg.h ../stft/kiss_fft.c ../stft/kiss_fftr.c \
   -I/opt/homebrew/include -L/opt/homebrew/lib -ljack -lm -o rt_chain

./rt_chain                  # 采集麦克风 -> 完整链 -> 播放;Ctrl-C 退出并打印诊断
./rt_chain --gain -10       # 先压低音量试听,避免啸叫
./rt_chain --no-coh         # 关掉某级做 A/B
```

- 级开关:`--no-hpf/--no-comp/--no-wn/--no-nr/--no-bands/--no-coh/--no-fshift/--no-lim`;
  `--beam`(需多麦接口)、`--afc`(闭环参数需按实测延迟调)默认关
- jackd 的 CoreAudio 设备按 **UID** 匹配最稳(显示名匹配会回退到系统默认):
  `jackd -d coreaudio -r 44100 -p 64 -C BuiltInMicrophoneDevice -P BlackHole2ch_UID -i1 -o2`
- 配合聚合设备:playback_1/2 = BlackHole(Friture 探头)、playback_3/4 = 可听设备;
  只有一个采集口时,rt_chain 自动把 ch0 复制到 ch1(单麦双通道)
- 12 s 实测:7835 回调、0 xruns、非有限值 0、输出峰值 0.065(麦克风拾音)

## 回归保证

`git show <baseline>:port/chain` 与补全后的 mha_chain 在**相同配置
(新级关闭)**下输出逐位一致(max|diff| = 0,chain_test 全链对照验证)。
新增级默认关闭,不改变既有路径。
