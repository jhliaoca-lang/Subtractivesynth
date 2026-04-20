# Subtractivesynth — Specification

A Moog-inspired polyphonic subtractive synthesizer, delivered as a **VST3 plugin** and a **standalone app**, built in **C++ with the JUCE framework**.

- **Voices:** 16 (polyphonic, with voice stealing)
- **Sample rate:** host-provided (nominally 44.1–96 kHz)
- **Oversampling:** 2× on nonlinear stages (oscillators + filter)
- **Block size:** host-provided; internal processing in sub-blocks of 32 frames for modulation updates

---

## 1. Signal flow

```
               ┌─────────── per voice (×16) ───────────┐
MIDI ──► Voice ►│ OSC1 ─┐                              │
 Mgr            │ OSC2 ─┤► Mixer ► LPF(24dB ladder) ►  │► VCA ─┐
                │ NOISE ┘                              │       │
                │  ▲            ▲                      │       │
                │  │ Pitch/PWM  │ Cutoff/Res           │       │
                │  └── Mod Matrix ◄─ Env1 Env2 LFO1 LFO2       │
                └──────────────────────────────────────┘       │
                          voices summed ───────────────────────┘
                                   │
                                   ▼
                          FX: Chorus ► Delay ► Reverb ► Master Gain
                                   │
                                   ▼
                               Stereo Out
```

Per-voice modulation sources: **2 envelopes** (amp, filter — both ADSR), **2 LFOs** (free or key-sync). Global sources: **velocity, keytrack, mod wheel, pitch bend, aftertouch**. Destinations: pitch, PWM, osc mix, cutoff, resonance, amp, LFO rate/depth, FX sends.

---

## 2. Component architecture

```
PluginProcessor (juce::AudioProcessor)
 ├── ParameterState (juce::AudioProcessorValueTreeState)
 ├── PresetManager
 ├── MidiRouter       ──► VoiceManager
 ├── VoiceManager     ──► Voice[16]
 │     └── Voice { Osc×2, Noise, MixBus, LadderFilter, Env×2, Lfo×2, ModMatrix, Amp }
 ├── Oversampler (juce::dsp::Oversampling, 2×, IIR half-band)
 └── FxChain { Chorus → Delay → Reverb → MasterGain }

PluginEditor (juce::AudioProcessorEditor)
 └── UI panels: Osc, Filter, Env, LFO, ModMatrix, FX, Global
```

Standalone target reuses the same `PluginProcessor`; JUCE's `StandaloneFilterApp` handles device I/O and MIDI.

---

## 3. DSP modules (algorithms + pseudocode)

All DSP uses `float` samples, processed in sub-blocks of **N = 32 frames** so modulation is recomputed ~1.3 ms @ 48 kHz. Inside a sub-block, modulated parameters are **linearly ramped** from previous to current value to avoid zipper noise.

### 3.1 Oscillators — band-limited (PolyBLEP)

Shapes: **Saw, Square/Pulse (variable width), Triangle, Sine**. Naive ramp/step waveforms alias badly; PolyBLEP corrects discontinuities with a 2-sample polynomial residual.

```
struct Osc { double phase; double dphase; };   // both in [0,1)

float polyblep(double t, double dt):
    if t < dt:      t/=dt; return t+t - t*t - 1
    elif t > 1-dt:  t=(t-1)/dt; return t*t + t+t + 1
    else:           return 0

float renderSaw(Osc& o):
    float v = 2*o.phase - 1
    v -= polyblep(o.phase, o.dphase)
    advance(o); return v

float renderSquare(Osc& o, float width):   // width in (0,1)
    float v = (o.phase < width) ? 1 : -1
    v += polyblep(o.phase, o.dphase)
    v -= polyblep(fmod(o.phase + 1-width, 1), o.dphase)
    advance(o); return v

float renderTri(Osc& o):                   // leaky-integrated square
    float sq = renderSquare(o, 0.5)
    state = state*0.999 + sq * o.dphase * 4
    return state

advance(o): o.phase += o.dphase; if (o.phase>=1) o.phase-=1
```

`dphase = freq / sampleRate` where `freq = 440 * 2^((note + bend + detune + modPitch - 69)/12)`. Two oscillators per voice with independent octave/semitone/fine detune + ring-mod and hard-sync options (stretch goal).

### 3.2 Ladder filter — Moog-style 24 dB/oct LP

Zavalishin's ZDF (Zero-Delay Feedback) ladder: 4 cascaded one-pole TPT lowpass stages with global feedback `k` (0 → 4 for self-oscillation). The nonlinearity is what gives the Moog its character but is also the cost driver — see §3.2.2 for optimization strategy.

#### 3.2.1 Linear core (ZDF derivation, with `computeLadderS`)

Each one-pole TPT lowpass has transfer
`y = G·v + s`, where `v = x − s`, `G = g/(1+g)`, `g = tan(π·fc/fs)`, and the state update is `s ← s + 2·G·v` (trapezoidal integrator).

Cascading four of these and closing a feedback loop `u = x − k·y4` creates a delay-free loop. To solve it, express each stage's output **before** this sample's input arrives:

```
y1 = G·u  + (1−G)·s1          // because y = G·(u−s)+s = G·u + (1−G)·s
y2 = G·y1 + (1−G)·s2
y3 = G·y2 + (1−G)·s3
y4 = G·y3 + (1−G)·s4
```

Substituting upward gives `y4 = G⁴·u + S`, where `S` is the contribution of stored state propagated through the remaining stages:

```
computeLadderS(s1, s2, s3, s4, G):
    a  = 1 - G
    S  =              a * s4       // stage 4 sees its own state
    S +=          G * a * s3       // stage 3 state passes through 1 stage
    S +=      G*G * a * s2         // stage 2 state passes through 2 stages
    S +=  G*G*G * a * s1           // stage 1 state passes through 3 stages
    return S                       // S = (1−G)·(s4 + G·s3 + G²·s2 + G³·s1)
```

Then the loop equation `u = x − k·(G⁴·u + S)` solves to:

```
u = (x − k·S) / (1 + k·G⁴)
```

After computing `u`, run the four stages forward and update state.

#### 3.2.2 Nonlinearity & cost optimization

A faithful Huovilainen model puts a `tanh` **inside every stage** (5 tanh/sample). At 16 voices × 2× oversample × 96 kHz that is ≈15 M tanh/s — unacceptable with libm `tanh` (~30–60 ns each on x86).

We take three measures:

**(a) One nonlinearity, not five.** Place a single saturator on the resolved input `u` (and optionally on the feedback signal). This is the Zavalishin/Pirkle simplification: it captures the dominant overdrive behavior (resonance compression, soft clipping) at 1/5 the cost. The four integrator stages stay linear, which also keeps the ZDF loop closed-form (per-stage tanh would require Newton iteration).

**(b) Replace `tanh` with a cheap rational/polynomial approximation.** Candidates, all branch-free and SIMD-friendly:

| Approx | Formula | Cost | Max error vs tanh |
|---|---|---|---|
| `fast_tanh_rat` | `x·(27+x²)/(27+9x²)` | 2 mul, 1 div | ~0.005, audibly transparent |
| `softclip_cubic` | `x − x³/3`, hard-clamped to ±1 for \|x\|>√3 | 2 mul, 1 cmp | harsher knee, more 3rd harmonic |
| `x / sqrt(1+x²)` | via `rsqrt` | 1 mul, 1 rsqrt | ~0.07, slightly softer than tanh |

Default: **`fast_tanh_rat`** — closest to tanh, trivially vectorizable, no branches. Expose the choice as a `drive model` enum so the harder cubic is available as a flavor.

**(c) Hoist coefficient work to once-per-sub-block.** `g`, `G`, `G²`, `G³`, `G⁴`, `(1−G)`, and `1/(1+k·G⁴)` depend only on `cutoff` and `resonance`, which are modulated at sub-block rate (32 samples). Compute them once per sub-block per voice, linearly interpolate `G` and `k` across the 32 samples, and only do the cheap per-sample work in the inner loop. The `tan()` for prewarp is thus called ~1/32 as often.

#### 3.2.3 Full pseudocode

```
struct LadderCoefs { float G, G2, G3, G4, a, k, gComp; };  // a = 1−G, gComp = 1/(1+k·G⁴)
struct Ladder      { float s1, s2, s3, s4; };

// --- once per sub-block (per voice), at the OVERSAMPLED rate fsOS = 2·fs ---
updateCoefs(cutoffHz, res01, fsOS) -> LadderCoefs:
    g  = tan(PI * cutoffHz / fsOS)          // prewarp
    G  = g / (1 + g)
    k  = 4 * res01
    c.G  = G;  c.G2 = G*G;  c.G3 = c.G2*G;  c.G4 = c.G3*G
    c.a  = 1 - G
    c.k  = k
    c.gComp = 1 / (1 + k * c.G4)
    return c

inline fast_tanh(x):
    x2 = x*x
    return x * (27 + x2) / (27 + 9*x2)      // clamp |x| ≤ ~4 beforehand if drive is unbounded

// --- per sample (oversampled) ---
process(L: Ladder&, c: LadderCoefs, x, drive):
    // feedback estimate from stored state
    S  = c.a * (L.s4 + c.G*L.s3 + c.G2*L.s2 + c.G3*L.s1)

    // resolve delay-free loop, then saturate the resolved input
    u  = (x - c.k * S) * c.gComp
    u  = fast_tanh(u * drive) / drive       // unity gain at small signal

    // run 4 TPT one-poles forward
    v1 = u    - L.s1;  y1 = c.G*v1 + L.s1;  L.s1 += 2*c.G*v1
    v2 = y1   - L.s2;  y2 = c.G*v2 + L.s2;  L.s2 += 2*c.G*v2
    v3 = y2   - L.s3;  y3 = c.G*v3 + L.s3;  L.s3 += 2*c.G*v3
    v4 = y3   - L.s4;  y4 = c.G*v4 + L.s4;  L.s4 += 2*c.G*v4

    // bass-compensated output: feedback removes DC gain, add some input back
    return y4 + 0.5 * c.k * x * c.G4        // optional; or just `return y4`
```

Per-sample cost (single voice, single OS step): ~18 mul, 8 add, 1 div, **0 transcendentals**. At 16 voices × 2× OS × 96 kHz ≈ 3 M iterations/s → well under 5 % of one core on a modern x86.

#### 3.2.4 Trade-offs summary

| Choice | Cheaper option | Costlier option | We pick | Why |
|---|---|---|---|---|
| Nonlinearity placement | 1 saturator on `u` | 5 saturators (per stage, Huovilainen) | **1** | ~5× cheaper; per-stage tanh also breaks closed-form ZDF (needs Newton). Per-stage available as stretch "vintage" mode. |
| Saturator function | rational / cubic | libm `tanh` | **rational `x(27+x²)/(27+9x²)`** | Branch-free, SIMD-able, <0.5 % error; libm tanh is 10–30× slower and not vectorized. |
| Coefficient update | per sub-block + lerp | per sample | **per sub-block** | `tan()` is the only remaining transcendental; 32× fewer calls. Audible artifacts only on extreme cutoff sweeps >10 oct/s — acceptable. |
| Oversampling | none | 4× | **2×** | Single saturator + PolyBLEP oscs keep aliasing low; 2× pushes images of the 3rd/5th harmonics from saturation above audibility. 4× reserved for a "HQ offline" render mode. |
| Topology | OTA cascade (unit-delay feedback) | ZDF (zero-delay) | **ZDF** | OTA is cheaper but cutoff/resonance interact and it goes unstable near Nyquist; ZDF is unconditionally stable and tracks analog response. |

Cutoff modulation: `cutoffHz = baseHz · 2^(envAmt·env + lfoAmt·lfo + keytrack·(note−60)/12)`, clamped to `[20, 0.45·fsOS]`.

### 3.3 Envelopes — ADSR (exponential segments)

Analog-style exponential curves via one-pole smoothing toward a target.

```
enum Stage { Idle, Atk, Dec, Sus, Rel }

struct Env { float out, target, coef; Stage stage; Params p; }

noteOn(e):  e.stage=Atk; e.target=1.0 + overshoot; e.coef=timeToCoef(p.atk)
tick(e):
    e.out += e.coef * (e.target - e.out)
    switch e.stage:
      Atk: if e.out >= 1: e.out=1; e.stage=Dec; e.target=p.sus; e.coef=timeToCoef(p.dec)
      Dec: if |e.out - p.sus| < eps: e.stage=Sus
      Sus: e.out = p.sus
      Rel: if e.out < 1e-5: e.stage=Idle; e.out=0
noteOff(e): e.stage=Rel; e.target=0; e.coef=timeToCoef(p.rel)

timeToCoef(T):  return 1 - exp(-1 / (T * fs))
```

Amp env multiplies voice output. Filter env feeds the mod matrix. Envs tick **once per sub-block** (32 samples) and are linearly interpolated inside.

### 3.4 LFOs

Shapes: sine (table, linear interp), triangle, saw up/down, square, S&H. Per-LFO: rate (0.01–20 Hz, optional host-sync divisions), depth, phase, retrigger-on-note toggle, unipolar/bipolar mode.

```
tickLFO(l):
    l.phase += l.rateHz / fs; if l.phase>=1: l.phase -= 1; if S&H: l.rand = uniform(-1,1)
    switch shape: ... return value in [-1,1]
```

### 3.5 Mod matrix

Fixed-size matrix (e.g. 8 slots) of `{source, destination, depth}`. Applied per sub-block:

```
for slot in matrix:
    modValues[slot.dest] += slot.depth * sources[slot.src]
apply(modValues) to osc/filter/amp/fx targets with proper scaling (pitch in semitones, cutoff in octaves, etc.)
```

### 3.6 Effects chain

Simple, real-time-safe implementations:
- **Chorus:** 2–3 delay lines, LFO-modulated delay time (~5–25 ms), wet/dry mix.
- **Delay:** stereo delay with ping-pong option, feedback with soft saturation + tone filter in feedback path. Max 2 s per channel.
- **Reverb:** JUCE's `dsp::Reverb` (Freeverb-style) for v1. Stretch: FDN.

Each FX has wet/dry + enable; ordering fixed (Chorus → Delay → Reverb) in v1.

---

## 4. Polyphony & real-time design

### 4.1 Voice struct

```
struct Voice {
    bool active; int midiNote; int age; float velocity;
    Osc osc1, osc2; float noiseState;
    Ladder filter;
    Env ampEnv, filtEnv;
    Lfo lfo1, lfo2;
    // cached target params + smoothed current params
    VoiceParams params;
};
```

### 4.2 VoiceManager

Keeps 16 voices in a flat array (cache-friendly). On `noteOn`:
1. If a voice with the same note is sustaining and `monoRetrigger=false`, retrigger it.
2. Else pick an **inactive** voice.
3. Else **steal**: voice in Release stage with lowest amp → else oldest (`age`) → else lowest velocity.

Held-note list keeps last-N pressed notes for sustain-pedal + legato handling.

### 4.3 Block processing

```
processBlock(audio, midi):
  oversampler.up(audio)          // 2× upsample (empty buffer, we generate)
  for each MIDI event: route to VoiceManager at sample offset
  for subBlock of N=32 frames inside block:
      update LFOs, Envs, ModMatrix (once)
      compute ramp coefs for smoothed params
      for v in activeVoices:
          for n in 0..N:
              s  = osc1(v) + osc2(v) + noise(v)           // band-limited
              s  = filter(v, s, cutoff_ramped, res_ramped)
              s *= ampEnv_ramped(v) * velocity
              mixL += s * panL; mixR += s * panR
  oversampler.down(audio)
  fxChain.process(audio)
  masterGain.apply(audio)
```

**Real-time rules (hard):**
- No allocations, locks, file I/O, `new/delete`, `printf`, or `std::mutex` on the audio thread.
- Parameter writes from UI thread → lock-free atomics / JUCE `AudioProcessorValueTreeState` smoothed values.
- Denormal protection: `ScopedNoDenormals` at top of `processBlock`.
- SIMD opportunity: oscillators + envelopes across voices via `juce::dsp::SIMDRegister<float>` (stretch).

### 4.4 Oversampling

`juce::dsp::Oversampling<float>` factor 2, IIR half-band, applied around voice summing + filter. FX chain runs at base rate. `prepareToPlay` configures oversampler with max block size.

---

## 5. Parameters (ValueTreeState)

| Group  | Params |
|--------|--------|
| OSC1/2 | shape, octave, semi, fine, pulseWidth, level, pan |
| Mixer  | osc1, osc2, noise, ringMod |
| Filter | cutoff, resonance, envAmt, keytrack, drive |
| AmpEnv | A, D, S, R |
| FiltEnv| A, D, S, R, polarity |
| LFO1/2 | shape, rate, sync, depth, retrigger |
| ModMtx | 8× {src, dst, amount} |
| FX     | chorus{rate,depth,mix,on}, delay{time,fb,mix,on,pingpong}, reverb{size,damp,mix,on} |
| Global | master gain, polyphony, glide time, pitch-bend range |

Presets: XML/JSON via `ValueTree::toXml`; factory bank shipped as binary resource.

---

## 6. Project layout

```
Subtractivesynth/
├── CMakeLists.txt
├── JUCE/                  (submodule or fetched)
├── Source/
│   ├── PluginProcessor.{h,cpp}
│   ├── PluginEditor.{h,cpp}
│   ├── dsp/
│   │   ├── Oscillator.h        PolyBLEP
│   │   ├── LadderFilter.h      ZDF Moog
│   │   ├── Envelope.h          ADSR
│   │   ├── Lfo.h
│   │   ├── ModMatrix.h
│   │   └── Voice.h
│   ├── synth/
│   │   ├── VoiceManager.{h,cpp}
│   │   └── ParameterIDs.h
│   ├── fx/ { Chorus, Delay, Reverb }.h
│   ├── ui/ panels + LookAndFeel
│   └── util/ { Smoother.h, MidiRouter.h }
└── Tests/                 (Catch2 unit tests for DSP)
```

Build: **CMake + JUCE 8.x** producing `VST3` + `Standalone` targets. CI: GitHub Actions matrix (mac/linux/win).

---

## 7. Phased roadmap

### Phase 0 — Scaffolding (foundation)
- CMake + JUCE project; VST3 + Standalone targets build and load.
- `AudioProcessorValueTreeState` wired; empty `processBlock` passes audio.
- Basic generic editor via `GenericAudioProcessorEditor`.

### Phase 1 — MVP monophonic voice
- 1 PolyBLEP oscillator (saw).
- ZDF ladder filter.
- Amp ADSR.
- MIDI → single voice; note on/off works, plays a saw through filter.
- Unit tests: filter freq response, osc aliasing spectrum.

### Phase 2 — Full voice + polyphony
- 2 OSCs + noise + mixer, all 4 shapes + PWM.
- Filter env + LFO1; mod matrix (minimal: fixed routes).
- `VoiceManager` with 16 voices, voice stealing, glide.
- 2× oversampling around osc+filter.

### Phase 3 — Modulation & UX
- Envs ×2, LFOs ×2 (all shapes, host-sync option).
- Full user-configurable mod matrix (8 slots).
- Custom JUCE editor with knobs/panels; keyboard component.
- Preset save/load; factory bank.

### Phase 4 — Effects & polish
- Chorus, stereo delay, reverb.
- Pitch bend, mod wheel, aftertouch, sustain pedal.
- Parameter smoothing audit; denormal/NaN guards.
- CPU profiling; SIMD-vectorize oscillators/envs if needed.

### Phase 5 — Stretch
- Hard sync, ring mod, FM between OSCs.
- Unison with detune + stereo spread.
- FDN reverb, tape-saturation on master.
- MPE support; microtuning (MTS-ESP).

---

## 8. Testing strategy

- **Unit:** Catch2 — filter impulse response vs. reference, ADSR shape, osc phase continuity, mod-matrix math.
- **Aliasing:** FFT a swept oscillator, verify images below −60 dB at Nyquist/2.
- **Pluginval:** `pluginval --strictness-level 10` on every CI build.
- **CPU:** benchmark 16-voice worst case at 48 kHz / 64-sample block ≤ 30% on a mid-tier laptop.
- **Sanitizers:** ASan + UBSan in debug CI.

---

## 9. Key risks & mitigations

| Risk | Mitigation |
|------|------------|
| Ladder filter instability at high res | ZDF formulation + `tanh` saturation + clamp `g` |
| Oscillator aliasing | PolyBLEP + 2× oversampling; FFT tests in CI |
| Parameter zipper noise | Per-sub-block ramping via `LinearSmoothedValue` |
| Voice stealing artifacts | Release-phase priority + short fade-out on steal |
| CPU spikes on chord onsets | Pre-allocate all voice state; reuse; SIMD if needed |
| Denormals in feedback paths | `ScopedNoDenormals` + FTZ/DAZ |

---

## 10. References (for implementation)

- Vadim Zavalishin, *The Art of VA Filter Design* (ZDF ladder derivation).
- Välimäki & Huovilainen, *Antialiasing Oscillators in Subtractive Synthesis* (PolyBLEP).
- Will Pirkle, *Designing Software Synthesizer Plug-Ins in C++*.
- JUCE `dsp` module docs (Oversampling, Reverb, SIMDRegister).

