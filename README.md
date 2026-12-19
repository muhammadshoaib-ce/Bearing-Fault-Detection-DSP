<a name="top"></a>



<div align="center">

# Bearing Fault Detection in Industrial Machines Using Vibration Signal Processing

**FIR and IIR band-pass filtering, FFT and statistical features on real CWRU bearing vibration data in MATLAB**

![MATLAB](https://img.shields.io/badge/MATLAB-R2023b-0076A8?style=for-the-badge&logo=mathworks&logoColor=white)
![Toolbox](https://img.shields.io/badge/Signal%20Processing%20Toolbox-required-4F46E5?style=for-the-badge)
![Course](https://img.shields.io/badge/EEL--325-Digital%20Signal%20Processing%20Lab-7C3AED?style=for-the-badge)
![Dataset](https://img.shields.io/badge/Dataset-CWRU%20Bearing-E53935?style=for-the-badge)
![Status](https://img.shields.io/badge/Status-Completed-brightgreen?style=for-the-badge)

<div align="center">

<img src="assets/cover.jpeg" alt="Bearing Fault Detection" width="100%">

</div>

**Complex Engineering Problem (CEP), Fall 2026**
Department of Computer Engineering, Bahria University Islamabad

</div>

---

<details>
<summary><b>Table of Contents</b></summary>
<br>

- [Overview](#overview)
- [The Problem](#the-problem)
- [The Dataset](#the-dataset)
- [Pipeline](#pipeline)
- [Step 1: Load and Prepare the Signals](#step-1-load-and-prepare-the-signals)
- [Step 2: Time Domain Analysis](#step-2-time-domain-analysis)
- [Step 3: Frequency Domain Analysis](#step-3-frequency-domain-analysis)
- [Step 4: Choose the Passband](#step-4-choose-the-passband)
- [Step 5: FIR Filter Design](#step-5-fir-filter-design)
- [Step 6: IIR Filter Design](#step-6-iir-filter-design)
- [Step 7: Filter the Signals](#step-7-filter-the-signals)
- [Step 8: Statistical Features](#step-8-statistical-features)
- [Step 9: Compare the Conditions and Name the Fault](#step-9-compare-the-conditions-and-name-the-fault)
- [Step 10: Filter Performance](#step-10-filter-performance)
- [Validation on Other Recording Sets](#validation-on-other-recording-sets)
- [Conclusion](#conclusion)
- [Every Parameter and Why](#every-parameter-and-why)
- [Repository Structure](#repository-structure)
- [Getting Started](#getting-started)
- [Limitations](#limitations)
- [Future Work](#future-work)
- [References](#references)
- [Authors](#authors)

</details>

---

## Overview

A rolling element bearing fails slowly. A small crack or pit appears on the inner race, the outer race or a ball, and every time a ball rolls over it the bearing gets a short mechanical knock. Each knock rings the machine housing at a high resonance frequency, and an accelerometer picks it up. Finding that ringing early means a motor can be repaired before it breaks.

This project builds a complete MATLAB pipeline that takes raw vibration recordings from the **Case Western Reserve University (CWRU) Bearing Data Centre** and answers three questions:

1. **Is the bearing damaged?** Measured with energy features after band-pass filtering.
2. **Which part is damaged?** Measured from the impact repetition rate in the envelope spectrum.
3. **Which filter does the job best?** Five filters, two FIR and three IIR, are designed to the **same specification** and compared on cost, delay, phase distortion and diagnostic power.

The pipeline is run three times, on the 12 kHz drive end, the 12 kHz fan end and the 48 kHz drive end recordings, to check that the design is not tuned to one sensor or one sampling rate.

> [!NOTE]
> Every number in this README comes from an actual MATLAB run and is printed in the `analysis_log.txt` files under `Results/`. Nothing is estimated. Run `src/main_bearing_fault_analysis.m` with the same recordings and you will get the same values.

<div align="right"><a href="#top">Back to top</a></div>

---

## The Problem

| Condition | Where the defect is | What it does to the vibration |
|---|---|---|
| **Normal** | No defect | Low level, random looking vibration |
| **Ball Fault (B)** | On a rolling ball | The ball spins, so the defect hits both races and the cage. Impacts are weak and irregular |
| **Inner Race Fault (IR)** | On the race fixed to the shaft | The defect rotates in and out of the load zone, so impacts change in size |
| **Outer Race Fault (OR)** | On the stationary race | The defect sits in the load zone all the time, so every ball hits it hard |

<div align="center">

| Full 1 s window, common scale | 100 ms zoom, own scale per panel |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig01_time_domain_full.png" width="100%"> | <img src="Results/12k_drive_end/fig02_time_domain_zoom.png" width="100%"> |

</div>

**Left:** on a common scale the healthy bearing is almost a flat line, and the outer race fault is the loudest.
**Right:** zoomed in, the outer race shows clean, evenly spaced bursts, the inner race shows bursts of different sizes, and the ball fault looks like raised noise with no clear pattern.

### Why this is harder than it looks

A louder signal does not tell you **which** part is damaged, and a large defect on a ball can look quieter than a small one on a race. The raw signal also carries shaft harmonics and structural noise that have nothing to do with the defect. The pipeline therefore has to find the frequency band where the impacts live, isolate it, and then measure both **how much** and **how often** the bearing is being hit.

<div align="right"><a href="#top">Back to top</a></div>

---

## The Dataset

**CWRU Bearing Data Centre.** A 2 hp motor drives a dynamometer. Single point defects of 0.007, 0.014, 0.021 and 0.028 inch were seeded into the test bearings by electro discharge machining, and vibration was recorded at motor loads of 0, 1, 2 and 3 hp.

| Folder | Bearing | Sampling rate | Content |
|---|---|:--:|---|
| `12k_Drive_End_Bearing_Fault_Data` | SKF 6205-2RS JEM | 12 kHz | B, IR, OR faults at the drive end |
| `12k_Fan_End_Bearing_Fault_Data` | SKF 6203-2RS JEM | 12 kHz | B, IR, OR faults at the fan end |
| `48k_Drive_End_Bearing_Fault_Data` | SKF 6205-2RS JEM | 48 kHz | B, IR, OR faults at the drive end |
| `Normal` | Both | **48 kHz** | 4 healthy recordings, loads 0 to 3 hp |

<div align="center">
<img src="Results/filter_optimization/Figures/fig01_dataset_coverage.png" alt="Dataset coverage" width="70%">
</div>

Recordings available per defect size and load in each context. Missing bars are combinations that do not exist in the archive, for example there is no 0.028 inch data at the fan end.

> [!IMPORTANT]
> The **Normal recordings are 48 kHz**, which the dataset README does not state. This was found from the record length and the spectrum. Every Normal signal is therefore **resampled to 12 kHz** before it is compared with 12 kHz fault data. Comparing a 48 kHz healthy signal with a 12 kHz faulty one directly would put their FFT bins at different frequencies.

> [!WARNING]
> Some files store **no RPM value**, including `98_Normal_1.mat`, `99_Normal_2.mat` and the 0.028 inch drive end files. The script never averages RPM from other files. It uses the documented nominal speed for the load (1797, 1772, 1750 and 1730 rpm for 0 to 3 hp) and marks it as **nominal** in the log.

The full file list with every file's condition, position, rate, load, defect size and length is in [`docs/dataset_inventory.csv`](docs/dataset_inventory.csv).

<div align="right"><a href="#top">Back to top</a></div>

---

## Pipeline

`src/main_bearing_fault_analysis.m` runs these stages in order, and the sections below follow the same order.

```
Step 1    Load and prepare            ->  Task 1, selection window
Step 2    Time domain                 ->  Task 2, fig01, fig02
Step 3    Frequency domain (FFT)      ->  Task 3, fig03, fig04, fig05
Step 4    Choose the passband         ->  filter optimisation study
Step 5    FIR design                  ->  Task 4, fig06, fig07
Step 6    IIR design                  ->  Task 5, fig08, fig09, fig10, fig11
Step 7    Filter the signals          ->  fig12, fig13
Step 8    Statistical features        ->  Task 6, fig14, fig15, fig16
Step 9    Compare and name the fault  ->  Task 7, fig17 to fig21
Step 10   Filter performance          ->  Task 8, fig22, fig23, fig24
```

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 1: Load and Prepare the Signals

**Goal:** load the right channel from each file, find its true sampling rate and shaft speed, and bring all four signals to the same rate and the same time window.

### What the script checks

| Check | How |
|---|---|
| Channel name | Reads the file header with `whos('-file')` and matches `X<number>_DE_time` or `X<number>_FE_time`. Some files hold two channels, so the file number breaks the tie |
| Sampling rate | From the folder name. Normal is 48 kHz |
| Shaft speed | From `X<number>RPM` if it exists, otherwise the nominal speed for the load |
| Common rate | `resample(x,1,4)` takes every 48 kHz record down to 12000 Hz with an anti-aliasing filter |
| Analysis window | 1.00 s to 2.00 s, so 12000 samples. The first second is skipped to clear start-up and resampling edges |
| Length | A record must have at least 0.25 s left after the window, so 2.25 s minimum |

### Predicted fault frequencies

Theory says a defect is hit at a fixed multiple of the shaft frequency `fr = RPM / 60`. The multiples come from the bearing geometry.

| Rate | Meaning | SKF 6205 (drive end) | SKF 6203 (fan end) |
|---|---|:--:|:--:|
| **BPFO** | Ball Pass Frequency, Outer race | 3.5848 x fr | 3.0530 x fr |
| **BPFI** | Ball Pass Frequency, Inner race | 5.4152 x fr | 4.9469 x fr |
| **BSF** | Ball Spin Frequency (ball defect shows at 2 x BSF) | 2.3568 x fr | 1.9874 x fr |
| **FTF** | Fundamental Train (cage) Frequency | 0.3983 x fr | 0.3817 x fr |

At 1750 rpm on the drive end this gives **BPFO = 104.56 Hz** and **BPFI = 157.94 Hz**. These are the numbers the envelope analysis in [Step 9](#step-9-compare-the-conditions-and-name-the-fault) looks for.

### Main run recordings

| Condition | File | Native rate | RPM | RPM source |
|---|---|:--:|:--:|---|
| Normal | `99_Normal_2.mat` | 48000 Hz | 1750 | nominal, 2 hp |
| Ball Fault | `120_2.mat` | 12000 Hz | 1748 | measured |
| Inner Race Fault | `107_2.mat` | 12000 Hz | 1748 | measured |
| Outer Race Fault | `132@6_2.mat` | 12000 Hz | 1750 | measured |

All four at **2 hp load**, the three faults at **0.007 inch**, outer race at **6 o'clock**. The segment consistency check passed: same rate, same length, all values finite.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 2: Time Domain Analysis

**Goal:** see how much louder and how much more impulsive each fault is, before any filtering.

| Condition | Std dev | Peak | Std dev vs healthy |
|---|:--:|:--:|:--:|
| Normal | 0.05626 | 0.23497 | 1.00x |
| Ball Fault | 0.14747 | 0.57155 | 2.62x |
| Inner Race Fault | 0.29589 | 1.53303 | 5.26x |
| Outer Race Fault | **0.56695** | **2.98123** | **10.08x** |

The outer race peak is more than twelve times the healthy peak. The order matches the physics: the outer race defect is always in the load zone, the inner race defect only part of the time, and the ball defect only touches a race now and then.

Both figures are shown in [The Problem](#the-problem).

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 3: Frequency Domain Analysis

**Goal:** find where in frequency the fault energy lives.

Each 12000 sample segment has its mean removed, is multiplied by a periodic Hann window and goes through a 12000 point FFT, which gives **1.0 Hz resolution**. The FFT was validated first on a known multi-tone signal: 0.0000 % amplitude error and 0.0000 % Parseval error.

<div align="center">

| Linear amplitude spectra | dB overlay with the chosen passband |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig03_spectra_linear.png" width="100%"> | <img src="Results/12k_drive_end/fig04_spectra_db_overlay.png" width="100%"> |

</div>

**Left:** the healthy spectrum is almost empty. All three faults grow a hump of energy around **3 to 3.5 kHz**.
**Right:** the same spectra in dB. The shaded band is the 1650 to 3650 Hz passband chosen in [Step 4](#step-4-choose-the-passband).

<div align="center">
<img src="Results/12k_drive_end/fig05_band_energy.png" alt="Band energy" width="62%">
</div>

**Top:** RMS energy in twelve 500 Hz bands. **Bottom:** gain of each fault over the healthy bearing. The black line is the **worst case**, the fault that rises least.

### What it shows

| Band | Worst case gain | Meaning |
|---|:--:|---|
| 0 to 500 Hz | **-4.92 dB** | Negative for all three faults. Low frequencies are useless here |
| 2500 to 3000 Hz | +10.74 dB | Fault energy rising |
| **3000 to 3500 Hz** | **+20.93 dB** | **Strongest band. Every fault is at least 20.9 dB above healthy** |
| 3500 to 4000 Hz | +9.81 dB | Still useful |
| 4000 to 4500 Hz | -10.98 dB | The healthy bearing has its own tones here |

This is the key finding of the project. **Fault energy does not sit at the fault frequencies.** BPFO and BPFI are only about 100 to 160 Hz. The impacts ring the housing at kilohertz, and that is where the difference between healthy and faulty is largest.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 4: Choose the Passband

**Goal:** pick one passband and one filter specification that work for all recordings, not just the four in the main run.

Tuning the band on a single recording would overfit it. A separate script, `src/filter_optimization_study.m`, sweeps candidate bands and filters over the whole archive.

| What it varies | Range |
|---|---|
| Filter families | 7: FIR Kaiser, Hamming, Blackman, Equiripple, IIR Butterworth, Chebyshev I, Elliptic |
| Specification tiers | **Low** (600 Hz, 1 dB, 30 dB), **Medium** (300 Hz, 1 dB, 40 dB), **High** (150 Hz, 0.5 dB, 60 dB) |
| Contexts | 12k drive end, 12k fan end, 48k drive end, 48k drive end resampled to 12k |
| Validation | Leave one motor load out |

<div align="center">

| Score of every passband, 12 kHz fan end | Effect of the band on an inner race signal |
|:--:|:--:|
| <img src="Results/filter_optimization/Figures/fig03_cutoff_map_12k_FE.png" width="100%"> | <img src="Results/filter_optimization/Figures/fig04_cutoff_effect_12k_FE.png" width="100%"> |

</div>

**Left:** each dot is one band, placed by its centre and width and coloured by score. The circle marks the best. For outer race and inner race faults at the fan end, the best band is **1650 to 3650 Hz**.
**Right:** the best band (top) keeps clean impacts. The worst band (bottom) keeps mostly noise.

<div align="center">

| Filter families compared | Drive end vs fan end |
|:--:|:--:|
| <img src="Results/filter_optimization/Figures/fig17_family_comparison.png" width="100%"> | <img src="Results/filter_optimization/Figures/fig12_bearing_location_comparison.png" width="100%"> |

</div>

### What the study found

| Question | Answer |
|---|---|
| Best family | FIR Kaiser and FIR Equiripple tied at a mean score of **0.758**. Five families were within 0.03 of each other |
| Best tier | **Low** (mean 0.760). Medium scored 0.737 and High 0.707. Sharper filters ring longer and smear the impacts |
| Best band at the drive end | 2650 to 4150 Hz |
| Best band at the fan end | **1650 to 3650 Hz** |
| Can one band serve every context? | **Yes.** On held out loads a single band scored 0.732, against 0.757 for a separate band per context, which is not a clear loss |

> ### Selected: 1650 to 3650 Hz, 600 Hz transition, 1 dB ripple, 30 dB attenuation
> 2650 to 4150 Hz scores slightly higher at the drive end, but its upper edge runs into the 4.1 to 4.3 kHz region where **healthy fan end recordings have strong tones**. 1650 to 3650 Hz stays below 3.7 kHz and wins outright at the fan end, so it is the one band that is safe everywhere. It also contains the 3000 to 3500 Hz band that Step 3 found strongest.

The bandwidth of 2000 Hz is also well above the **1264 Hz** minimum needed for the filter's ringing to die out before the next impact arrives 6.3 ms later.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 5: FIR Filter Design

### Why FIR

| Property | What it means here |
|---|---|
| **Linear phase** | Symmetric coefficients delay every frequency by the same amount, so the impact shape survives |
| **Always stable** | No feedback, so no poles that can leave the unit circle |
| **Higher order** | Sharp edges need more taps, so more multiplications |

### Two design methods, same specification

| Method | MATLAB | How the order is found |
|---|---|---|
| **Window (Kaiser)** | `kaiserord`, `fir1` with `kaiser(n+1,beta)` | `kaiserord` estimates the order and the shape parameter beta |
| **Equiripple (Parks-McClellan)** | `firpmord`, `firpm` | Spreads the error evenly across both bands, so it needs fewer taps |

Odd orders are rounded up to even, and the order is raised by 2 until the **measured** response meets the specification.

<div align="center">

| Magnitude against the specification mask | Phase and group delay |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig06_fir_magnitude.png" width="100%"> | <img src="Results/12k_drive_end/fig07_fir_phase_delay.png" width="100%"> |

</div>

**Left:** the shaded areas are forbidden by the specification. Both filters stay out of them.
**Right:** the phase is a straight line, and the group delay is **perfectly flat** at 16 and 13 samples. That is linear phase.

| Filter | Order | Ripple | Attenuation | Group delay | Spec met |
|---|:--:|:--:|:--:|:--:|:--:|
| FIR Kaiser window | **32** | 0.350 dB | 32.0 dB | 16.0 samples, flat | Yes, first try |
| FIR Equiripple | **26** | 0.887 dB | 31.5 dB | 13.0 samples, flat | Yes, second try |

Equiripple reaches the same specification with **6 fewer taps** by spending more of its ripple budget.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 6: IIR Filter Design

### Why IIR

| Property | What it means here |
|---|---|
| **Very low order** | Feedback reaches the same edges with far fewer coefficients |
| **Cannot have linear phase** | Different frequencies come out at different times, which bends the impact shape |
| **Can be unstable** | Poles must stay inside the unit circle, so stability is checked |

### Three families

| Family | Ripple | Order needed |
|---|---|:--:|
| **Butterworth** | None in either band, maximally flat | 16 |
| **Chebyshev Type I** | In the passband only | 10 |
| **Elliptic** | In both bands | **6** |

The more ripple a family is allowed, the lower its order. All three are built in zero pole gain form and converted to **second order sections** (`zp2sos`), because a high order band-pass in direct form is numerically fragile.

<div align="center">
<img src="Results/12k_drive_end/fig08_iir_magnitude.png" alt="IIR magnitude" width="62%">
</div>

All three IIR filters meet the same mask as the FIR filters. Elliptic has the sharpest edge and the visible stopband ripple.

<div align="center">

| Pole zero plots | Group delay of all five filters |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig09_iir_polezero.png" width="100%"> | <img src="Results/12k_drive_end/fig10_group_delay.png" width="100%"> |

</div>

**Left:** every pole is inside the unit circle, so every filter is stable. The script stops with an error if any pole radius reaches 1.
**Right:** the two FIR lines are dead flat. The three IIR curves rise sharply at both band edges, where the poles sit closest to the unit circle. **This panel predicts the result of Step 10.**

| Filter | Order | Sections | Ripple | Attenuation | Largest pole radius | Group delay spread |
|---|:--:|:--:|:--:|:--:|:--:|:--:|
| Butterworth | 16 | 8 | 0.378 dB | 30.0 dB | 0.9227 | 10.85 samples |
| Chebyshev I | 10 | 5 | 1.000 dB | 39.6 dB | **0.9658** | **26.40 samples** |
| Elliptic | **6** | 3 | 1.000 dB | 30.0 dB | 0.9232 | 10.63 samples |

Chebyshev I overshoots to 39.6 dB because order 10 is the lowest integer that meets 30 dB, and it has the poles closest to the circle, which is why its group delay varies the most.

<details>
<summary><b>Impulse responses of all five filters</b></summary>
<br>
<div align="center">
<img src="Results/12k_drive_end/fig11_impulse_responses.png" alt="Impulse responses" width="62%">
</div>

The FIR responses are symmetric around their centre tap. The IIR responses are not, which is the time domain view of non-linear phase.
</details>

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 7: Filter the Signals

**Goal:** keep the resonance band, throw away everything else, and check that healthy and faulty bearings react differently.

Every signal is filtered with **zero phase forward-backward filtering** (`filtfilt`). The whole record is filtered first and the 1.00 to 2.00 s window is cut out afterwards, which leaves 12000 guard samples before the window so edge transients never enter the measurements.

<div align="center">

| Original and filtered waveforms | Spectra before and after |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig12_original_vs_filtered.png" width="100%"> | <img src="Results/12k_drive_end/fig13_spectra_before_after.png" width="100%"> |

</div>

| Condition | RMS before | RMS after | RMS kept | Change |
|---|:--:|:--:|:--:|:--:|
| Normal | 0.05626 | 0.02258 | **40.13 %** | **-7.93 dB** |
| Ball Fault | 0.14746 | 0.14625 | 99.17 % | -0.07 dB |
| Inner Race Fault | 0.29588 | 0.26884 | 90.86 % | -0.83 dB |
| Outer Race Fault | 0.56693 | 0.57386 | 101.22 % | +0.11 dB |

> **The filter removes more than half of the healthy signal but keeps almost all of every faulty one.** Healthy vibration lives outside the band, fault energy lives inside it. That contrast is what makes the band useful. The outer race reads slightly above 100 % because the 0.887 dB passband ripple lifts the resonance peak a little.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 8: Statistical Features

**Goal:** turn each filtered signal into five numbers and find out which ones separate healthy from faulty.

The mean is removed first, then:

```
RMS          = sqrt( mean(x^2) )                   overall energy
Variance     = sum(x^2) / (N - 1)                  energy, squared scale
Kurtosis     = mean(x^4) / mean(x^2)^2             how spiky (about 3 for random noise)
Peak         = max(|x|)                            the single largest excursion
Crest Factor = Peak / RMS                          spikiness relative to energy
```

The feature code was validated on a sine and a square wave with 0.000000 % error.

<div align="center">

| Five features after filtering | How well each feature separates |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig14_features_filtered.png" width="100%"> | <img src="Results/12k_drive_end/fig16_separation_scores.png" width="100%"> |

</div>

**Left:** RMS, Variance and Peak climb steadily from Normal to Outer Race. Kurtosis and Crest Factor do not follow that order.
**Right:** separation score = gap between the means / sum of the spreads, measured over **72 sliding 1 s windows** (18 per condition). Higher is better.

| Feature | Ball | Inner Race | Outer Race | Worst case | Ranges |
|---|:--:|:--:|:--:|:--:|:--:|
| **RMS** | 47.91 | 92.98 | 98.53 | **47.91** | **separated** |
| Variance | 30.46 | 55.77 | 53.92 | 30.46 | separated |
| Peak | 7.14 | 17.49 | 31.00 | 7.14 | separated |
| Kurtosis | 1.98 | 4.06 | 8.69 | 1.98 | separated |
| Crest Factor | 1.54 | 0.59 | 0.63 | 0.59 | **OVERLAP** |

<details>
<summary><b>Every window plotted separately</b></summary>
<br>
<div align="center">
<img src="Results/12k_drive_end/fig15_feature_windows.png" alt="Feature windows" width="62%">
</div>

Each dot is one 1 s window, the black line is the mean. RMS gives four tight, separate clouds. The healthy Crest Factor cloud is spread wide and runs straight through the faulty ones.
</details>

> [!WARNING]
> **Crest Factor fails here.** Filtering removes most of the healthy signal's energy but not its occasional spikes, so the healthy Crest Factor rises to 5.60, above all three faults (3.94 to 5.02). Across the 72 windows the healthy and faulty ranges overlap, so Crest Factor alone cannot tell a damaged bearing from a good one in this band.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 9: Compare the Conditions and Name the Fault

**Goal:** bring all the evidence together, then work out **which part** is damaged from physics rather than from how loud the signal is.

<div align="center">
<img src="Results/12k_drive_end/fig17_master_comparison.png" alt="Master comparison" width="78%">
</div>

One row per condition: the filtered signal (left), its spectrum (middle) and its five features as multiples of the healthy value (right).

<div align="center">
<img src="Results/12k_drive_end/fig18_feature_fingerprint.png" alt="Feature fingerprint" width="62%">
</div>

| Condition | Band RMS vs healthy | Variance vs healthy | Kurtosis vs healthy | Share of energy in the band |
|---|:--:|:--:|:--:|:--:|
| Normal | 1.00x | 1.00x | 1.00x | 14.9 % |
| Ball Fault | 6.50x | 41.35x | 0.77x | 92.7 % |
| Inner Race Fault | 11.48x | 138.12x | 1.53x | 70.9 % |
| Outer Race Fault | **24.30x** | **627.16x** | **2.07x** | 89.7 % |

### Naming the damaged part

Energy says **how bad** the damage is, but not **where** it is. For that the script takes the envelope of the filtered signal (`hilbert`) and looks for the impact repetition rate in two independent ways.

<div align="center">

| Method B: envelope spectrum | Method A: envelope autocorrelation |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig19_envelope_spectra.png" width="100%"> | <img src="Results/12k_drive_end/fig20_autocorrelation.png" width="100%"> |

</div>

**Left:** the labels mark the predicted BPFO, BPFI and 2 x BSF. The outer race has a sharp line at 105 Hz and its harmonics. The inner race has a sharp line at 157 Hz.
**Right:** the envelope compared with delayed copies of itself. The circle marks the first strong peak, which is the true impact period.

| Condition | Best match | Predicted | Found | Prominence | Verdict |
|---|---|:--:|:--:|:--:|:--:|
| Normal | BPFI | 157.94 Hz | 157.00 Hz | 1.82 | not identified |
| Ball Fault | BPFI | 157.76 Hz | 157.00 Hz | 5.85 | IDENTIFIED, **but wrong part** |
| Inner Race Fault | **BPFI** | **157.76 Hz** | **157.00 Hz** | **56.54** | **IDENTIFIED** |
| Outer Race Fault | **BPFO** | **104.56 Hz** | **105.00 Hz** | **83.70** | **IDENTIFIED** |

Prominence is the peak divided by the background beside it, so 1 means nothing is there. Method A agrees: 155.84 Hz for the inner race (1.2 % off BPFI) and 105.26 Hz for the outer race (0.7 % off BPFO).

> [!CAUTION]
> The ball fault is matched to **BPFI**, which is the inner race frequency. That is a false name, not a success. The two extra runs in [Validation](#validation-on-other-recording-sets) return "not identified" for the ball fault, so the honest conclusion is: **inner race and outer race faults are named correctly, ball faults are not.** This agrees with the CWRU literature, where ball faults are known to give weak, irregular envelopes.

### Diagnostic chart

<div align="center">
<img src="Results/12k_drive_end/fig21_diagnostic_chart.png" alt="Diagnostic chart" width="56%">
</div>

Every 1 s window placed by its filtered RMS, with thresholds at the geometric midpoints between conditions (0.0557, 0.1946 and 0.3851). **72 of 72 windows** land in the right zone.

> [!IMPORTANT]
> The thresholds were read off these same 72 windows. This shows the four conditions are **separable** in this data. It does **not** show that the chart would work on a bearing it has never seen.

<div align="right"><a href="#top">Back to top</a></div>

---

## Step 10: Filter Performance

**Goal:** all five filters meet the same specification. Now find out what each one costs.

<div align="center">

| Order and multiplications per sample | Phase distortion and runtime |
|:--:|:--:|
| <img src="Results/12k_drive_end/fig22_order_and_cost.png" width="100%"> | <img src="Results/12k_drive_end/fig23_phase_distortion.png" width="100%"> |

</div>

**Phase distortion** is measured by filtering the outer race signal causally, in one pass, and comparing it with an ideal zero phase version built from the same magnitude response. The error left after the best time alignment comes from phase alone.

| Filter | Order | Multiplies per sample | Settling time | Phase error | Causal runtime |
|---|:--:|:--:|:--:|:--:|:--:|
| FIR Kaiser | 32 | 33 (**17** folded) | 2.750 ms | **0.214 %** | 2.72 ms |
| FIR Equiripple | 26 | 27 (**14** folded) | **2.250 ms** | 0.491 % | **2.61 ms** |
| Butterworth | 16 | 41 | 6.833 ms | 20.506 % | 9.56 ms |
| Chebyshev I | 10 | 26 | 13.083 ms | 22.091 % | 5.78 ms |
| Elliptic | **6** | **16** | 6.500 ms | 66.474 % | 5.40 ms |

Runtime is the mean of 20 runs over 485640 samples. A linear phase FIR shares each coefficient between two samples, so its real multiply count is the folded value.

<div align="center">
<img src="Results/12k_drive_end/fig24_filter_scorecard.png" alt="Filter scorecard" width="62%">
</div>

Each column is scaled so the best filter scores 1, so lower is better everywhere. The two FIR filters sit at the bottom on almost every column.

### What it means

- **Phase.** The worst FIR error (0.491 %) is **42 times smaller** than the best IIR error (20.506 %). Only the FIR filters keep the shape of an impact.
- **Cost.** Elliptic needs only 16 multiplies per sample, the lowest of all. Folded, the FIR filters need 14 and 17, which is about the same.
- **Speed.** In MATLAB the two FIR filters ran fastest, at 2.61 and 2.72 ms against 5.40 to 9.56 ms for the IIR filters.
- **Diagnosis.** With zero phase filtering, all five filters give the same ranking of the four conditions, and the worst case RMS separation stays between 47.91 and 53.84. **Offline, any of them can detect the fault.**

> ### Recommended: FIR Equiripple, order 26
> Lowest FIR order, shortest settling time, fewest folded multiplies, exact linear phase and unconditional stability. FIR Kaiser is a close second with lower ripple and lower phase error. Elliptic is only worth it on hardware with a strict multiply budget that does not need the pulse shape.

<div align="right"><a href="#top">Back to top</a></div>

---

## Validation on Other Recording Sets

**Goal:** check that the design is not tuned to one sensor or one sampling rate.

The same script, with no changes, was run twice more at the same **2 hp load** and **0.007 inch defect**. Only the four input files changed.

| Run | Position | Rate | Files |
|---|---|:--:|---|
| 1 | Drive end | 12 kHz | `99_Normal_2`, `120_2`, `107_2`, `132@6_2` |
| 2 | **Fan end** | 12 kHz | `99_Normal_2` (FE channel), `284_2`, `280_2`, `296_2` |
| 3 | Drive end | **48 kHz** | `99_Normal_2`, `124_2`, `111_2`, `137_2` |

> [!NOTE]
> **The five filters came out identical in all three runs.** Same orders, same ripple, same attenuation, same pole radii. They are designed from the specification and the sampling rate alone, not from the data, and every run uses 12000 Hz. Steps 5 and 6 apply to all three runs unchanged.

### The passband holds everywhere

<div align="center">

| 12 kHz drive end | 12 kHz fan end | 48 kHz drive end |
|:--:|:--:|:--:|
| <img src="Results/12k_drive_end/fig04_spectra_db_overlay.png" width="100%"> | <img src="Results/12k_fan_end/fig04_spectra_db_overlay.png" width="100%"> | <img src="Results/48k_drive_end/fig04_spectra_db_overlay.png" width="100%"> |
| Strongest band 3000 to 3500 Hz, **+20.93 dB** | Strongest band 3000 to 3500 Hz, **+13.28 dB** | Strongest band 3000 to 3500 Hz, **+17.61 dB** |

</div>

The same band is strongest in all three runs, and 0 to 500 Hz is negative in all three. This is independent proof that the 1650 to 3650 Hz choice from Step 4 is right.

### Diagnosis at each position

<div align="center">

| 12 kHz drive end | 12 kHz fan end | 48 kHz drive end |
|:--:|:--:|:--:|
| <img src="Results/12k_drive_end/fig21_diagnostic_chart.png" width="100%"> | <img src="Results/12k_fan_end/fig21_diagnostic_chart.png" width="100%"> | <img src="Results/48k_drive_end/fig21_diagnostic_chart.png" width="100%"> |
| **72 / 72** | **68 / 72** | **72 / 72** |

</div>

At the fan end, four ball fault windows fall into the inner race zone. The fan end sensor sits on the other side of the motor from the faulted drive end bearing, so the impacts reach it weaker and smeared.

### Fault naming at the fan end

<div align="center">
<img src="Results/12k_fan_end/fig19_envelope_spectra.png" alt="Fan end envelope spectra" width="62%">
</div>

The fan end bearing is a different model (SKF 6203), so its fault frequencies are different. The method still finds them: **BPFI at 144.0 Hz** (predicted 144.70 Hz) and **BPFO at 90.0 Hz** (predicted 89.35 Hz).

### Summary of the three runs

| Metric | 12k Drive End | 12k Fan End | 48k Drive End |
|---|:--:|:--:|:--:|
| Strongest band | 3000 to 3500 Hz | 3000 to 3500 Hz | 3000 to 3500 Hz |
| Worst case gain in that band | 20.93 dB | 13.28 dB | 17.61 dB |
| Healthy RMS kept after filtering | 40.13 % | 28.29 % | 40.13 % |
| Worst case RMS separation | **47.91** | **1.77** | 26.65 |
| Features flagged OVERLAP | Crest Factor | Kurtosis, Crest Factor | Kurtosis, Crest Factor |
| Diagnostic chart | 72 / 72 | 68 / 72 | 72 / 72 |
| Inner race named from BPFI | Yes | Yes | Yes |
| Outer race named from BPFO | Yes | Yes | Yes |
| Ball fault named correctly | No | No | No |
| Worst FIR phase error | 0.491 % | 0.678 % | 0.127 % |
| Best IIR phase error | 20.506 % | 24.823 % | 13.650 % |

> The healthy row of run 3 is **identical** to run 1 (0.05626 to 0.02258, 40.13 %, -7.93 dB). Both use the same drive end channel of the same healthy file with the same resampling. This confirms the pipeline is repeatable.

All 24 figures of each run are in its folder: [`12k_drive_end`](Results/12k_drive_end), [`12k_fan_end`](Results/12k_fan_end), [`48k_drive_end`](Results/48k_drive_end).

<div align="right"><a href="#top">Back to top</a></div>

---

## Conclusion

| Question | Answer |
|---|---|
| Where does the fault energy live? | **3000 to 3500 Hz** housing resonance, in all three runs. Not at the shaft harmonics |
| Best passband | **1650 to 3650 Hz**, one band for both bearing ends and both rates |
| Is the bearing damaged? | **RMS** after filtering. Best feature in all three runs |
| Which features to avoid alone | **Crest Factor** (overlaps in 3 of 3 runs) and **Kurtosis** (overlaps in 2 of 3) |
| Which part is damaged? | **Inner race and outer race:** named correctly from BPFI and BPFO in every run. **Ball:** not named in any run |
| Best filter for waveform shape | **FIR**, 37 to 108 times less phase distortion than IIR |
| Cheapest filter | **Elliptic**, 16 multiplies per sample |
| Recommended filter | **FIR Equiripple, order 26** |
| Best sensor position | **Drive end.** Fan end detection is clearly weaker |

**For this task the FIR filters are the better choice.** All five filters detect the fault equally well when run offline with zero phase filtering, but only the FIR filters keep the shape of each impact in a real time, one pass system, and they cannot go unstable.

**The IIR filters are not useless.** Elliptic reaches the same specification at order 6. On a low power embedded monitor where only the RMS level matters and the pulse shape does not, it is the cheapest option.

<div align="right"><a href="#top">Back to top</a></div>

---

## Every Parameter and Why

| Parameter | Value | Reason |
|---|:--:|---|
| `cfg.targetFs` | 12000 Hz | The rate of most fault files. 48 kHz files are resampled down to it |
| `cfg.passBand` | [1650 3650] Hz | Chosen by the optimisation study. Safe at both bearing ends, stays below the healthy fan end tones near 4.1 kHz |
| `cfg.filterTransHz` | 600 Hz | Low tier. Sharper transitions need higher orders that ring longer and smear impacts |
| `cfg.filterRp` | 1 dB | Passband ripple allowed |
| `cfg.filterRs` | 30 dB | Stopband attenuation required. Low tier scored best |
| `cfg.segmentStartTime` | 1.0 s | Skips start-up and resampling edge effects |
| `cfg.segmentDuration` | 1.0 s | 12000 samples, about 29 shaft revolutions at 1750 rpm |
| `cfg.tailGuardSec` | 0.25 s | Room after the window so the zero phase filter has no edge effect inside it |
| `cfg.zoomDuration` | 0.1 s | About three shaft revolutions for the zoom plot |
| `cfg.nominalRpm` | [1797 1772 1750 1730] | CWRU README speeds for 0 to 3 hp, used only when a file has no RPM |
| `nFFT` | 12000 | Equals the window length, so 1.0 Hz resolution |
| Sliding windows | 1.0 s, 0.5 s hop | 18 windows per condition, 72 in total, for the separation test |
| `freqz` points | 8192 | Fine enough to measure ripple and attenuation on the band edges |

<div align="right"><a href="#top">Back to top</a></div>

---

## Repository Structure

```
Bearing-Fault-Detection-DSP/
|
|-- src/
|   |-- main_bearing_fault_analysis.m      <- run this, the complete pipeline
|   `-- filter_optimization_study.m        study that chose the passband
|
|-- Dataset/
|   `-- CWRU-dataset-main/
|       |-- 12k_Drive_End_Bearing_Fault_Data/
|       |-- 12k_Fan_End_Bearing_Fault_Data/
|       |-- 48k_Drive_End_Bearing_Fault_Data/
|       `-- Normal/
|
|-- Results/
|   |-- 12k_drive_end/                     run 1: analysis_log.txt + fig01 ... fig24
|   |-- 12k_fan_end/                       run 2: analysis_log.txt + fig01 ... fig24
|   |-- 48k_drive_end/                     run 3: analysis_log.txt + fig01 ... fig24
|   `-- filter_optimization/
|       |-- optimization_log.txt
|       |-- final_recommendation.txt       plain English summary of the study
|       |-- Figures/                       40 figures
|       `-- Tables/                        20 CSV tables
|
|-- docs/
|   |-- bearing_fault_detection_report.pdf    project report
|   |-- dsp_lab_cep.pdf                       assignment brief
|   `-- dataset_inventory.csv                 every dataset file with its metadata
|
|-- assets/                                README images
|-- readme.txt
|-- LICENSE
`-- README.md
```

| File | Purpose | Needed to reproduce the results? |
|---|---|:--:|
| `src/main_bearing_fault_analysis.m` | **Run this.** Tasks 1 to 8, all figures, the log | **Yes** |
| `src/filter_optimization_study.m` | Sweeps bands, families and tiers over the whole archive | No, the chosen band is already set in the main script |

<div align="right"><a href="#top">Back to top</a></div>

---

## Getting Started

### Requirements

- MATLAB **R2023b** or newer
- **Signal Processing Toolbox**

The script checks for the toolbox before it starts. It uses `resample`, `filtfilt`, `firpm`, `kaiserord`, `ellip`, `sosfilt`, `hilbert`, `xcorr`, `grpdelay`, `impz` and `zp2sos`.

### Steps

**1. Clone the repository**

```bash
git clone https://github.com/muhammadshoaib-ce/Bearing-Fault-Detection-DSP.git
```

The dataset is included and is about 660 MB, so this takes a while.

**2. Set the two paths**

Open `src/main_bearing_fault_analysis.m`, find `localConfig` near the bottom, and point these two lines at your copy:

```matlab
cfg.datasetRoot  = 'C:\path\to\Bearing-Fault-Detection-DSP\Dataset\CWRU-dataset-main';
cfg.outputFolder = 'C:\path\to\Bearing-Fault-Detection-DSP\Results\my_run';
```

> [!WARNING]
> At the start of every run the script **deletes the old PNG files and the old `analysis_log.txt`** inside `cfg.outputFolder`. Use a new folder name for every run you want to keep.

**3. Run the script and choose the recordings**

A selection window opens.

<div align="center">
<img src="assets/selection_window.png" alt="Selection window" width="66%">
</div>

1. Pick the **bearing position**, **sampling rate**, **motor load**, **defect size** and **OR clock position** at the top.
2. The Normal, Ball, Inner Race and Outer Race rows fill in by themselves from the files that actually exist.
3. Check that the status reads **MATCHED SET**.
4. Press **Start**.

> [!NOTE]
> The window opens with a default set already chosen, so pressing **Start** straight away gives the default results. If a combination does not exist in the dataset, that row stays empty and **Start** stays disabled. The window **never swaps in a different file without telling you.** Tick **Allow mismatched set** only to compare different loads, sizes or rates on purpose, and every difference is listed before Start.

**4. Collect the output**

One run takes about 2 to 5 minutes. The 48 kHz run is the slowest.

| Location | Contents |
|---|---|
| `analysis_log.txt` | Every table printed to the Command Window |
| `bearing_fault_results.mat` | All numeric results |
| `Figures/` | 24 PNG figures, fig01 to fig24 |

**Optional: run the optimisation study**

Set `cfg.datasetRoot` and `cfg.outputFolder` near the top of `src/filter_optimization_study.m` and run it.

> [!NOTE]
> The study takes about **23 minutes**. It works through the whole archive, so it is not stuck.

<div align="right"><a href="#top">Back to top</a></div>

---

## Limitations

Stated openly, because they affect how the results should be read.

1. **The diagnostic thresholds are not tested on unseen data.** They are read off the same 72 windows they classify, so the 100 % result shows separability, not generalisation.
2. **Only one load and one defect size in the main pipeline.** All three runs use 2 hp and 0.007 inch. Other sizes and loads were covered only by the optimisation study.
3. **Ball faults are not named** by the envelope method in any of the three runs.
4. **The fan end is much weaker.** Worst case RMS separation falls from 47.91 to 1.77, and four ball windows are misread as inner race.
5. **48 kHz data is analysed at 12 kHz.** Everything above 6000 Hz is discarded, so the extra bandwidth of the 48 kHz archive is not used.
6. **Nominal RPM for some files.** Files without an RPM value use the documented speed for the load, which can differ from the true speed by a few rpm.
7. **Missing combinations in the archive.** For example there is no 0.028 inch data at the fan end. The full list is in [`missing_combinations.csv`](Results/filter_optimization/Tables/missing_combinations.csv).
8. **Offline filtering.** The main results use `filtfilt`, which needs the whole record and cannot run in real time. The causal behaviour is measured separately in Step 10.

<div align="right"><a href="#top">Back to top</a></div>

---

## Future Work

- Test the RMS thresholds on recordings that were not used to set them, for example train on 0 to 2 hp and test on 3 hp
- Run the full pipeline on 0.014, 0.021 and 0.028 inch defects and every load
- Analyse the 48 kHz recordings at their full rate to use the content above 6 kHz
- Add envelope spectrum prominence as a classification feature, not just RMS
- Try spectral kurtosis to pick the passband automatically for each recording
- Add a machine learning classifier on top of the five features

<div align="right"><a href="#top">Back to top</a></div>

---

## References

1. Case Western Reserve University Bearing Data Centre. **Bearing fault vibration dataset.** https://engineering.case.edu/bearingdatacenter
2. Smith W.A., Randall R.B. **Rolling element bearing diagnostics using the Case Western Reserve University data: A benchmark study.** Mechanical Systems and Signal Processing, 64-65:100-131, 2015.
3. Randall R.B., Antoni J. **Rolling element bearing diagnostics: A tutorial.** Mechanical Systems and Signal Processing, 25(2):485-520, 2011.
4. Proakis J.G., Manolakis D.G. **Digital Signal Processing: Principles, Algorithms and Applications.** 4th edition, Pearson, 2007.
5. Oppenheim A.V., Schafer R.W. **Discrete-Time Signal Processing.** 3rd edition, Pearson, 2010.
6. McClellan J.H., Parks T.W., Rabiner L.R. **A computer program for designing optimum FIR linear phase digital filters.** IEEE Transactions on Audio and Electroacoustics, 21(6):506-526, 1973.
7. Kaiser J.F. **Nonrecursive digital filter design using the I0-sinh window function.** Proc. IEEE International Symposium on Circuits and Systems, 1974.
8. MathWorks. **Signal Processing Toolbox documentation.** https://www.mathworks.com/help/signal/

<div align="right"><a href="#top">Back to top</a></div>

---

## Authors

<div align="center">

**Muhammad Shoaib** (09-132242-032)

Computer Engineering, Bahria University Islamabad
Digital Signal Processing Lab (EEL-325), Complex Engineering Problem, Fall 2026

[![GitHub](https://img.shields.io/badge/GitHub-muhammadshoaib--ce-181717?style=for-the-badge&logo=github&logoColor=white)](https://github.com/muhammadshoaib-ce)

**Related project:** [Simple ECG Denoising System (SEDS)](https://github.com/muhammadshoaib-ce/DSP-ECG-Denoising-System-SEDS-)

</div>

---

<div align="center">

This project is academic coursework. It is not a certified condition monitoring system.
The CWRU dataset belongs to Case Western Reserve University and is not covered by the MIT license of this repository.

<sub>If this repository helped you, a star is appreciated.</sub>

<a href="#top">Back to top</a>

</div>
