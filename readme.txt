================================================================================
BEARING FAULT DETECTION IN INDUSTRIAL MACHINES
USING VIBRATION SIGNAL PROCESSING
================================================================================

Course      : Digital Signal Processing Lab (EEL-325)
Semester    : 5th Semester, Fall 2026
Class       : BCE-5
University  : Bahria University Islamabad Campus
              Department of Computer Engineering
Students    : Muhammad Shoaib   (09-132242-032)
              Farhan Quasir     (09-132242-12)
Software    : MATLAB R2023b
Dataset     : Case Western Reserve University (CWRU) Bearing Data Centre


--------------------------------------------------------------------------------
1. WHAT THIS PROJECT DOES
--------------------------------------------------------------------------------

This project detects damage in rolling element bearings by analysing vibration
signals recorded from an electric motor test rig.

Four bearing conditions are compared:

  1. Normal (healthy bearing)
  2. Ball Fault (B)
  3. Inner Race Fault (IR)
  4. Outer Race Fault (OR)

The MATLAB script carries out eight tasks:

  Task 1  Dataset loading and sampling frequency identification
  Task 2  Time domain signal analysis
  Task 3  Frequency domain analysis using FFT
  Task 4  FIR filter design (Kaiser window and Parks-McClellan equiripple)
  Task 5  IIR filter design (Butterworth, Chebyshev Type I and Elliptic)
  Task 6  Statistical feature extraction
  Task 7  Comparative analysis of all four conditions
  Task 8  Performance evaluation of all five filters

The five statistical features are RMS, Variance, Kurtosis, Peak Amplitude and
Crest Factor.

Key settings used by the pipeline:

  Analysis sampling rate   12000 Hz (48 kHz records are resampled to it)
  Analysis window          1.00 s to 2.00 s, so 12000 samples per record
  Filter passband          1650 Hz to 3650 Hz
  Transition width         600 Hz on each side
  Passband ripple          1.0 dB maximum
  Stopband attenuation     30.0 dB minimum
  Filtering mode           zero phase (filtfilt)

All five filters are designed to meet the same specification, which is what
makes the Task 8 comparison fair. The resulting orders are 32 and 26 for the
two FIR designs and 16, 10 and 6 for Butterworth, Chebyshev Type I and
Elliptic.


--------------------------------------------------------------------------------
2. FOLDER STRUCTURE
--------------------------------------------------------------------------------

  assets/
      cover.jpeg                  Repository cover image
      selection_window.png        Screenshot of the recording selection window

  src/
      main_bearing_fault_analysis.m    Main analysis script, Tasks 1 to 8
      filter_optimization_study.m      Separate study that chose the passband

  docs/
      dsp_lab_cep.pdf                       The assignment brief
      bearing_fault_detection_report.pdf    The final report
      dataset_inventory.csv                 List of every dataset file used

  results/
      12k_drive_end/          Main run, 12 kHz drive end, 2 hp, 0.007 inch
      12k_fan_end/            Second run, 12 kHz fan end
      48k_drive_end/          Third run, 48 kHz drive end
      filter_optimization/    Output of the filter optimisation study

      Each run folder holds analysis_log.txt, bearing_fault_results.mat and a
      figures folder with 24 PNG figures (fig01 to fig24).

      The filter_optimization folder holds optimization_log.txt,
      final_recommendation.txt, a Figures folder and a Tables folder of CSV
      files.

  dataset/
      CWRU-dataset-main/
          12k_Drive_End_Bearing_Fault_Data/
          12k_Fan_End_Bearing_Fault_Data/
          48k_Drive_End_Bearing_Fault_Data/
          Normal/


--------------------------------------------------------------------------------
3. REQUIREMENTS
--------------------------------------------------------------------------------

  MATLAB R2023b or newer
  Signal Processing Toolbox

The script checks the toolbox before it starts and stops with a clear message
if it is missing. The functions it needs are resample, filtfilt, firpm,
kaiserord, ellip, sosfilt, hilbert, xcorr, grpdelay, impz and zp2sos.

No other toolbox is required.


--------------------------------------------------------------------------------
4. HOW TO RUN THE MAIN SCRIPT
--------------------------------------------------------------------------------

Step 1. Open src/main_bearing_fault_analysis.m in MATLAB.

Step 2. Find the function localConfig near the bottom of the file and check
        these two paths:

            cfg.datasetRoot  = ... path to dataset\CWRU-dataset-main
            cfg.outputFolder = ... path where results should be written

        Set them to the folders on your own computer. If the dataset folder is
        not found, the selection window will ask you to browse for it.

        Important: the script deletes the old PNG files and the old
        analysis_log.txt inside cfg.outputFolder before it starts. If you want
        to keep an earlier run, change cfg.outputFolder first or copy the old
        folder somewhere else.

Step 3. Press Run. A selection window opens.

Step 4. Choose the recordings (see section 5) and press Start.

Step 5. Wait. One run takes about 2 to 5 minutes. The 48 kHz run is the
        slowest because the files are four times larger.

Step 6. The results appear in cfg.outputFolder:

            analysis_log.txt            everything printed to the console
            bearing_fault_results.mat   all numeric results
            Figures\fig01 to fig24      24 PNG figures


--------------------------------------------------------------------------------
5. THE SELECTION WINDOW
--------------------------------------------------------------------------------

The window lets you pick which four recordings to analyse. It scans the dataset
folder first, so the choices come from the files that actually exist.

Filters at the top:

    Bearing position       Drive end or Fan end
    Fault sampling rate    12 kHz or 48 kHz
    Motor load             0, 1, 2 or 3 hp
    Defect size            0.007, 0.014, 0.021 or 0.028 inch
    OR clock position      3, 6 or 12 o'clock (Outer Race only)

When you change a filter, the four rows below fill in automatically. You do not
normally need the Browse button.

Things to know:

  - The window opens with a default set already chosen. Pressing Start straight
    away reproduces the default results.

  - The status line must read MATCHED SET before Start is enabled. This means
    all four recordings share the same bearing position, load and sampling
    rate, and the three faulted ones share the same defect size.

  - If a row is empty, that combination does not exist in the CWRU dataset. The
    window says so and Start stays disabled. It never silently substitutes
    another file.

  - The Allow mismatched set checkbox is off by default. Tick it only when you
    want to compare different conditions on purpose. Every difference is listed
    before Start.

  - Normal recordings are 48 kHz and have no RPM value in some files. The
    script then uses the documented nominal speed for the load (1797, 1772,
    1750 and 1730 rpm for 0 to 3 hp) and marks it as nominal in the log.

Three runs were used for the report:

    Run 1   Drive end, 12 kHz, 2 hp, 0.007 inch, OR at 6 o'clock
            Files 99_Normal_2, 120_2, 107_2, 132@6_2

    Run 2   Fan end, 12 kHz, 2 hp, 0.007 inch, OR at 6 o'clock
            Files 99_Normal_2, 284_2, 280_2, 296_2

    Run 3   Drive end, 48 kHz, 2 hp, 0.007 inch, OR at 6 o'clock
            Files 99_Normal_2, 124_2, 111_2, 137_2


--------------------------------------------------------------------------------
6. HOW TO RUN THE FILTER OPTIMISATION STUDY
--------------------------------------------------------------------------------

src/filter_optimization_study.m is a separate script. It is not needed to
reproduce the main results. It is the study that decided the 1650 to 3650 Hz
passband and the filter specification.

It sweeps 7 filter families across 3 specification tiers over the whole CWRU
archive, at both bearing ends and both sampling rates.

Before running it, check its own cfg.datasetRoot and cfg.outputFolder near the
top of the file.

Warning: this script takes about 23 minutes to finish. It is not stuck, it is
just working through the full dataset. Its output goes to its own folder and
does not touch the main results.


--------------------------------------------------------------------------------
7. RESULTS SUMMARY OF THE THREE RUNS
--------------------------------------------------------------------------------

                                       12k DE     12k FE     48k DE
    Strongest frequency band          3000-3500  3000-3500  3000-3500 Hz
    Worst case gain in that band        20.93      13.28      17.61  dB
    Healthy RMS kept after filtering     40.13      28.29      40.13  %
    Worst case RMS separation score      47.91       1.77      26.65
    Diagnostic chart accuracy           72 / 72    68 / 72    72 / 72
    Inner race named from BPFI            yes        yes        yes
    Outer race named from BPFO            yes        yes        yes
    Ball fault named correctly             no         no         no

The five filter designs came out identical in all three runs, because they are
designed from the specification and the sampling rate alone, not from the data.

RMS is the most reliable single feature in all three runs. Crest Factor
overlaps between healthy and faulted bearings in all three runs, and Kurtosis
overlaps in two of them, so neither should be used on its own.

Detection is clearly weaker at the fan end, because the sensor sits further
from the faulted drive end bearing.

Note on the diagnostic chart: the RMS thresholds were read off the same
measurements they are tested on. The 100 percent result therefore shows that
the conditions are separable in this data. It does not show that the same
thresholds would work on a bearing the system has never seen.


--------------------------------------------------------------------------------
8. DATASET
--------------------------------------------------------------------------------

The vibration data comes from the Case Western Reserve University Bearing Data
Centre. The files are MATLAB .mat files. Each one stores the vibration signal
under a variable named like X107_DE_time for a drive end sensor or X280_FE_time
for a fan end sensor, and most store the shaft speed under X107RPM.

The script does not assume these names. It reads the file header first and
matches the channel by the file number.

Known gaps in the archive, which the report records as limitations:

  - 12 kHz drive end has no 0.028 inch Outer Race recordings.
  - 12 kHz fan end has no 0.028 inch recordings at all.
  - Some Outer Race recordings exist only at certain clock positions.
  - A few 48 kHz recordings are too short for the 1.00 to 2.00 second window
    plus the guard that follows it, so they cannot be used.
  - Files 98_Normal_1, 99_Normal_2 and the 0.028 inch drive end files store no
    RPM value.

The dataset belongs to the Case Western Reserve University Bearing Data Centre
and is used here for academic purposes only.


--------------------------------------------------------------------------------
9. TROUBLESHOOTING
--------------------------------------------------------------------------------

Error about the Signal Processing Toolbox
    The toolbox is not installed. Install it from the MATLAB Add-On Explorer.

The selection window asks for the dataset folder
    cfg.datasetRoot does not point at a real folder. Browse to the folder that
    contains 12k_Drive_End_Bearing_Fault_Data and the other three folders.

A row in the selection window is empty and Start is disabled
    That combination does not exist in the dataset. Change the defect size,
    the load or the clock position.

My earlier results disappeared
    The script clears the figures and the log inside cfg.outputFolder at the
    start of every run. Change cfg.outputFolder before running again.

The run looks frozen on Task 1
    Task 1 reads the .mat files. With 48 kHz recordings this step alone can
    take about four minutes.

================================================================================
