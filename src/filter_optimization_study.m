%% =======================================================================
%  FILTER, CUTOFF AND ORDER OPTIMIZATION STUDY
%  Bearing Fault Detection in Industrial Machines Using Vibration Signal
%  Processing, DSP Lab (EEL-325), MATLAB R2023b, Signal Processing Toolbox
%
%  HOW TO RUN
%   1  Check cfg.datasetRoot and cfg.outputFolder in localOptConfig.
%   2  First run with cfg.quickMode = true (a few minutes) to check that
%      everything loads. Then set it to false for the full study.
%   3  Press Run. Read final_recommendation.txt in the output folder.
%
%  Every number in the output is measured on the dataset at run time.
% =======================================================================

clear; clc; close all; diary off;
tAll = tic;

cfg = localOptConfig();
localOptPreflight(cfg);

logFile = fullfile(cfg.outputFolder, 'optimization_log.txt');
if exist(logFile, 'file'), delete(logFile); end
diary(logFile);

fprintf('=== FILTER, CUTOFF AND ORDER OPTIMIZATION STUDY ===\n');
fprintf('Run %s, quick mode: %s\n', datestr(now, 'dd-mmm-yyyy HH:MM:SS'), localYesNo(cfg.quickMode));
if cfg.quickMode
    fprintf('Quick mode: a reduced set for checking. Use quickMode = false for the real study.\n\n');
else
    fprintf('Full mode: this takes roughly 10 to 30 minutes, depending on the computer.\n\n');
end


%% STAGE 1 : CATALOGUE, SELECTION AND LOADING
tS = tic;
fprintf('[1] DATASET CATALOGUE, SELECTION AND LOADING\n');

catalogue   = localScanCatalogue(cfg);
nUnderstood = sum([catalogue.understood]);
fprintf('  %d .mat files found, %d understood from folder and file names\n', ...
        numel(catalogue), nUnderstood);
if nUnderstood == 0
    error('opt:EmptyDataset', 'No usable recording found under %s', cfg.datasetRoot);
end

CTXc = {};
for k = 1:numel(cfg.contexts)
    cdef = cfg.contexts(k);
    if cdef.isControl && ~cfg.runControl, continue; end
    C = localBuildContext(cdef, catalogue, cfg);
    if C.usable
        CTXc{end+1} = C; %#ok<AGROW>
    else
        fprintf('  %-44s SKIPPED: %s\n', cdef.label, C.whyNot);
    end
end
if isempty(CTXc)
    error('opt:NoContext', 'No context has both healthy and faulty recordings.');
end
CTX   = [CTXc{:}];
nCtx  = numel(CTX);
mainK = find(~[CTX.isControl]);
if isempty(mainK)
    error('opt:NoMainContext', 'Only the control context could be built. Check the dataset folders.');
end

fprintf('\n  %-44s %6s %4s %4s %4s  %-26s %-10s %s\n', 'Context', 'Normal', 'OR', 'IR', 'B', ...
        'Fault sizes (in)', 'Loads (hp)', 'Resampled');
for k = 1:nCtx
    R  = CTX(k).recs;
    tp = [R.typeIdx];
    sz = unique([R(~[R.isNormal]).diameter]);
    ld = unique([R.loadHp]);
    fprintf('  %-44s %6d %4d %4d %4d  %-26s %-10s %d of %d\n', CTX(k).label, sum(tp == 0), ...
            sum(tp == 1), sum(tp == 2), sum(tp == 3), localNumList(sz, '%.3f'), ...
            localNumList(ld, '%g'), sum([R.wasResampled]), numel(R));
end
for k = 1:nCtx
    for n = 1:numel(CTX(k).notes)
        fprintf('    note (%s): %s\n', CTX(k).name, CTX(k).notes{n});
    end
end
fprintf('  Missing or unusable combinations: %d (listed in missing_combinations.csv)\n', ...
        sum(cellfun(@(c) size(c, 1), {CTX.missing})));

localWriteSelection(CTX, cfg);
localPlotCoverage(CTX, cfg);

% Global fault rate range and the passband grid. One grid for every
% context, so a band at 12 kHz is the same band in Hz at 48 kHz.
allRates = [];
for k = 1:nCtx
    allRates = [allRates; vertcat(CTX(k).recs.rates)]; %#ok<AGROW>
    CTX(k).maxRate = max(max(vertcat(CTX(k).recs.rates)));
end
maxRateGlobal = max(allRates(:));
cfg.envMaxHz  = max(cfg.envMaxHz, ceil(1.1*cfg.nHarmonics*maxRateGlobal* ...
                    (1 + cfg.bgFactor*cfg.lineTolFrac)));

G = localBandGrid(maxRateGlobal, max([CTX.fs]), cfg);
for k = 1:nCtx
    CTX(k).fHigh   = localUpperLimit(CTX(k).fs, cfg);
    CTX(k).bandIdx = find(G.B(:,2) <= CTX(k).fHigh);
end
fprintf('\n  Fault rates span %.1f to %.1f Hz. Fastest rate %.1f Hz.\n', ...
        min(allRates(:)), maxRateGlobal, maxRateGlobal);
fprintf('  Passband grid rules (resonance band, NOT the fault rates):\n');
fprintf('    lower edge >= %d Hz  = max(%d, %d x fastest fault rate), so the band sits\n', ...
        G.fLow, cfg.minLowerEdgeHz, cfg.lowEdgeFaultMult);
fprintf('                          above the fault rate harmonics themselves\n');
fprintf('    width      >= %d Hz  = max(%d, 2 x %d harmonics x fastest rate), so the\n', ...
        G.minWidth, cfg.minBandWidthHz, cfg.nHarmonics);
fprintf('                          envelope keeps %d harmonics of every fault rate\n', cfg.nHarmonics);
for k = 1:nCtx
    fprintf('    %-44s upper edge <= %5d Hz (Nyquist %5d Hz), %3d bands\n', CTX(k).label, ...
            CTX(k).fHigh, CTX(k).fs/2, numel(CTX(k).bandIdx));
end
taskLog = localDone(cell(0,2), '1  Catalogue and loading', tS);


%% STAGE 2 : SPECTRAL INSPECTION
tS = tic;
fprintf('[2] SPECTRAL INSPECTION (where faults add energy over healthy)\n');
SPEC = cell(nCtx, 1);
for k = 1:nCtx
    SPEC{k} = localSpectralInspection(CTX(k), cfg);
    CTX(k).mainBand = SPEC{k}.mainBand;
    [gMax, iMax] = max(SPEC{k}.worstGain);
    fprintf('  %-44s strongest common rise %5.1f dB at %d-%d Hz, main code rule band %s\n', ...
            CTX(k).label, gMax, SPEC{k}.edges(iMax), SPEC{k}.edges(iMax+1), ...
            localBandText(CTX(k).mainBand));
    localPlotSpectra(CTX(k), SPEC{k}, G, cfg);
end
localWriteGainTables(CTX, SPEC, cfg);
taskLog = localDone(taskLog, '2  Spectral inspection', tS);


%% STAGE 3 : CUTOFF FREQUENCY SWEEP (SCREENING)
tS = tic;
fprintf('[3] CUTOFF FREQUENCY SWEEP, screening with a tapered frequency domain bandpass\n');
fprintf('  Each band edge has a %d Hz raised cosine taper. Screening only ranks\n', cfg.screenTaperHz);
fprintf('  the passbands. The filters that would really be used are tested in stage 4.\n');
SCR = cell(nCtx, 1);
for k = 1:nCtx
    t0 = tic;
    SCR{k} = localScreenContext(CTX(k), G, cfg);
    [~, ib] = max(SCR{k}.scoreAll);
    bb = G.B(CTX(k).bandIdx(ib), :);
    fprintf('  %-44s %3d bands x %2d records in %5.1f s. Best %s (score %.3f)\n', ...
            CTX(k).label, numel(CTX(k).bandIdx), numel(CTX(k).recs), toc(t0), ...
            localBandText(bb), SCR{k}.scoreAll(ib));
    for t = 1:3
        if ~any([CTX(k).recs.typeIdx] == t), continue; end
        [~, it] = max(SCR{k}.scoreType(t, :));
        fprintf('    best for %-11s %s\n', cfg.typeLong{t}, localBandText(G.B(CTX(k).bandIdx(it), :)));
    end
    localPlotCutoffMap(CTX(k), SCR{k}, G, cfg);
    localPlotCutoffEffect(CTX(k), SCR{k}, G, cfg);
end
localWriteScreening(CTX, SCR, G, cfg);

% Universal candidate bands: valid in every main context and best on
% average across them. Strategy A can only use a band that every sampling
% rate can realise.
commonIdx = CTX(mainK(1)).bandIdx;
for k = mainK(2:end), commonIdx = intersect(commonIdx, CTX(k).bandIdx); end
uScore = zeros(numel(commonIdx), 1);
for k = mainK
    full = nan(size(G.B, 1), 1);
    full(CTX(k).bandIdx) = SCR{k}.scoreAll;
    uScore = uScore + full(commonIdx) / numel(mainK);
end
uPick = localPickBands(uScore, G.B(commonIdx, :), cfg.nUniversalBands, cfg.maxOverlap);
universalBands = G.B(commonIdx(uPick), :);
fprintf('  Universal candidate bands (valid at every rate): %s\n', ...
        strjoin(arrayfun(@(i) localBandText(universalBands(i,:)), 1:size(universalBands,1), ...
        'UniformOutput', false), ', '));

% Candidate bands for the real filters, per context.
for k = 1:nCtx
    [CTX(k).candBands, CTX(k).candSources] = localCandidateBands(CTX(k), SCR{k}, G, ...
                                                                  universalBands, cfg);
    fprintf('  %-44s %d candidate bands for stage 4\n', CTX(k).label, size(CTX(k).candBands, 1));
    for b = 1:size(CTX(k).candBands, 1)
        fprintf('      %-14s %s\n', localBandText(CTX(k).candBands(b,:)), CTX(k).candSources{b});
    end
end
taskLog = localDone(taskLog, '3  Cutoff sweep', tS);


%% STAGE 4 : REAL FILTERS, ALL FAMILIES, THREE SPECIFICATION TIERS
tS = tic;
fprintf('[4] REAL FILTER EVALUATION\n');
fprintf('  Tiers (the same specification for every family inside a tier):\n');
for t = 1:numel(cfg.tiers)
    fprintf('    %-7s transition %4d Hz, ripple <= %.1f dB, attenuation >= %2d dB\n', ...
            cfg.tiers(t).name, cfg.tiers(t).transHz, cfg.tiers(t).Rp, cfg.tiers(t).Rs);
end
fprintf('  All filters run forwards then backwards (zero phase, as in the main code),\n');
fprintf('  so every family gets the same squared magnitude and no phase shift.\n');

designCache = containers.Map('KeyType', 'char', 'ValueType', 'any');
EV = cell(nCtx, 1);
for k = 1:nCtx
    t0 = tic;
    EV{k} = localStage4Context(CTX(k), SCR{k}, designCache, cfg);
    E = EV{k};
    fprintf('  %-44s %d configurations, %d valid, %d invalid, %.1f s\n', CTX(k).label, ...
            numel(E.keys), sum(E.valid), sum(~E.valid), toc(t0));
    localPrintTop(E, CTX(k), cfg, 8);
end
localWriteDesigns(CTX, EV, cfg);
localWriteRanking(CTX, EV, cfg);
localWriteCutoffComparison(CTX, EV, SCR, G, cfg);
for k = 1:nCtx
    localPlotRanking(CTX(k), EV{k}, cfg);
    localPlotFreqResponse(CTX(k), EV{k}, cfg);
    localPlotOriginalVsFiltered(CTX(k), EV{k}, cfg);
    localPlotEnvelopeSpectra(CTX(k), EV{k}, cfg);
end
localPlotFamilyComparison(CTX, EV, cfg);
localPlotTierOrders(CTX, EV, cfg);
taskLog = localDone(taskLog, '4  Real filter evaluation', tS);


%% STAGE 5 : FIXED ORDER SWEEP
tS = tic;
fprintf('[5] FIXED ORDER SWEEP at each context''s best passband\n');
SW = cell(nCtx, 1);
for k = mainK
    t0 = tic;
    SW{k} = localOrderSweep(CTX(k), EV{k}, cfg);
    fprintf('  %-44s band %s, %d designs, %.1f s\n', CTX(k).label, ...
            localBandText(SW{k}.band), numel(SW{k}.rows), toc(t0));
    for f = 1:numel(SW{k}.families)
        fprintf('    %-17s lowest order within %.2f of best: %s\n', ...
                SW{k}.families{f}, cfg.equivMarginScore, SW{k}.kneeText{f});
    end
    localPlotOrderSweep(CTX(k), SW{k}, cfg);
end
localWriteOrderTables(CTX, EV, SW, mainK, cfg);
taskLog = localDone(taskLog, '5  Order sweep', tS);


%% STAGE 6 : STRATEGY A / B / C WITH HELD OUT RECORDINGS
tS = tic;
fprintf('[6] STRATEGY COMPARISON (filters chosen on some loads, tested on another)\n');
U  = localUniversalKeys(EV, mainK);
CV = localStrategyCV(CTX, EV, mainK, U, cfg);
fprintf('  Validation: %s, %d universal configurations available to strategy A\n', ...
        CV.mode, numel(U.keys));
fprintf('  %-17s %-40s %6s %6s %8s %7s %7s\n', 'Strategy', 'Context', 'Acc', 'FalseA', ...
        'Line dB', 'Sep', 'Score');
for i = 1:size(CV.rows, 1)
    r = CV.rows(i, :);
    fprintf('  %-17s %-40s %6.2f %6.2f %8.2f %7.2f %7.3f\n', r{1}, r{2}, r{5}, r{6}, r{7}, r{8}, r{9});
end
fprintf('  Decision rule: a more complex strategy must beat a simpler one by more than\n');
fprintf('  %.2f in held out score, without losing accuracy, before it is preferred.\n', ...
        cfg.equivMarginScore);
fprintf('  Verdict: %s\n', CV.verdict);
localWriteCsv(fullfile(cfg.tableFolder, 'strategy_comparison.csv'), CV.header, CV.rows);
localWriteCsv(fullfile(cfg.tableFolder, 'strategy_choices_per_fold.csv'), ...
              {'Fold','Strategy','Context','Group','Configuration'}, CV.choices);
localPlotStrategies(CV, cfg);
taskLog = localDone(taskLog, '6  Strategy comparison', tS);


%% STAGE 7 : DOES THE BEST FILTER CHANGE WITH FS, DE/FE, FAULT, SIZE, LOAD
tS = tic;
fprintf('[7] FACTOR INVESTIGATION\n');
TR = localTransferMatrix(CTX, EV, designCache, cfg);
fprintf('  Score of each context''s winner when used on another context (rows = winner of,\n');
fprintf('  columns = used on). Regret = own winner score minus this score.\n');
fprintf('  %-16s', '');
for j = 1:nCtx, fprintf('%14s', CTX(j).name); end
fprintf('\n');
for i = 1:nCtx
    fprintf('  %-16s', CTX(i).name);
    for j = 1:nCtx, fprintf('%14s', localNumOrNa(TR.score(i,j), '%.3f')); end
    fprintf('\n');
end
FR = cell(nCtx, 1);
for k = 1:nCtx
    FR{k} = localFactorRegret(CTX(k), EV{k}, cfg);
end
localPrintFactorSummary(CTX, FR, cfg);
localWriteFactorTables(CTX, EV, FR, TR, cfg);
localPlotFactorComparisons(CTX, EV, FR, TR, mainK, cfg);
taskLog = localDone(taskLog, '7  Factor investigation', tS);


%% STAGE 8 : SUMMARY, REPORT AND SAVE
tS = tic;
fprintf('[8] SUMMARY AND RECOMMENDATION\n');
localWriteSummary(CTX, EV, SCR, U, CV, cfg);
reportLines = localBuildReport(CTX, EV, SW, CV, TR, FR, U, G, mainK, cfg);
fid = fopen(fullfile(cfg.outputFolder, 'final_recommendation.txt'), 'w');
for i = 1:numel(reportLines), fprintf(fid, '%s\n', reportLines{i}); end
fclose(fid);
fprintf('\n');
for i = 1:numel(reportLines), fprintf('%s\n', reportLines{i}); end

% MAT file. The signals are left out to keep the file small; they can be
% reloaded from the dataset with the list in selected_records.csv.
results = struct();
results.cfg = cfg;               results.bandGrid = G;
results.universalBands = universalBands;
results.contexts = localStripSignals(CTX);
results.spectra = SPEC;          results.screening = SCR;
results.evaluation = EV;         results.orderSweep = SW;
results.strategies = CV;         results.transfer = TR;
results.factors = FR;            results.report = reportLines;
save(fullfile(cfg.outputFolder, 'filter_optimization_results.mat'), 'results', '-v7');
taskLog = localDone(taskLog, '8  Summary and report', tS);

fprintf('=== EXECUTION SUMMARY ===\n');
for i = 1:size(taskLog, 1)
    fprintf('  %-30s OK %8.1f s\n', taskLog{i,1}, taskLog{i,2});
end
fprintf('  %-30s    %8.1f s\n', 'TOTAL', toc(tAll));
fprintf('  %d figures in %s\n', numel(dir(fullfile(cfg.figureFolder, '*.png'))), cfg.figureFolder);
fprintf('  %d tables  in %s\n', numel(dir(fullfile(cfg.tableFolder, '*.csv'))), cfg.tableFolder);
diary off;


%% ======================= LOCAL FUNCTIONS ===============================

function cfg = localOptConfig()
% Every setting of the study is here.

% ---- paths (the only two lines that normally need editing) ----
cfg.datasetRoot  = 'C:\Users\muham\Desktop\DSP LAB Project\Dataset\CWRU-dataset-main';
cfg.outputFolder = 'C:\Users\muham\Desktop\DSP LAB Project\Filter_Optimization_Results';

% ---- run size ----
% true  : 2 fault sizes, 2 loads, coarser band grid. For a first test.
% false : every size and load found in the dataset. The full study.
cfg.quickMode = false;

% ---- dataset description, the same as the main code ----
% The Normal folder rate (48 kHz) was identified from the data in the main
% project, it is not stated in the dataset README.
cfg.folderInfo = { ...
    '12k_Drive_End_Bearing_Fault_Data', 12000, 'drive',    'dataset README' ; ...
    '12k_Fan_End_Bearing_Fault_Data',   12000, 'fan',      'dataset README' ; ...
    '48k_Drive_End_Bearing_Fault_Data', 48000, 'drive',    'dataset README' ; ...
    'Normal',                           48000, 'baseline', 'identified from the data' };
cfg.normalFolder    = 'Normal';
cfg.minSignalLength = 1000;

% Analysis contexts. Each keeps its NATIVE sampling rate. The fourth is a
% control: the same 48 kHz recordings brought down to 12 kHz, so the effect
% of the sampling rate can be separated from the effect of using different
% recordings. Normal recordings are resampled to the context rate.
cfg.contexts = struct( ...
    'name',      {'12k_DE', '12k_FE', '48k_DE', '48k_DE_at12k'}, ...
    'label',     {'12 kHz Drive End', '12 kHz Fan End', '48 kHz Drive End', ...
                  '48 kHz Drive End resampled to 12 kHz'}, ...
    'folder',    {'12k_Drive_End_Bearing_Fault_Data', '12k_Fan_End_Bearing_Fault_Data', ...
                  '48k_Drive_End_Bearing_Fault_Data', '48k_Drive_End_Bearing_Fault_Data'}, ...
    'channel',   {'DE', 'FE', 'DE', 'DE'}, ...
    'bearing',   {'drive', 'fan', 'drive', 'drive'}, ...
    'fs',        {12000, 12000, 48000, 12000}, ...
    'isControl', {false, false, false, true});
cfg.runControl = true;

% ---- recording selection ----
cfg.typeShort = {'OR', 'IR', 'B'};                      % order = rate order below
cfg.typeLong  = {'Outer race', 'Inner race', 'Ball'};
cfg.diameters = [0.007 0.014 0.021 0.028];              % inch, skipped if absent
cfg.loads     = [0 1 2 3];                              % hp, skipped if absent
cfg.orClockPriority  = {'6', '3', '12'};  % OR defect position, centred (6) first
cfg.maxFilesPerGroup = 1;                 % per context, fault, size and load
% Nominal CWRU motor speeds, used ONLY when a file has no RPM variable.
cfg.nominalRpm = [1797 1772 1750 1730];   % 0, 1, 2, 3 hp

% ---- analysis window ----
cfg.skipStartSec   = 0.10;   % s, skipped at the start of every recording
cfg.guardSec       = 0.30;   % s, on both sides, absorbs filter start up
cfg.analysisSec    = 4.0;    % s, measured part, shorter if the file is short
cfg.minAnalysisSec = 1.5;    % s, a shorter recording is not used
cfg.featWinSec     = 0.25;   % s, windows for the healthy/faulty separation
cfg.envBlockSec    = 1.0;    % s, envelope spectrum blocks, 1 Hz resolution
cfg.envMaxHz       = 1000;   % Hz, raised automatically if too low
cfg.psdResSec      = 0.05;   % s, PSD block, 20 Hz resolution for stage 2
cfg.gainBinHz      = 500;    % Hz, band width of the stage 2 gain table

% ---- fault line test in the envelope spectrum ----
cfg.nHarmonics        = 3;     % harmonics of each fault rate that are checked
cfg.lineTolFrac       = 0.03;  % search +-3 % around each predicted line
cfg.bgFactor          = 8;     % background is read within +-8 x that window
cfg.detectThresholddB = 6;     % a fault is "detected" when its line score >= 6 dB

% ---- passband grid (resonance band) ----
cfg.minLowerEdgeHz   = 500;
cfg.lowEdgeFaultMult = 4;      % lower edge >= 4 x fastest fault rate
cfg.minBandWidthHz   = 1000;
cfg.bandWidthsHz     = [1000 1500 2000 3000 4000 6000 8000 12000];
cfg.bandStepFrac     = 0.25;   % band start moves by a quarter of its width
cfg.minBandStepHz    = 250;
cfg.nyquistMarginFrac = 0.04;  % keep 4 % of Nyquist free above the stop edge
cfg.screenTaperHz    = 300;    % taper of the screening bandpass

% ---- candidate bands for the real filters ----
cfg.nTopBands       = 3;       % best overall bands per context
cfg.nUniversalBands = 2;       % best bands valid at every sampling rate
cfg.maxOverlap      = 0.5;     % candidate bands overlap by at most 50 %

% ---- filter families and specification tiers ----
cfg.families = {'FIR_Kaiser', 'FIR_Hamming', 'FIR_Blackman', 'FIR_Equiripple', ...
                'IIR_Butterworth', 'IIR_Chebyshev1', 'IIR_Elliptic'};
% Medium is the spec of the main project (300 Hz, 1 dB, 40 dB).
cfg.tiers = struct('name', {'Low', 'Medium', 'High'}, 'transHz', {600, 300, 150}, ...
                   'Rp', {1, 1, 0.5}, 'Rs', {30, 40, 60});
% Lowest stopband attenuation each fixed window can give, whatever the
% order. A tier that asks for more is reported as unreachable.
cfg.windowAttenDb = struct('Hamming', 53, 'Blackman', 74);
cfg.maxFirOrder    = 4000;
cfg.maxIirExtra    = 8;        % prototype order may rise this far above the estimate
cfg.maxDesignIter  = 60;
cfg.freqResHz      = 1;        % frequency grid used to measure each filter
cfg.specTolDb      = [0.01 0.1];  % tolerance on measured ripple and attenuation, dB

% ---- fixed order sweep ----
cfg.sweepFamilies       = {'FIR_Hamming', 'FIR_Equiripple', 'IIR_Butterworth', ...
                           'IIR_Chebyshev1', 'IIR_Elliptic'};
cfg.sweepFirOrders12k   = [50 100 200 400 800];   % scaled with fs/12000
cfg.sweepIirProtoOrders = [2 3 4 6 8];            % bandpass order is twice this
cfg.sweepTier           = 2;                      % edges used to measure attenuation

% ---- scoring ----
% Terms, each scaled 0 to 1 within a context:
%  acc   correct fault type named from the envelope spectrum (fraction)
%  fa    1 - false alarm rate on healthy recordings
%  fpi   fault line prominence, faulty minus healthy at the same lines (dB)
%  sep   healthy/faulty separation of RMS, kurtosis and crest factor
%  kurt  impulsiveness kept after filtering (log10 kurtosis)
%  edb   band energy of faulty over healthy (dB)
%  smear how far the filter stretches one impact, vs the fault period
%  cost  multiplies per output sample (log scale)
%  phase group delay spread in the passband (matters for causal use only)
cfg.weights.balanced       = struct('acc',.25,'fa',.05,'fpi',.25,'sep',.15,'kurt',.10, ...
                                    'edb',.05,'smear',.05,'cost',.05,'phase',.05);
cfg.weights.diagnostic     = struct('acc',.35,'fa',.05,'fpi',.35,'sep',.15,'kurt',.10, ...
                                    'edb',0,'smear',0,'cost',0,'phase',0);
cfg.weights.implementation = struct('acc',.20,'fa',.05,'fpi',.20,'sep',.10,'kurt',.05, ...
                                    'edb',.05,'smear',.10,'cost',.15,'phase',.10);
cfg.weights.screening      = struct('acc',.30,'fa',.05,'fpi',.35,'sep',.20,'kurt',.10, ...
                                    'edb',0,'smear',0,'cost',0,'phase',0);
cfg.sepCap           = 5;      % separation scores above 5 count as 5
cfg.equivMarginScore = 0.03;   % smaller score differences are treated as equal
cfg.equivMarginAcc   = 0.05;   % smaller accuracy differences are treated as equal

% ---- figures ----
cfg.showFigures      = false;  % figures are saved, not shown, to save memory
cfg.figureResolution = 150;
cfg.fontSize         = 10;
cfg.typeColors = [0.4940 0.1840 0.5560;   % OR
                  0.4660 0.6740 0.1880;   % IR
                  0.8500 0.3250 0.0980];  % B
cfg.normalColor = [0.0000 0.4470 0.7410];
cfg.familyColors = [0.00 0.45 0.74; 0.30 0.75 0.93; 0.00 0.30 0.50; 0.85 0.33 0.10; ...
                    0.47 0.67 0.19; 0.49 0.18 0.56; 0.93 0.69 0.13];

if cfg.quickMode
    cfg.diameters       = [0.007 0.021];
    cfg.loads           = [0 2];
    cfg.bandWidthsHz    = [1000 2000 4000 8000];
    cfg.bandStepFrac    = 0.5;
    cfg.analysisSec     = 3.0;
    cfg.sweepFirOrders12k   = [50 200 800];
    cfg.sweepIirProtoOrders = [2 4 8];
end

cfg.figureFolder = fullfile(cfg.outputFolder, 'Figures');
cfg.tableFolder  = fullfile(cfg.outputFolder, 'Tables');
end


function localOptPreflight(cfg)
% Check MATLAB, the toolbox, the dataset and the output folders.
fprintf('Environment check\n');
fprintf('  MATLAB release %s\n', version('-release'));
needed  = {'resample', 'fir1', 'firpm', 'firpmord', 'kaiserord', 'kaiser', 'hamming', ...
           'blackman', 'buttord', 'cheb1ord', 'ellipord', 'butter', 'cheby1', 'ellip', ...
           'zp2sos', 'sosfilt', 'fftfilt', 'hilbert', 'xcorr'};
missing = needed(cellfun(@(f) exist(f) == 0, needed)); %#ok<EXIST>
if ~isempty(missing)
    error('opt:ToolboxMissing', 'Signal Processing Toolbox functions missing: %s', ...
          strjoin(missing, ', '));
end
fprintf('  Signal Processing Toolbox found\n');
if ~isfolder(cfg.datasetRoot)
    error('opt:DatasetMissing', 'Dataset folder not found:\n  %s\nEdit cfg.datasetRoot.', ...
          cfg.datasetRoot);
end
if ~isfolder(cfg.outputFolder), mkdir(cfg.outputFolder); end
if ~isfolder(cfg.figureFolder), mkdir(cfg.figureFolder); end
if ~isfolder(cfg.tableFolder),  mkdir(cfg.tableFolder);  end
old = [dir(fullfile(cfg.figureFolder, '*.png')); dir(fullfile(cfg.tableFolder, '*.csv'))];
for k = 1:numel(old), delete(fullfile(old(k).folder, old(k).name)); end
if ~isempty(old), fprintf('  Removed %d file(s) from the previous run\n', numel(old)); end
fprintf('  Output folder %s\n\n', cfg.outputFolder);
end


% ======================= STAGE 1 : CATALOGUE ===========================

function files = localListMatFiles(root)
% Every .mat file under root, found by walking the folders.
files = {};
stack = {root};
while ~isempty(stack)
    d = stack{end};
    stack(end) = [];
    L = dir(d);
    for k = 1:numel(L)
        nm = L(k).name;
        if L(k).isdir
            if ~strcmp(nm, '.') && ~strcmp(nm, '..'), stack{end+1} = fullfile(d, nm); end %#ok<AGROW>
        elseif numel(nm) > 4 && strcmpi(nm(end-3:end), '.mat')
            files{end+1, 1} = fullfile(d, nm); %#ok<AGROW>
        end
    end
end
files = sort(files);
end


function catalogue = localScanCatalogue(cfg)
% Read condition, size, load and rate from the documented folder names.
% The file contents are only opened later, when a recording is selected.
files = localListMatFiles(cfg.datasetRoot);
catalogue = localEmptyEntry();
catalogue(:) = [];
for k = 1:numel(files)
    catalogue(end+1) = localParseEntry(files{k}, cfg); %#ok<AGROW>
end
end


function e = localEmptyEntry()
e = struct('fullPath', '', 'relPath', '', 'fileName', '', 'folder', '', 'fsNative', NaN, ...
           'bearing', '', 'type', '', 'diameter', NaN, 'loadHp', NaN, 'clockPos', '', ...
           'fileNumber', NaN, 'understood', false);
end


function e = localParseEntry(fullPath, cfg)
e = localEmptyEntry();
e.fullPath = fullPath;
[~, base, ext] = fileparts(fullPath);
e.fileName = [base ext];
rel = fullPath;
if strncmpi(fullPath, cfg.datasetRoot, numel(cfg.datasetRoot))
    rel = fullPath(numel(cfg.datasetRoot)+1:end);
end
rel = regexprep(rel, '^[\\/]+', '');
e.relPath = rel;
parts = regexp(rel, '[\\/]', 'split');
dirs  = parts(1:end-1);

for k = 1:size(cfg.folderInfo, 1)
    if any(strcmpi(dirs, cfg.folderInfo{k,1}))
        e.folder   = cfg.folderInfo{k,1};
        e.fsNative = cfg.folderInfo{k,2};
        e.bearing  = cfg.folderInfo{k,3};
        break;
    end
end
for k = 1:numel(dirs)
    switch upper(dirs{k})
        case {'B', 'BALL'},                     e.type = 'B';
        case {'IR', 'INNERRACE', 'INNER_RACE'}, e.type = 'IR';
        case {'OR', 'OUTERRACE', 'OUTER_RACE'}, e.type = 'OR';
        case {'NORMAL'},                        e.type = 'N';
    end
    t = regexp(dirs{k}, '^0*(\d{3})$', 'tokens', 'once');
    if ~isempty(t), e.diameter = str2double(t{1}) / 1000; end
    t = regexp(dirs{k}, '^@(\d{1,2})$', 'tokens', 'once');
    if ~isempty(t), e.clockPos = t{1}; end
end
t = regexp(base, '@(\d{1,2})', 'tokens', 'once');
if ~isempty(t), e.clockPos = t{1}; end
t = regexp(base, '_(\d)$', 'tokens', 'once');
if ~isempty(t), e.loadHp = str2double(t{1}); end
t = regexp(base, '^(\d+)', 'tokens', 'once');
if ~isempty(t), e.fileNumber = str2double(t{1}); end

e.understood = ~isempty(e.folder) && ~isempty(e.type) && ~isnan(e.loadHp) && ...
               (strcmp(e.type, 'N') || ~isnan(e.diameter));
end


function R = localEmptyRec()
R = struct('ctxName', '', 'label', '', 'type', '', 'typeIdx', 0, 'isNormal', false, ...
           'diameter', NaN, 'loadHp', NaN, 'clockPos', '', 'fileName', '', 'relPath', '', ...
           'fsNative', NaN, 'fs', NaN, 'wasResampled', false, 'resampleNote', '', ...
           'varName', '', 'rpm', NaN, 'rpmSource', '', 'rates', [NaN NaN NaN], ...
           'shaftHz', NaN, 'x', [], 'iA', [0 0], 'analysisSec', 0, 'normalIdx', 0);
end


function C = localBuildContext(cdef, catalogue, cfg)
% Select, load and prepare every recording of one context.
C = cdef;
C.recs    = localEmptyRec();
C.recs(:) = [];
C.notes   = {};
C.missing = cell(0, 5);
C.usable  = false;
C.whyNot  = '';
C.maxRate = NaN;  C.fHigh = NaN;  C.bandIdx = [];  C.mainBand = [];
C.candBands = zeros(0, 2);  C.candSources = {};

ok = [catalogue.understood];
loadsAvail = unique([catalogue(ok).loadHp]);
loads = cfg.loads(ismember(cfg.loads, loadsAvail));

% Healthy recordings, one per load, read on the same sensor channel.
for L = loads
    pool = catalogue(ok & strcmp({catalogue.folder}, cfg.normalFolder) & ...
                     strcmp({catalogue.type}, 'N') & [catalogue.loadHp] == L);
    if isempty(pool)
        C.missing(end+1, :) = {C.name, 'Normal', NaN, L, 'no Normal recording at this load'};
        continue;
    end
    [~, o] = sort([pool.fileNumber]);
    [R, okR, note] = localLoadRecord(pool(o(1)), C, 'N', 0, cfg);
    if okR, C.recs(end+1) = R; else, C.missing(end+1, :) = {C.name, 'Normal', NaN, L, note}; end
end

% Faulty recordings, one per fault type, size and load.
for t = 1:3
    tp = cfg.typeShort{t};
    for d = cfg.diameters
        for L = loads
            pool = catalogue(ok & strcmp({catalogue.folder}, C.folder) & ...
                             strcmp({catalogue.type}, tp) & ...
                             abs([catalogue.diameter] - d) < 1e-9 & [catalogue.loadHp] == L);
            if isempty(pool)
                C.missing(end+1, :) = {C.name, tp, d, L, 'not in the dataset'};
                continue;
            end
            if strcmp(tp, 'OR')
                pick = [];
                for p = 1:numel(cfg.orClockPriority)
                    pick = find(strcmp({pool.clockPos}, cfg.orClockPriority{p}));
                    if ~isempty(pick), break; end
                end
                if isempty(pick)
                    C.notes{end+1} = sprintf('OR %.3f in %g hp: no preferred clock position, used %s', ...
                                             d, L, pool(1).fileName);
                    pick = 1:numel(pool);
                end
                pool = pool(pick);
            end
            [~, o] = sort([pool.fileNumber]);
            pool = pool(o(1:min(cfg.maxFilesPerGroup, numel(o))));
            for p = 1:numel(pool)
                [R, okR, note] = localLoadRecord(pool(p), C, tp, t, cfg);
                if okR
                    C.recs(end+1) = R;
                else
                    C.missing(end+1, :) = {C.name, tp, d, L, [pool(p).fileName ': ' note]};
                end
            end
        end
    end
end

isN = [C.recs.isNormal];
if ~any(isN),  C.whyNot = 'no healthy recording could be loaded'; return; end
if all(isN),   C.whyNot = 'no faulty recording could be loaded';  return; end

% Every faulty record is compared with the healthy record at the same
% load, or the nearest load if that one is missing.
iN = find(isN);
for r = find(~isN)
    [dl, j] = min(abs([C.recs(iN).loadHp] - C.recs(r).loadHp));
    C.recs(r).normalIdx = iN(j);
    if dl > 0
        C.notes{end+1} = sprintf('%s: no healthy record at %g hp, compared with %g hp', ...
                                 C.recs(r).fileName, C.recs(r).loadHp, C.recs(iN(j)).loadHp);
    end
end
C.usable = true;
end


function [R, ok, note] = localLoadRecord(entry, C, typeShort, typeIdx, cfg)
% Load one channel, bring it to the context rate, cut the analysis span.
R = localEmptyRec();
ok = false;
[x, varName, rpm, msg] = localLoadChannel(entry.fullPath, C.channel, cfg);
if isempty(x), note = msg; return; end
note = '';

R.ctxName  = C.name;
R.type     = typeShort;
R.typeIdx  = typeIdx;
R.isNormal = typeIdx == 0;
R.diameter = entry.diameter;
R.loadHp   = entry.loadHp;
R.clockPos = entry.clockPos;
R.fileName = entry.fileName;
R.relPath  = entry.relPath;
R.fsNative = entry.fsNative;
R.fs       = C.fs;
R.varName  = varName;

if entry.fsNative ~= C.fs
    % resample applies a linear phase anti aliasing lowpass and removes its
    % delay, so no aliasing and no time shift. Plain decimation would fold
    % everything above the new Nyquist back into the band.
    [p, q] = rat(C.fs / entry.fsNative);
    x = resample(x, p, q);
    R.wasResampled = true;
    R.resampleNote = sprintf('resample(x,%d,%d): %d Hz to %d Hz', p, q, entry.fsNative, C.fs);
else
    R.resampleNote = sprintf('native %d Hz', C.fs);
end

if isnan(rpm) || rpm <= 0
    li = entry.loadHp + 1;
    if li >= 1 && li <= numel(cfg.nominalRpm)
        rpm = cfg.nominalRpm(li);
        R.rpmSource = 'nominal speed for this load (no RPM in file)';
    else
        note = 'no RPM in file and no nominal speed for this load';
        return;
    end
else
    R.rpmSource = 'file';
end
R.rpm = rpm;
B = localBearingRates(rpm, C.bearing);
R.rates   = [B.BPFO, B.BPFI, B.BSF2];
R.shaftHz = B.shaftHz;

fs     = C.fs;
nSkip  = round(cfg.skipStartSec * fs);
nGuard = round(cfg.guardSec * fs);
nBlock = round(cfg.envBlockSec * fs);
nAvail = numel(x) - nSkip - 2*nGuard;
nAna   = min(round(cfg.analysisSec * fs), nAvail);
if nAna < max(round(cfg.minAnalysisSec * fs), nBlock)
    note = sprintf('only %.2f s usable after guards, %.1f s needed', ...
                   max(nAvail, 0)/fs, cfg.minAnalysisSec);
    return;
end
nAna = floor(nAna / nBlock) * nBlock;      % whole envelope blocks
span = x(nSkip+1 : nSkip + 2*nGuard + nAna);
R.x  = span(:) - mean(span);               % DC is sensor bias
R.iA = [nGuard + 1, nGuard + nAna];
R.analysisSec = nAna / fs;
if typeIdx == 0
    R.label = sprintf('Normal %g hp', R.loadHp);
else
    R.label = sprintf('%s %.3f %g hp', typeShort, R.diameter, R.loadHp);
end
ok = true;
end


function [x, varName, rpm, msg] = localLoadChannel(fullPath, channel, cfg)
% Same variable rules as the main code: X<number>_<channel>_time, ties
% broken by the file number. Nothing is assumed.
x = []; varName = ''; rpm = NaN; msg = '';
try
    info = whos('-file', fullPath);
catch ME
    msg = ['file header unreadable: ' ME.message];
    return;
end
[~, base] = fileparts(fullPath);
tok = regexp(base, '^(\d+)', 'tokens', 'once');
fileNumber = NaN;
if ~isempty(tok), fileNumber = str2double(tok{1}); end

pat = sprintf('^X(\\d+)_%s_time$', channel);
candName = {}; candID = [];
for k = 1:numel(info)
    t = regexp(info(k).name, pat, 'tokens', 'once');
    if isempty(t) || ~any(strcmp(info(k).class, {'double', 'single'})), continue; end
    sz = info(k).size;
    if numel(sz) == 2 && min(sz) == 1 && max(sz) >= cfg.minSignalLength
        candName{end+1} = info(k).name;     %#ok<AGROW>
        candID(end+1)   = str2double(t{1}); %#ok<AGROW>
    end
end
if isempty(candName)
    msg = sprintf('no %s channel in the file', channel);
    return;
end
if numel(candName) == 1
    pick = 1;
else
    pick = find(candID == fileNumber, 1);
    if isempty(pick)
        msg = sprintf('%d %s channels and none matches the file number', numel(candName), channel);
        return;
    end
end
varName = candName{pick};
tmp = load(fullPath, varName);
x = double(tmp.(varName));
x = x(:);
if any(~isfinite(x))
    x = [];
    msg = 'contains Inf or NaN samples';
    return;
end

rpmName = {}; rpmID = [];
for k = 1:numel(info)
    t = regexp(info(k).name, '^X(\d+)RPM$', 'tokens', 'once');
    if ~isempty(t) && prod(info(k).size) == 1
        rpmName{end+1} = info(k).name;     %#ok<AGROW>
        rpmID(end+1)   = str2double(t{1}); %#ok<AGROW>
    end
end
if ~isempty(rpmName)
    p = find(rpmID == candID(pick), 1);
    if isempty(p), p = find(rpmID == fileNumber, 1); end
    if isempty(p), p = 1; end
    tmp = load(fullPath, rpmName{p});
    rpm = double(tmp.(rpmName{p}));
    rpm = rpm(1);
end
end


function B = localBearingRates(rpm, bearing)
% Published CWRU multipliers of shaft speed (the same as the main code).
if strcmpi(bearing, 'fan')
    m = struct('BPFO', 3.0530, 'BPFI', 4.9469, 'BSF', 1.9874, 'FTF', 0.3817);
    B.model = 'SKF 6203-2RS JEM';
else
    m = struct('BPFO', 3.5848, 'BPFI', 5.4152, 'BSF', 2.3568, 'FTF', 0.3983);
    B.model = 'SKF 6205-2RS JEM';
end
B.shaftHz = rpm / 60;
B.BPFO = m.BPFO * B.shaftHz;
B.BPFI = m.BPFI * B.shaftHz;
B.BSF  = m.BSF  * B.shaftHz;
B.BSF2 = 2 * B.BSF;            % a ball defect strikes a race twice per spin
B.FTF  = m.FTF  * B.shaftHz;
end


function localWriteSelection(CTX, cfg)
rows = {};
for k = 1:numel(CTX)
    for r = 1:numel(CTX(k).recs)
        R = CTX(k).recs(r);
        if R.isNormal, ref = ''; else, ref = CTX(k).recs(R.normalIdx).fileName; end
        rows(end+1, :) = {CTX(k).name, R.type, R.diameter, R.loadHp, R.clockPos, R.fileName, ...
                          R.relPath, R.varName, R.fsNative, R.fs, R.resampleNote, R.rpm, ...
                          R.rpmSource, R.analysisSec, R.rates(1), R.rates(2), R.rates(3), ref}; %#ok<AGROW>
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'selected_records.csv'), ...
    {'Context','Type','Diameter_in','Load_hp','OR_clock','File','RelativePath','Variable', ...
     'NativeFs_Hz','AnalysisFs_Hz','Resampling','RPM','RPM_source','AnalysisSeconds', ...
     'BPFO_Hz','BPFI_Hz','BSF2_Hz','HealthyReference'}, rows);
miss = vertcat(CTX.missing);
localWriteCsv(fullfile(cfg.tableFolder, 'missing_combinations.csv'), ...
              {'Context','Type','Diameter_in','Load_hp','Reason'}, miss);
end


% ======================= STAGE 2 : SPECTRA ==============================

function [P, f] = localWelch(x, fs, nfft)
% One sided PSD by averaging Hann windowed blocks with 50 % overlap.
x   = x(:) - mean(x);
w   = 0.5 - 0.5*cos(2*pi*(0:nfft-1)' / nfft);
U   = sum(w.^2);
hop = nfft / 2;
st  = 1:hop:(numel(x) - nfft + 1);
acc = zeros(nfft/2 + 1, 1);
for s = st
    X   = fft(x(s:s+nfft-1) .* w);
    acc = acc + abs(X(1:nfft/2+1)).^2;
end
P = acc / (numel(st) * fs * U);
P(2:end-1) = 2 * P(2:end-1);
f = (0:nfft/2)' * fs / nfft;
end


function SP = localSpectralInspection(C, cfg)
fs   = C.fs;
nfft = 2 * round(fs * cfg.psdResSec / 2);
R    = C.recs;
nR   = numel(R);
for r = 1:nR
    [p, f] = localWelch(R(r).x(R(r).iA(1):R(r).iA(2)), fs, nfft);
    if r == 1, P = zeros(numel(f), nR); end
    P(:, r) = p;
end
edges = 0 : cfg.gainBinHz : floor(fs/2 / cfg.gainBinHz) * cfg.gainBinHz;
nb = numel(edges) - 1;
BP = zeros(nb, nR);
for b = 1:nb
    idx = f >= edges(b) & f < edges(b+1);
    BP(b, :) = sum(P(idx, :), 1);
end
gain = nan(nR, nb);
for r = find(~[R.isNormal])
    gain(r, :) = 10*log10(BP(:, r)' ./ BP(:, R(r).normalIdx)');
end
tp = [R.typeIdx];
typeGain = nan(3, nb);
meanPsd  = nan(numel(f), 4);
meanPsd(:, 1) = mean(10*log10(P(:, tp == 0) + eps), 2);
for t = 1:3
    if any(tp == t)
        typeGain(t, :)    = mean(gain(tp == t, :), 1);
        meanPsd(:, t + 1) = mean(10*log10(P(:, tp == t) + eps), 2);
    end
end

% The band the MAIN code would choose: 0.007 in at 0 hp, worst case over
% the three faults, the same rule as localChooseBand. Used as a reference.
sel = ~[R.isNormal] & abs([R.diameter] - 0.007) < 1e-9 & [R.loadHp] == 0;
if numel(unique(tp(sel))) < 3, sel = ~[R.isNormal]; SP.mainNote = 'all faults (0.007 in at 0 hp incomplete)';
else, SP.mainNote = '0.007 in, 0 hp, as in the main code defaults'; end
g = nan(3, nb);
for t = 1:3
    if any(sel & tp == t), g(t, :) = mean(gain(sel & tp == t, :), 1); end
end
worst = min(g, [], 1);
minWidth = max(1000, 8 * C.maxRate);
SP.mainBand = localChooseBandMainRule(edges, worst(:), fs, minWidth);

SP.f = f;  SP.meanPsd = meanPsd;  SP.edges = edges;  SP.gain = gain;
SP.typeGain = typeGain;  SP.worstGain = worst(:);
end


function band = localChooseBandMainRule(bandEdges, worstGain, fs, minWidth)
% Copy of the main code's localChooseBand, used only to test the band that
% the main project would pick against the other candidates.
band = [];
[bestGain, b0] = max(worstGain);
if isempty(bestGain) || ~isfinite(bestGain) || bestGain <= 3, return; end
thr = max(0.5*bestGain, 3);
lo = b0; hi = b0;
while lo > 1 && worstGain(lo-1) >= thr, lo = lo - 1; end
while hi < numel(worstGain) && worstGain(hi+1) >= thr, hi = hi + 1; end
while (bandEdges(hi+1) - bandEdges(lo)) < minWidth
    gLo = -inf; gHi = -inf;
    if lo > 1, gLo = worstGain(lo-1); end
    if hi < numel(worstGain), gHi = worstGain(hi+1); end
    if ~isfinite(gLo) && ~isfinite(gHi), break; end
    if gHi >= gLo, hi = hi + 1; else, lo = lo - 1; end
end
band = [bandEdges(lo) bandEdges(hi+1)];
band = 50 * round(band / 50);
band(1) = max(band(1), 350);
band(2) = min(band(2), 50 * floor(0.45 * fs / 50));
if diff(band) < 500, band = []; end
end


% ======================= STAGE 3 : PASSBAND GRID ========================

function fHigh = localUpperLimit(fs, cfg)
% Highest upper passband edge that still leaves room for the widest
% transition band and a margin below Nyquist.
nyq   = fs / 2;
fHigh = 50 * floor((nyq - max([cfg.tiers.transHz]) - cfg.nyquistMarginFrac*nyq) / 50);
end


function G = localBandGrid(maxRate, fsMax, cfg)
% Passbands of several widths, each slid along the spectrum.
fLow = 50 * ceil(max(cfg.minLowerEdgeHz, cfg.lowEdgeFaultMult * maxRate) / 50);
minW = 50 * ceil(max(cfg.minBandWidthHz, 2 * cfg.nHarmonics * maxRate) / 50);
fHi  = localUpperLimit(fsMax, cfg);
widths = unique([minW, cfg.bandWidthsHz(cfg.bandWidthsHz >= minW)]);
B = zeros(0, 2);
for w = widths
    step = max(cfg.minBandStepHz, 50 * round(cfg.bandStepFrac * w / 50));
    for f1 = fLow : step : (fHi - w)
        B(end+1, :) = [f1, f1 + w]; %#ok<AGROW>
    end
end
G.B = B;  G.fLow = fLow;  G.minWidth = minW;  G.widths = widths;
end


function H = localTaperMask(N, fs, f1, f2, tw)
% One sided bandpass with raised cosine edges. Multiplying the FFT of a
% record by H and taking the inverse FFT gives the ANALYTIC signal of the
% band: its real part is the band signal, its magnitude is the envelope.
k = (1:floor((N-1)/2))';
f = k * fs / N;
m = double(f >= f1 & f <= f2);
lo = f > f1 - tw & f < f1;
m(lo) = 0.5 * (1 - cos(pi * (f(lo) - (f1 - tw)) / tw));
hi = f > f2 & f < f2 + tw;
m(hi) = 0.5 * (1 + cos(pi * (f(hi) - f2) / tw));
H = zeros(N, 1);
H(k + 1) = 2 * m;
end


% ======================= SIGNAL MEASUREMENTS ===========================

function v = localFeatures5(x)
% [RMS Variance Kurtosis Peak CrestFactor], the five features of Task 6.
x  = x(:) - mean(x);
N  = numel(x);
m2 = sum(x.^2) / N;
v  = [sqrt(m2), sum(x.^2)/(N-1), (sum(x.^4)/N) / (m2^2 + eps), max(abs(x)), ...
      max(abs(x)) / (sqrt(m2) + eps)];
end


function E = localEnvSpectrum(e, fs, cfg)
% Amplitude spectrum of the envelope, averaged over 1 s Hann blocks.
nB  = round(cfg.envBlockSec * fs);
nBl = floor(numel(e) / nB);
df  = fs / nB;
nK  = min(floor(nB/2), floor(cfg.envMaxHz / df) + 1);
w   = 0.5 - 0.5*cos(2*pi*(0:nB-1)' / nB);
acc = zeros(nK, 1);
for b = 1:nBl
    seg = e((b-1)*nB + 1 : b*nB);
    seg = seg(:) - mean(seg);
    X   = fft(seg .* w);
    acc = acc + abs(X(1:nK));
end
E.amp = 2 * acc / (nBl * sum(w));
E.f   = (0:nK-1)' * df;
E.df  = df;
end


function [S, P] = localLineScores(E, rates, cfg)
% Line score of each fault type in the envelope spectrum.
% For every harmonic h of a predicted rate, prominence = tallest bin within
% +-3 % of h x rate, divided by the median of the background around it, in
% dB. The type score is the mean over the harmonics, negatives counted as 0.
% Even pure noise gives a few dB here, which is why the healthy record at
% the same load is always measured the same way and subtracted.
nH = cfg.nHarmonics;
S  = zeros(1, 3);
P  = zeros(3, nH);
for t = 1:3
    for h = 1:nH
        f0  = h * rates(t);
        tol = max(cfg.lineTolFrac * f0, 2 * E.df);
        bgw = cfg.bgFactor * tol;
        if ~isfinite(f0) || f0 + bgw > E.f(end), continue; end
        d   = abs(E.f - f0);
        win = d <= tol;
        bg  = d <= bgw & ~win & E.f > 0;
        if ~any(win) || ~any(bg), continue; end
        pk   = max(E.amp(win));
        base = median(E.amp(bg));
        if base > 0 && pk > 0, P(t, h) = 20 * log10(pk / base); end
    end
    S(t) = mean(max(P(t, :), 0));
end
end


function m = localEvalSignal(y, env, R, fs, cfg)
% Every measurement of one filtered record, taken inside the analysis span
% only, so filter start up in the guards never enters a number.
iA = R.iA(1):R.iA(2);
ya = y(iA);
ea = env(iA);
m.f5 = localFeatures5(ya);
nW = round(cfg.featWinSec * fs);
st = 1 : round(nW/2) : (numel(ya) - nW + 1);
W  = zeros(numel(st), 3);
for k = 1:numel(st)
    v = localFeatures5(ya(st(k) : st(k) + nW - 1));
    W(k, :) = [log10(v(1) + eps), v(3), v(5)];   % log RMS, kurtosis, crest
end
m.wmu = mean(W, 1);
m.wsd = std(W, 0, 1);
m.S   = localLineScores(localEnvSpectrum(ea, fs, cfg), R.rates, cfg);
end


function M = localNewMetricStore(nR, nC)
M.S   = nan(nR, nC, 3);
M.F5  = nan(nR, nC, 5);
M.WMU = nan(nR, nC, 3);
M.WSD = nan(nR, nC, 3);
end


function M = localStoreMetric(M, r, c, m)
M.S(r, c, :)   = reshape(m.S,   1, 1, 3);
M.F5(r, c, :)  = reshape(m.f5,  1, 1, 5);
M.WMU(r, c, :) = reshape(m.wmu, 1, 1, 3);
M.WSD(r, c, :) = reshape(m.wsd, 1, 1, 3);
end


function RM = localRecordMetrics(M, recs, cfg)
% Per record and per configuration:
%  CORR  1 if the fault type named by the envelope spectrum is the true one
%  FA    1 if a healthy record shows a fault line (false alarm)
%  FPI   line score of the true fault minus the healthy record's score at
%        the same lines, in dB
%  SEP   separation of windowed log RMS, kurtosis and crest factor from the
%        healthy record, |mean difference| / (sum of standard deviations)
%  LKURT log10 kurtosis of the filtered record
%  EDB   band RMS of faulty over healthy, in dB
%  PRED  index of the named fault type
[nR, nC, ~] = size(M.S);
RM.CORR = nan(nR, nC);  RM.FA = nan(nR, nC);  RM.FPI = nan(nR, nC);
RM.SEP  = nan(nR, nC);  RM.LKURT = nan(nR, nC);  RM.EDB = nan(nR, nC);
RM.PRED = nan(nR, nC);
thr = cfg.detectThresholddB;
for r = 1:nR
    Sr = reshape(M.S(r, :, :), nC, 3);
    valid = all(isfinite(Sr), 2)';
    [mx, pred] = max(Sr, [], 2);
    det = (mx >= thr)';
    pred = pred';
    if recs(r).isNormal
        RM.FA(r, valid) = det(valid);
        continue;
    end
    t = recs(r).typeIdx;
    n = recs(r).normalIdx;
    c = double(det & pred == t);
    RM.CORR(r, valid) = c(valid);
    RM.PRED(r, valid) = pred(valid);
    RM.FPI(r, :) = M.S(r, :, t) - M.S(n, :, t);
    sep = zeros(3, nC);
    for j = 1:3
        d = abs(M.WMU(r, :, j) - M.WMU(n, :, j)) ./ (M.WSD(r, :, j) + M.WSD(n, :, j) + eps);
        sep(j, :) = min(d, cfg.sepCap);
    end
    RM.SEP(r, :)   = mean(sep, 1);
    RM.LKURT(r, :) = log10(M.F5(r, :, 3));
    RM.EDB(r, :)   = 20 * log10(M.F5(r, :, 1) ./ M.F5(n, :, 1));
end
end


function m = localColMean(X)
% Mean of every column, ignoring NaN. A column of NaN gives NaN.
v = ~isnan(X);
X(~v) = 0;
n = sum(v, 1);
m = sum(X, 1) ./ max(n, 1);
m(n == 0) = NaN;
end


function A = localAggregateRM(RM, rowMask)
% Average the record metrics over the selected rows, per configuration.
rowMask = logical(rowMask(:));
A.acc   = localColMean(RM.CORR(rowMask, :));
A.fa    = localColMean(RM.FA(rowMask, :));
A.fpi   = localColMean(RM.FPI(rowMask, :));
A.sep   = localColMean(RM.SEP(rowMask, :));
A.lkurt = localColMean(RM.LKURT(rowMask, :));
A.edb   = localColMean(RM.EDB(rowMask, :));
A.nFault  = sum(rowMask & any(~isnan(RM.CORR), 2));
A.nNormal = sum(rowMask & any(~isnan(RM.FA), 2));
end


function rng = localRanges(A, DM)
% Low and high value of every scaled term, from the full context.
names = {'fpi', 'sep', 'lkurt', 'edb'};
src   = {A.fpi, A.sep, A.lkurt, A.edb};
for i = 1:numel(names), rng.(names{i}) = localLoHi(src{i}); end
rng.smear = localLoHi(DM.smear);
rng.cost  = localLoHi(DM.cost);
rng.phase = localLoHi(DM.phase);
end


function r = localLoHi(v)
v = v(isfinite(v));
if isempty(v), r = [0 1]; return; end
r = [min(v) max(v)];
if r(2) - r(1) < 1e-12, r(2) = r(1) + 1; end
end


function y = localN01(v, r)
y = (v - r(1)) / (r(2) - r(1));
y = min(max(y, 0), 1);
end


function sc = localComposite(A, DM, w, rng)
% Weighted score, 0 to 1, higher is better. Every term is explained in
% localOptConfig. Invalid configurations stay NaN.
tFa = 1 - A.fa;
tFa(isnan(tFa)) = 1;
sc = w.acc   * A.acc ...
   + w.fa    * tFa ...
   + w.fpi   * localN01(A.fpi,   rng.fpi) ...
   + w.sep   * localN01(A.sep,   rng.sep) ...
   + w.kurt  * localN01(A.lkurt, rng.lkurt) ...
   + w.edb   * localN01(A.edb,   rng.edb) ...
   + w.smear * (1 - localN01(DM.smear, rng.smear)) ...
   + w.cost  * (1 - localN01(DM.cost,  rng.cost)) ...
   + w.phase * (1 - localN01(DM.phase, rng.phase));
sc(isnan(A.acc)) = NaN;
end


function i = localArgmax(v)
% Index of the largest finite value, or [] when there is none.
v(~isfinite(v)) = -inf;
[m, i] = max(v);
if isempty(m) || ~isfinite(m), i = []; end
end


% ======================= STAGE 3 : SCREENING ============================

function SCR = localScreenContext(C, G, cfg)
% Score every passband of the grid on every record of the context.
fs   = C.fs;
bIdx = C.bandIdx;
nB   = numel(bIdx);
nR   = numel(C.recs);
M    = localNewMetricStore(nR, nB);
Mraw = localNewMetricStore(nR, 1);
nextReport = 0.25;  t0 = tic;
for r = 1:nR
    if r / nR >= nextReport
        fprintf('      %s screening %3.0f %% (%d of %d records, %.0f s)\n', C.name, 100*r/nR, r, nR, toc(t0));
        nextReport = nextReport + 0.25;
    end
    R = C.recs(r);
    x = R.x;
    N = numel(x);
    X = fft(x);
    a = hilbert(x);                                   % unfiltered reference
    Mraw = localStoreMetric(Mraw, r, 1, localEvalSignal(x, abs(a), R, fs, cfg));
    for b = 1:nB
        H = localTaperMask(N, fs, G.B(bIdx(b), 1), G.B(bIdx(b), 2), cfg.screenTaperHz);
        a = ifft(X .* H);
        M = localStoreMetric(M, r, b, localEvalSignal(real(a), abs(a), R, fs, cfg));
    end
end
SCR.M     = M;
SCR.RM    = localRecordMetrics(M, C.recs, cfg);
SCR.rawRM = localRecordMetrics(Mraw, C.recs, cfg);
SCR.bands = G.B(bIdx, :);

DM0 = struct('smear', zeros(1, nB), 'cost', zeros(1, nB), 'phase', zeros(1, nB));
SCR.DM0 = DM0;
allRows = true(nR, 1);
SCR.A   = localAggregateRM(SCR.RM, allRows);
SCR.rng = localRanges(SCR.A, DM0);
w = cfg.weights.screening;
SCR.scoreAll = localComposite(SCR.A, DM0, w, SCR.rng);
SCR.scoreType = nan(3, nB);
isN = [C.recs.isNormal];
tp  = [C.recs.typeIdx];
for t = 1:3
    if ~any(tp == t), continue; end
    A = localAggregateRM(SCR.RM, isN | tp == t);
    SCR.scoreType(t, :) = localComposite(A, DM0, w, SCR.rng);
end

% Best band for every fault type, size and load on its own.
SCR.factorRows = cell(0, 8);
lv = localFactorLevels(C.recs);
for f = 1:numel(lv)
    A  = localAggregateRM(SCR.RM, lv(f).mask);
    sc = localComposite(A, DM0, w, SCR.rng);
    i  = localArgmax(sc);
    if isempty(i), continue; end
    SCR.factorRows(end+1, :) = {lv(f).factor, lv(f).level, SCR.bands(i,1), SCR.bands(i,2), ...
                                sc(i), A.acc(i), A.fpi(i), lv(f).nFault};
end
end


function lv = localFactorLevels(recs)
% Masks for every level of fault type, fault size and motor load. Type and
% size levels keep all healthy records as the reference; a load level keeps
% only the records at that load.
isN = [recs.isNormal];
tp  = [recs.typeIdx];
dm  = [recs.diameter];
ld  = [recs.loadHp];
names = {'OR', 'IR', 'B'};
lv = struct('factor', {}, 'level', {}, 'mask', {}, 'nFault', {});
for t = 1:3
    if any(tp == t)
        lv(end+1) = struct('factor', 'FaultType', 'level', names{t}, ...
                           'mask', isN | tp == t, 'nFault', sum(tp == t)); %#ok<AGROW>
    end
end
for d = unique(dm(~isN))
    m = ~isN & abs(dm - d) < 1e-9;
    lv(end+1) = struct('factor', 'Diameter', 'level', sprintf('%.3f', d), ...
                       'mask', isN | m, 'nFault', sum(m)); %#ok<AGROW>
end
for L = unique(ld)
    m = ld == L;
    if any(m & ~isN) && any(m & isN)
        lv(end+1) = struct('factor', 'Load', 'level', sprintf('%g hp', L), ...
                           'mask', m, 'nFault', sum(m & ~isN)); %#ok<AGROW>
    end
end
end


function idx = localPickBands(score, B, n, maxOverlap)
% Up to n bands in order of score, skipping any band that overlaps an
% already chosen one by more than maxOverlap (intersection over union).
idx = [];
[~, o] = sort(score(:), 'descend');
o = o(isfinite(score(o)));
for i = o'
    okBand = true;
    for j = idx
        if localBandOverlap(B(i, :), B(j, :)) > maxOverlap, okBand = false; break; end
    end
    if okBand, idx(end+1) = i; end %#ok<AGROW>
    if numel(idx) >= n, break; end
end
end


function r = localBandOverlap(a, b)
inter = max(0, min(a(2), b(2)) - max(a(1), b(1)));
uni   = max(a(2), b(2)) - min(a(1), b(1));
r = inter / uni;
end


function [cand, src] = localCandidateBands(C, SCR, G, universalBands, cfg)
% Bands that go on to the real filter test: the best overall, the best per
% fault type, the universal bands and the band the main code would choose.
B = SCR.bands;
cand = zeros(0, 2);
src  = {};
top = localPickBands(SCR.scoreAll, B, cfg.nTopBands, cfg.maxOverlap);
for i = 1:numel(top)
    [cand, src] = localAddBand(cand, src, B(top(i), :), sprintf('screening top %d', i));
end
for t = 1:3
    i = localArgmax(SCR.scoreType(t, :));
    if ~isempty(i)
        [cand, src] = localAddBand(cand, src, B(i, :), ['best for ' cfg.typeShort{t}]);
    end
end
for i = 1:size(universalBands, 1)
    if universalBands(i, 2) <= C.fHigh
        [cand, src] = localAddBand(cand, src, universalBands(i, :), sprintf('universal %d', i));
    end
end
if ~isempty(C.mainBand)
    [cand, src] = localAddBand(cand, src, C.mainBand, 'main code rule');
end
end


function [cand, src] = localAddBand(cand, src, band, label)
i = find(cand(:, 1) == band(1) & cand(:, 2) == band(2), 1);
if isempty(i)
    cand(end+1, :) = band;
    src{end+1} = label;
else
    src{i} = [src{i} ', ' label];
end
end


% ======================= STAGE 4 : FILTER DESIGN ========================

function D = localEmptyDesign()
D = struct('family', '', 'kind', 'none', 'designMode', '', 'tierName', '', 'f1', NaN, ...
           'f2', NaN, 'fs', NaN, 'fS1', NaN, 'fS2', NaN, 'transHz', NaN, 'Rp', NaN, ...
           'Rs', NaN, 'valid', false, 'reason', '', 'b', [], 'sos', [], 'g', 1, ...
           'order', NaN, 'protoOrder', NaN, 'nTaps', NaN, 'nSections', NaN, ...
           'estOrder', NaN, 'iterations', 0, 'ripple', NaN, 'atten', NaN, 'meets', false, ...
           'stable', false, 'maxPole', NaN, 'gdMeanSamples', NaN, 'gdSpreadSamples', NaN, ...
           'gdMeanMs', NaN, 'gdSpreadMs', NaN, 'mults', NaN, 'multsFolded', NaN, ...
           'width90Ms', NaN, 'settleMs', NaN, 'settlesInGuard', false, ...
           'fPlot', [], 'HdbPlot', [], 'gdPlot', []);
end


function key = localConfigKey(family, tierName, f1, f2)
key = sprintf('%s|%s|%d|%d', family, tierName, round(f1), round(f2));
end


function D = localGetDesign(cache, family, tier, f1, f2, fs, cfg)
% Designs depend only on family, tier, band and fs, so each is made once.
ck = sprintf('%s|%g|%g|%g|%g', family, tier.transHz, f1, f2, fs);
ck = [ck '|' tier.name];
if isKey(cache, ck)
    D = cache(ck);
else
    D = localDesignSpec(family, tier, f1, f2, fs, cfg);
    cache(ck) = D; %#ok<NASGU>  (containers.Map is a handle, the entry is kept)
end
end


function D = localDesignSpec(family, tier, f1, f2, fs, cfg)
% Lowest order filter of this family that MEETS the tier specification,
% checked on the measured response. Design function estimates are only a
% starting point, because they are often slightly off.
D = localEmptyDesign();
D.family = family;  D.designMode = 'spec';  D.tierName = tier.name;
D.f1 = f1;  D.f2 = f2;  D.fs = fs;
D.transHz = tier.transHz;  D.Rp = tier.Rp;  D.Rs = tier.Rs;
D.fS1 = f1 - tier.transHz;
D.fS2 = f2 + tier.transHz;
nyq = fs / 2;
if D.fS1 <= 0 || D.fS2 >= nyq || f2 <= f1
    D.reason = sprintf('transition does not fit: stop edges %g and %g Hz, Nyquist %g Hz', ...
                       D.fS1, D.fS2, nyq);
    return;
end
devP = (10^(tier.Rp/20) - 1) / (10^(tier.Rp/20) + 1);
devS = 10^(-tier.Rs/20);
fc   = [D.fS1 f1 f2 D.fS2];
WnW  = [f1 - tier.transHz/2, f2 + tier.transHz/2] / nyq;   % window FIR cutoffs
try
    switch family
        case 'FIR_Kaiser'
            [n0, Wn, beta, ftype] = kaiserord(fc, [0 1 0], [devS devP devS], fs);
            D = localSearchFIR(D, @(n) fir1(n, Wn, ftype, kaiser(n+1, beta), 'noscale'), n0, 0.9, cfg);
        case 'FIR_Hamming'
            if tier.Rs > cfg.windowAttenDb.Hamming - 1
                D.reason = sprintf('a Hamming window gives at most about %d dB, %d dB asked', ...
                                   cfg.windowAttenDb.Hamming, tier.Rs);
                return;
            end
            n0 = ceil(3.3 * fs / tier.transHz);
            D = localSearchFIR(D, @(n) fir1(n, WnW, 'bandpass', hamming(n+1)), n0, 0.7, cfg);
        case 'FIR_Blackman'
            if tier.Rs > cfg.windowAttenDb.Blackman - 1
                D.reason = sprintf('a Blackman window gives at most about %d dB, %d dB asked', ...
                                   cfg.windowAttenDb.Blackman, tier.Rs);
                return;
            end
            n0 = ceil(5.5 * fs / tier.transHz);
            D = localSearchFIR(D, @(n) fir1(n, WnW, 'bandpass', blackman(n+1)), n0, 0.7, cfg);
        case 'FIR_Equiripple'
            [n0, fo, ao, wts] = firpmord(fc, [0 1 0], [devS devP devS], fs);
            D = localSearchFIR(D, @(n) firpm(n, fo, ao, wts), n0, 1.0, cfg);
        case 'IIR_Butterworth'
            [n0, Wn] = buttord([f1 f2]/nyq, [D.fS1 D.fS2]/nyq, tier.Rp, tier.Rs);
            D = localSearchIIR(D, @(n) localZpk(1, n, Wn, tier), n0, cfg);
        case 'IIR_Chebyshev1'
            [n0, Wn] = cheb1ord([f1 f2]/nyq, [D.fS1 D.fS2]/nyq, tier.Rp, tier.Rs);
            D = localSearchIIR(D, @(n) localZpk(2, n, Wn, tier), n0, cfg);
        case 'IIR_Elliptic'
            [n0, Wn] = ellipord([f1 f2]/nyq, [D.fS1 D.fS2]/nyq, tier.Rp, tier.Rs);
            D = localSearchIIR(D, @(n) localZpk(3, n, Wn, tier), n0, cfg);
        otherwise
            D.reason = 'unknown family';
    end
catch ME
    D.valid  = false;
    D.reason = ['design failed: ' ME.message];
end
end


function [z, p, k] = localZpk(which, n, Wn, tier)
% Bandpass in zero pole gain form, so it can go straight to second order
% sections without forming badly conditioned high order polynomials.
switch which
    case 1, [z, p, k] = butter(n, Wn);
    case 2, [z, p, k] = cheby1(n, tier.Rp, Wn);
    case 3, [z, p, k] = ellip(n, tier.Rp, tier.Rs, Wn);
end
end


function D = localSearchFIR(D, makeFcn, n0, startFrac, cfg)
% Raise an even order in small steps until the measured response passes.
D.estOrder = n0;
if n0 > cfg.maxFirOrder
    D.reason = sprintf('estimated order %d is above the %d limit', n0, cfg.maxFirOrder);
    return;
end
n = max(4, 2 * round(startFrac * n0 / 2));
for it = 1:cfg.maxDesignIter
    b = makeFcn(n);
    D = localPackFIR(D, b, n);
    D = localMeasureDesign(D, cfg);
    D.iterations = it;
    if D.meets || n >= cfg.maxFirOrder, break; end
    n = n + max(2, 2 * round(0.01 * n));
end
D = localFinishValidity(D, cfg);
end


function D = localPackFIR(D, b, n)
D.kind  = 'fir';
D.b     = b(:).';
D.sos   = [];
D.g     = 1;
D.order = n;
D.nTaps = n + 1;
D.mults = n + 1;
D.multsFolded = ceil((n + 1) / 2);   % linear phase: each coefficient used twice
end


function D = localSearchIIR(D, makeFcn, n0, cfg)
% Prototype order n gives a bandpass of order 2n in n second order sections.
D.estOrder = 2 * n0;
for n = n0 : n0 + cfg.maxIirExtra
    [z, p, k] = makeFcn(n);
    [sos, g]  = zp2sos(z, p, k);
    D.kind = 'iir';  D.b = [];  D.sos = sos;  D.g = g;
    D.protoOrder = n;  D.order = 2 * n;  D.nSections = size(sos, 1);
    D.mults = 5 * size(sos, 1) + 1;
    D.multsFolded = D.mults;
    D = localMeasureDesign(D, cfg);
    D.iterations = n - n0 + 1;
    if D.meets && D.stable && D.settlesInGuard, break; end
end
D = localFinishValidity(D, cfg);
end


function D = localFinishValidity(D, cfg) %#ok<INUSD>
if strcmp(D.designMode, 'spec')
    D.valid = D.meets && D.stable && D.settlesInGuard;
else
    D.valid = D.stable && D.settlesInGuard;
end
if D.valid, D.reason = ''; return; end
if ~D.stable
    D.reason = sprintf('unstable, pole radius %.6f', D.maxPole);
elseif ~D.settlesInGuard
    D.reason = sprintf('impulse response lasts %.0f ms, longer than the guard', D.settleMs);
elseif ~D.meets
    D.reason = sprintf('spec not met at order %d (ripple %.2f dB, attenuation %.1f dB)', ...
                       D.order, D.ripple, D.atten);
end
end


function g = localGdPoly(c, nPts)
% Group delay of one polynomial on nPts points from 0 to fs/2, by the FFT
% method: tau = Re{ FFT(n c[n]) / FFT(c[n]) }.
M = 2 * nPts;
c = c(:);
n = (0:numel(c)-1)';
num = fft(n .* c, M);
den = fft(c, M);
g = real(num(1:nPts) ./ den(1:nPts));
end


function D = localMeasureDesign(D, cfg)
% Measure what the filter really does: ripple, attenuation, group delay,
% stability and how long one impact rings after filtering.
fs   = D.fs;
nPts = 2^nextpow2(fs / 2 / cfg.freqResHz);
M    = 2 * nPts;
f    = (0:nPts-1)' * fs / M;
switch D.kind
    case 'fir'
        H  = fft(D.b(:), M);
        H  = H(1:nPts);
        if max(abs(D.b - fliplr(D.b))) <= 1e-9 * max(abs(D.b))
            gd = (numel(D.b) - 1) / 2 * ones(nPts, 1);   % symmetric: exactly linear phase
        else
            gd = localGdPoly(D.b, nPts);
        end
    case 'iir'
        H  = D.g * ones(nPts, 1);
        gd = zeros(nPts, 1);
        for s = 1:size(D.sos, 1)
            Hb = fft(D.sos(s, 1:3).', M);
            Ha = fft(D.sos(s, 4:6).', M);
            H  = H .* Hb(1:nPts) ./ Ha(1:nPts);
            gd = gd + localGdPoly(D.sos(s, 1:3), nPts) - localGdPoly(D.sos(s, 4:6), nPts);
        end
end
Hdb = 20 * log10(abs(H) + eps);
inP = f >= D.f1 & f <= D.f2;
inS = f <= D.fS1 | f >= D.fS2;
D.passMaxDb = max(Hdb(inP));
D.ripple = D.passMaxDb - min(Hdb(inP));
D.atten  = D.passMaxDb - max(Hdb(inS));
% Small measurement tolerance: Chebyshev and elliptic designs sit exactly
% on the ripple limit, and a 0.0004 dB overshoot from the frequency grid
% must not push the order search past the true minimum.
D.meets  = D.ripple <= D.Rp + cfg.specTolDb(1) && D.atten >= D.Rs - cfg.specTolDb(2);

gP = gd(inP);
D.gdMeanSamples   = mean(gP);
D.gdSpreadSamples = max(gP) - min(gP);
D.gdMeanMs        = 1000 * D.gdMeanSamples / fs;
D.gdSpreadMs      = 1000 * D.gdSpreadSamples / fs;

if strcmp(D.kind, 'fir')
    D.stable = true;  D.maxPole = 0;
else
    p = [];
    for s = 1:size(D.sos, 1), p = [p; roots(D.sos(s, 4:6))]; end %#ok<AGROW>
    D.maxPole = max(abs(p));
    D.stable  = D.maxPole < 1;
end

% One impact through the forward and backward pass: the effective response
% is the autocorrelation of h. width90 is the time that holds 90 % of its
% energy. It is compared with the fault period later (smear ratio).
L = round(cfg.guardSec * fs);
if strcmp(D.kind, 'fir')
    h = zeros(L, 1);
    nb = min(numel(D.b), L);
    h(1:nb) = D.b(1:nb);
    iLast = numel(D.b);
else
    h = D.g * sosfilt(D.sos, [1; zeros(L-1, 1)]);
    ha = abs(h);
    iLast = find(ha > 1e-3 * max(ha), 1, 'last');
end
D.settleMs = 1000 * iLast / fs;
D.settlesInGuard = iLast < L - round(0.01 * fs) && all(isfinite(h));
M2 = 2^nextpow2(2 * L);
r  = real(ifft(abs(fft(h, M2)).^2));
rr = [r(M2-L+2:M2); r(1:L)];
e  = rr.^2 / sum(rr.^2);
cu = cumsum(e);
D.width90Ms = 1000 * (find(cu >= 0.95, 1) - find(cu >= 0.05, 1)) / fs;

% Data for the frequency response figures.
lo = max(0, D.fS1 - 2*D.transHz);  hi = min(fs/2, D.fS2 + 2*D.transHz);
sel = find(f >= lo & f <= hi);
sel = sel(1 : max(1, floor(numel(sel)/1500)) : end);
D.fPlot   = f(sel);
D.HdbPlot = Hdb(sel) - D.passMaxDb;
D.gdPlot  = gd(sel);
end


function D = localDesignFixed(family, order, f1, f2, fs, tier, cfg)
% A filter of a GIVEN order, for the order sweep. It is measured against
% the tier edges, but it does not have to meet the tier.
D = localEmptyDesign();
D.family = family;  D.designMode = 'fixed';  D.tierName = sprintf('order %d', order);
D.f1 = f1;  D.f2 = f2;  D.fs = fs;
D.transHz = tier.transHz;  D.Rp = tier.Rp;  D.Rs = tier.Rs;
D.fS1 = f1 - tier.transHz;  D.fS2 = f2 + tier.transHz;
nyq = fs / 2;
if D.fS1 <= 0 || D.fS2 >= nyq
    D.reason = 'transition does not fit below Nyquist';
    return;
end
devP = (10^(tier.Rp/20) - 1) / (10^(tier.Rp/20) + 1);
devS = 10^(-tier.Rs/20);
try
    switch family
        case 'FIR_Hamming'
            b = fir1(order, [f1 - tier.transHz/2, f2 + tier.transHz/2]/nyq, 'bandpass', hamming(order+1));
            D = localPackFIR(D, b, order);
        case 'FIR_Equiripple'
            dv = [devS devP devS];
            wt = max(dv) ./ dv;
            b  = firpm(order, [0 D.fS1 f1 f2 D.fS2 nyq]/nyq, [0 0 1 1 0 0], wt);
            D  = localPackFIR(D, b, order);
        otherwise
            n = order / 2;
            switch family
                case 'IIR_Butterworth', [z, p, k] = localZpk(1, n, [f1 f2]/nyq, tier);
                case 'IIR_Chebyshev1',  [z, p, k] = localZpk(2, n, [f1 f2]/nyq, tier);
                case 'IIR_Elliptic',    [z, p, k] = localZpk(3, n, [f1 f2]/nyq, tier);
            end
            [sos, g] = zp2sos(z, p, k);
            D.kind = 'iir';  D.sos = sos;  D.g = g;  D.protoOrder = n;  D.order = order;
            D.nSections = size(sos, 1);  D.mults = 5 * size(sos, 1) + 1;  D.multsFolded = D.mults;
    end
    D = localMeasureDesign(D, cfg);
    D = localFinishValidity(D, cfg);
catch ME
    D.valid = false;
    D.reason = ['design failed: ' ME.message];
end
end


function y = localZeroPhase(x, D)
% Forward then backward pass, the same idea as filtfilt in the main code.
% Long FIR filters use fftfilt, which gives the same result much faster.
% The guards on both sides of the analysis span absorb the start up.
switch D.kind
    case 'fir'
        b = D.b(:);
        if numel(b) > 48
            y = fftfilt(b, x);
            y = flipud(fftfilt(b, flipud(y)));
        else
            y = filter(b, 1, x);
            y = flipud(filter(b, 1, flipud(y)));
        end
    case 'iir'
        y = D.g * sosfilt(D.sos, x);
        y = flipud(D.g * sosfilt(D.sos, flipud(y)));
    otherwise
        y = x;
end
end


function y = localCausal(x, D)
switch D.kind
    case 'fir'
        if numel(D.b) > 48, y = fftfilt(D.b(:), x); else, y = filter(D.b, 1, x); end
    case 'iir'
        y = D.g * sosfilt(D.sos, x);
    otherwise
        y = x;
end
end


function pct = localPhaseDistortion(x, D)
% Waveform error caused by phase alone in a single causal pass (how the
% filter would run in real time). Reference: the same magnitude response
% with zero phase. The causal output is first shifted to its best alignment,
% so a pure delay is not counted. A linear phase FIR gives almost 0 %.
x = x(:);
N = numel(x);
switch D.kind
    case 'fir'
        H = fft(D.b(:), N);
    case 'iir'
        H = D.g * ones(N, 1);
        for s = 1:size(D.sos, 1)
            H = H .* fft(D.sos(s, 1:3).', N) ./ fft(D.sos(s, 4:6).', N);
        end
end
yRef = real(ifft(fft(x) .* abs(H)));
yC   = localCausal(x, D);
maxLag = ceil(abs(D.gdMeanSamples) + D.gdSpreadSamples) + round(0.005 * D.fs);
[r, lags] = xcorr(yC, yRef, maxLag);
[~, i] = max(r);
lag = lags(i);
if lag >= 0
    yA = [yC(lag+1:end); zeros(lag, 1)];
else
    yA = [zeros(-lag, 1); yC(1:end+lag)];
end
trim = maxLag + round(0.05 * D.fs);
idx  = (trim+1) : (N - trim);
pct  = 100 * norm(yA(idx) - yRef(idx)) / norm(yRef(idx));
end


function [M, RM] = localEvaluateDesigns(C, Dlist, cfg, label)
% Run every valid design over every record of the context.
nR = numel(C.recs);
nC = numel(Dlist);
M  = localNewMetricStore(nR, nC);
valid = cellfun(@(d) d.valid, Dlist);
nV = sum(valid);
done = 0;  nextReport = 0.25;  t0 = tic;
for c = find(valid)
    D = Dlist{c};
    for r = 1:nR
        R = C.recs(r);
        y = localZeroPhase(R.x, D);
        a = hilbert(y);
        M = localStoreMetric(M, r, c, localEvalSignal(y, abs(a), R, C.fs, cfg));
    end
    done = done + 1;
    if ~isempty(label) && done / nV >= nextReport
        fprintf('      %s %3.0f %% (%d of %d designs, %.0f s)\n', label, 100*done/nV, done, nV, toc(t0));
        nextReport = nextReport + 0.25;
    end
end
RM = localRecordMetrics(M, C.recs, cfg);
end


function DM = localDesignTerms(Dlist, phasePct, maxRate)
% Design metrics used in the score, one value per configuration.
n = numel(Dlist);
DM.smear = nan(1, n);  DM.cost = nan(1, n);  DM.phase = nan(1, n);  DM.phasePct = phasePct;
for c = 1:n
    D = Dlist{c};
    if ~D.valid, continue; end
    DM.smear(c) = D.width90Ms / (1000 / maxRate);   % fraction of the shortest fault period
    DM.cost(c)  = log10(D.mults);
    DM.phase(c) = log10(1 + D.gdSpreadSamples);
end
end


function iRef = localReferenceRecord(C)
% The record used for the phase distortion test: an inner race record if
% there is one (fastest fault rate, hardest case), else any faulty record.
tp = [C.recs.typeIdx];
iRef = find(tp == 2, 1);
if isempty(iRef), iRef = find(tp > 0, 1); end
end


function E = localStage4Context(C, SCR, cache, cfg)
% All families x tiers x candidate bands on one context.
cand = C.candBands;
E.keys = {};  E.Dlist = {};  E.famIdx = [];  E.tierIdx = [];  E.bandIdx = [];  E.bandSrc = {};
for b = 1:size(cand, 1)
    for t = 1:numel(cfg.tiers)
        for f = 1:numel(cfg.families)
            E.keys{end+1}   = localConfigKey(cfg.families{f}, cfg.tiers(t).name, cand(b,1), cand(b,2));
            E.Dlist{end+1}  = localGetDesign(cache, cfg.families{f}, cfg.tiers(t), cand(b,1), cand(b,2), C.fs, cfg);
            E.famIdx(end+1) = f;
            E.tierIdx(end+1) = t;
            E.bandIdx(end+1) = b;
            E.bandSrc{end+1} = C.candSources{b};
        end
    end
end
E.valid = cellfun(@(d) d.valid, E.Dlist);
nC = numel(E.keys);

iRef = localReferenceRecord(C);
phasePct = nan(1, nC);
for c = find(E.valid)
    phasePct(c) = localPhaseDistortion(C.recs(iRef).x, E.Dlist{c});
end
E.DM = localDesignTerms(E.Dlist, phasePct, C.maxRate);

[E.M, E.RM] = localEvaluateDesigns(C, E.Dlist, cfg, ['    ' C.name]);
nR = numel(C.recs);
E.A   = localAggregateRM(E.RM, true(nR, 1));
E.rng = localRanges(E.A, E.DM);
wn = {'balanced', 'diagnostic', 'implementation'};
for i = 1:numel(wn)
    E.score.(wn{i}) = localComposite(E.A, E.DM, cfg.weights.(wn{i}), E.rng);
    E.rank.(wn{i})  = localRankVector(E.score.(wn{i}));
end
E.win = localArgmax(E.score.balanced);
E.rawA = localAggregateRM(SCR.rawRM, true(nR, 1));
E.rawRM = SCR.rawRM;
E.cand = cand;
end


function rk = localRankVector(sc)
% 1 = best. Invalid configurations get NaN.
rk = nan(size(sc));
ok = find(isfinite(sc));
[~, o] = sort(sc(ok), 'descend');
rk(ok(o)) = 1:numel(ok);
end


function s = localConfigText(E, c, cfg)
D = E.Dlist{c};
s = sprintf('%s, %s tier, %s, order %d', strrep(cfg.families{E.famIdx(c)}, '_', ' '), ...
            D.tierName, localBandText([D.f1 D.f2]), D.order);
end


% ======================= STAGE 5 : ORDER SWEEP ==========================

function SW = localOrderSweep(C, E, cfg)
% Fixed orders of each family at the context winner's passband.
Dw  = E.Dlist{E.win};
SW.band = [Dw.f1 Dw.f2];
tier = cfg.tiers(cfg.sweepTier);
SW.families = cfg.sweepFamilies;
Dlist = {};  fam = [];  ord = [];
for f = 1:numel(cfg.sweepFamilies)
    if strncmp(cfg.sweepFamilies{f}, 'FIR', 3)
        orders = 2 * round(cfg.sweepFirOrders12k * (C.fs / 12000) / 2);
    else
        orders = 2 * cfg.sweepIirProtoOrders;
    end
    for o = orders
        Dlist{end+1} = localDesignFixed(cfg.sweepFamilies{f}, o, SW.band(1), SW.band(2), C.fs, tier, cfg); %#ok<AGROW>
        fam(end+1) = f; %#ok<AGROW>
        ord(end+1) = o; %#ok<AGROW>
    end
end
valid = cellfun(@(d) d.valid, Dlist);
iRef = localReferenceRecord(C);
phasePct = nan(1, numel(Dlist));
for c = find(valid), phasePct(c) = localPhaseDistortion(C.recs(iRef).x, Dlist{c}); end
DM = localDesignTerms(Dlist, phasePct, C.maxRate);
[~, RM] = localEvaluateDesigns(C, Dlist, cfg, '');
A  = localAggregateRM(RM, true(numel(C.recs), 1));
sc = localComposite(A, DM, cfg.weights.balanced, E.rng);

SW.rows = cell(numel(Dlist), 1);
SW.fam = fam;  SW.ord = ord;  SW.score = sc;  SW.A = A;  SW.DM = DM;  SW.Dlist = Dlist;
SW.kneeText = cell(1, numel(cfg.sweepFamilies));
SW.knee = nan(1, numel(cfg.sweepFamilies));
meets = cellfun(@(d) d.valid && d.meets, Dlist);
for c = 1:numel(Dlist)
    D = Dlist{c};
    SW.rows{c} = {C.name, cfg.sweepFamilies{fam(c)}, ord(c), SW.band(1), SW.band(2), ...
                  D.valid, D.reason, D.ripple, D.atten, D.meets, D.maxPole, D.gdSpreadMs, ...
                  D.mults, phasePct(c), DM.smear(c), A.acc(c), A.fpi(c), A.sep(c), sc(c)};
end
for f = 1:numel(cfg.sweepFamilies)
    ii = find(fam == f & isfinite(sc));
    if isempty(ii), SW.kneeText{f} = 'no valid design'; continue; end
    best = max(sc(ii));
    k = ii(find(sc(ii) >= best - cfg.equivMarginScore, 1));
    SW.knee(f) = ord(k);
    km = find(fam == f & meets, 1);
    if isempty(km)
        mtxt = sprintf('no tested order meets the %s spec', tier.name);
    else
        mtxt = sprintf('lowest order meeting the %s spec: %d (score %.3f)', tier.name, ord(km), sc(km));
    end
    SW.kneeText{f} = sprintf('order %d (score %.3f of best %.3f, attenuation %.1f dB); %s', ...
                             ord(k), sc(k), best, Dlist{k}.atten, mtxt);
end
end


% ======================= STAGE 6 : STRATEGIES ===========================

function U = localUniversalKeys(EV, mainK)
% Configurations (family, tier, band in Hz) that exist and are valid in
% every main context. Only these can be one universal filter.
keys = EV{mainK(1)}.keys(EV{mainK(1)}.valid);
for k = mainK(2:end)
    keys = intersect(keys, EV{k}.keys(EV{k}.valid));
end
U.keys = keys;
U.idx  = zeros(numel(mainK), numel(keys));
for i = 1:numel(mainK)
    for u = 1:numel(keys)
        U.idx(i, u) = find(strcmp(EV{mainK(i)}.keys, keys{u}), 1);
    end
end
% Best universal configuration on ALL recordings (for the report).
U.full = [];
if ~isempty(keys)
    su = zeros(1, numel(keys));
    for i = 1:numel(mainK)
        su = su + EV{mainK(i)}.score.balanced(U.idx(i, :)) / numel(mainK);
    end
    U.fullScore = su;
    U.full = localArgmax(su);
end
end


function P = localEmptyPool()
P = struct('corr', [], 'fpi', [], 'sep', [], 'lk', [], 'edb', [], 'fa', [], ...
           'smear', [], 'cost', [], 'phase', []);
end


function P = localPoolAdd(P, E, rows, c, faultOnly)
% Add the held out measurements of configuration c on the given rows.
for r = rows(:)'
    if ~isnan(E.RM.CORR(r, c))
        P.corr(end+1)  = E.RM.CORR(r, c);
        P.fpi(end+1)   = E.RM.FPI(r, c);
        P.sep(end+1)   = E.RM.SEP(r, c);
        P.lk(end+1)    = E.RM.LKURT(r, c);
        P.edb(end+1)   = E.RM.EDB(r, c);
        P.smear(end+1) = E.DM.smear(c);
        P.cost(end+1)  = E.DM.cost(c);
        P.phase(end+1) = E.DM.phase(c);
    elseif ~faultOnly && ~isnan(E.RM.FA(r, c))
        P.fa(end+1) = E.RM.FA(r, c);
    end
end
end


function [sc, A] = localPoolScore(P, E, cfg)
A.acc = localMeanOrNan(P.corr);  A.fa = localMeanOrNan(P.fa);
A.fpi = localMeanOrNan(P.fpi);   A.sep = localMeanOrNan(P.sep);
A.lkurt = localMeanOrNan(P.lk);  A.edb = localMeanOrNan(P.edb);
DM.smear = localMeanOrNan(P.smear);  DM.cost = localMeanOrNan(P.cost);
DM.phase = localMeanOrNan(P.phase);
sc = localComposite(A, DM, cfg.weights.balanced, E.rng);
end


function m = localMeanOrNan(v)
if isempty(v), m = NaN; else, m = mean(v); end
end


function CV = localStrategyCV(CTX, EV, mainK, U, cfg)
% Leave one motor load out: the filter is chosen on the other loads and
% scored on the held out load. The score of a strategy is therefore what it
% achieves on recordings it has not seen.
w = cfg.weights.balanced;
nM = numel(mainK);
allLoads = [];
for k = mainK, allLoads = [allLoads, [CTX(k).recs.loadHp]]; end %#ok<AGROW>
allLoads = unique(allLoads);
if numel(allLoads) >= 2
    folds = allLoads;
    CV.mode = 'leave one motor load out';
else
    folds = NaN;
    CV.mode = 'IN SAMPLE (only one load selected, results are optimistic)';
end
names = {'A universal', 'B per fs+end', 'C per fault+size'};
P = cell(3, nM);
for s = 1:3, for i = 1:nM, P{s, i} = localEmptyPool(); end, end
CV.choices = cell(0, 5);

for L = folds
    TRm = cell(1, nM);  TEm = cell(1, nM);  SC = cell(1, nM);
    for i = 1:nM
        k  = mainK(i);
        ld = [CTX(k).recs.loadHp]';
        if isnan(L), TRm{i} = true(size(ld)); TEm{i} = TRm{i};
        else,        TRm{i} = ld ~= L;        TEm{i} = ld == L; end
        A = localAggregateRM(EV{k}.RM, TRm{i});
        SC{i} = localComposite(A, EV{k}.DM, w, EV{k}.rng);
    end
    foldName = localNumOrNa(L, '%g hp');

    % Strategy A: one configuration for every context.
    if ~isempty(U.keys)
        su = zeros(1, numel(U.keys));
        for i = 1:nM, su = su + SC{i}(U.idx(i, :)) / nM; end
        u = localArgmax(su);
        if ~isempty(u)
            for i = 1:nM
                k = mainK(i);
                P{1, i} = localPoolAdd(P{1, i}, EV{k}, find(TEm{i}), U.idx(i, u), false);
            end
            CV.choices(end+1, :) = {foldName, names{1}, 'all', '', ...
                                    localConfigText(EV{mainK(1)}, U.idx(1, u), cfg)};
        end
    end

    % Strategy B: one configuration per context.
    cB = cell(1, nM);
    for i = 1:nM
        k = mainK(i);
        cB{i} = localArgmax(SC{i});
        if isempty(cB{i}), continue; end
        P{2, i} = localPoolAdd(P{2, i}, EV{k}, find(TEm{i}), cB{i}, false);
        CV.choices(end+1, :) = {foldName, names{2}, CTX(k).name, '', localConfigText(EV{k}, cB{i}, cfg)};
    end

    % Strategy C: one configuration per fault type and size, inside each
    % context. It needs the fault type before filtering, so a healthy
    % record raises a false alarm if ANY of the group filters fires.
    for i = 1:nM
        k = mainK(i);
        R = CTX(k).recs;
        isN = [R.isNormal]';  tp = [R.typeIdx]';  dm = [R.diameter]';
        used = [];
        for t = 1:3
            for d = unique(dm(tp == t))'
                inG  = tp == t & abs(dm - d) < 1e-9;
                rows = find(TEm{i} & inG);
                if isempty(rows), continue; end
                if any(TRm{i} & inG)
                    A  = localAggregateRM(EV{k}.RM, TRm{i} & (isN | inG));
                    cg = localArgmax(localComposite(A, EV{k}.DM, w, EV{k}.rng));
                else
                    cg = cB{i};
                end
                if isempty(cg), continue; end
                used(end+1) = cg; %#ok<AGROW>
                P{3, i} = localPoolAdd(P{3, i}, EV{k}, rows, cg, true);
                CV.choices(end+1, :) = {foldName, names{3}, CTX(k).name, ...
                                        sprintf('%s %.3f', cfg.typeShort{t}, d), localConfigText(EV{k}, cg, cfg)};
            end
        end
        for r = find(TEm{i} & isN)'
            if isempty(used), continue; end
            v = EV{k}.RM.FA(r, used);
            P{3, i}.fa(end+1) = double(any(v(~isnan(v)) == 1));
        end
    end
end

CV.header = {'Strategy','Context','HeldOutFaultRecords','HeldOutHealthyRecords','Accuracy', ...
             'FalseAlarmRate','LineContrast_dB','Separation','Score'};
CV.rows = cell(0, 9);
CV.overall = nan(3, 4);   % score, acc, fpi, fa (mean over contexts)
for s = 1:3
    v = nan(nM, 4);
    for i = 1:nM
        k = mainK(i);
        [sc, A] = localPoolScore(P{s, i}, EV{k}, cfg);
        CV.rows(end+1, :) = {names{s}, CTX(k).label, numel(P{s, i}.corr), numel(P{s, i}.fa), ...
                             A.acc, A.fa, A.fpi, A.sep, sc};
        v(i, :) = [sc, A.acc, A.fpi, A.fa];
    end
    CV.overall(s, :) = localColMean(v);
    CV.rows(end+1, :) = {names{s}, 'MEAN OF CONTEXTS', NaN, NaN, CV.overall(s,2), ...
                         CV.overall(s,4), CV.overall(s,3), NaN, CV.overall(s,1)};
end
CV.names = names;

% Simplest strategy that is not clearly beaten.
m = cfg.equivMarginScore;
o = CV.overall;
if isnan(o(1,1))
    pickAB = 2;  why = 'no universal configuration exists, so B is the only shared option';
elseif o(2,1) - o(1,1) > m && o(2,2) >= o(1,2) - 1e-9
    pickAB = 2;  why = sprintf('B beats A by %.3f in held out score', o(2,1) - o(1,1));
else
    pickAB = 1;  why = sprintf('B is not better than A by more than %.2f (difference %.3f)', m, o(2,1) - o(1,1));
end
cTxt = '';
if o(3,1) - o(pickAB,1) > m && o(3,2) >= o(pickAB,2) - 1e-9
    cTxt = sprintf([' Strategy C is better by %.3f, but it needs the fault type before ' ...
                    'filtering, so it only works as a bank of filters run in parallel.'], ...
                    o(3,1) - o(pickAB,1));
else
    cTxt = sprintf(' Strategy C gives no clear gain (difference %.3f), so its extra filters are not justified.', ...
                   o(3,1) - o(pickAB,1));
end
CV.pick = pickAB;
CV.verdict = sprintf('use strategy %s: %s.%s', names{pickAB}, why, cTxt);
end


% ======================= STAGE 7 : FACTORS ==============================

function TR = localTransferMatrix(CTX, EV, cache, cfg)
% The winner of context i, redesigned for the rate of context j and scored
% on context j. A band above the Nyquist limit of j cannot be realised.
n = numel(CTX);
TR.score = nan(n);  TR.acc = nan(n);  TR.fpi = nan(n);  TR.note = cell(n);
for i = 1:n
    Dw = EV{i}.Dlist{EV{i}.win};
    fam = EV{i}.famIdx(EV{i}.win);
    tierIdx = EV{i}.tierIdx(EV{i}.win);
    key = EV{i}.keys{EV{i}.win};
    for j = 1:n
        c = find(strcmp(EV{j}.keys, key), 1);
        if ~isempty(c) && EV{j}.valid(c)
            TR.score(i, j) = EV{j}.score.balanced(c);
            TR.acc(i, j) = EV{j}.A.acc(c);
            TR.fpi(i, j) = EV{j}.A.fpi(c);
            TR.note{i, j} = 'measured in stage 4';
            continue;
        end
        D = localGetDesign(cache, cfg.families{fam}, cfg.tiers(tierIdx), Dw.f1, Dw.f2, CTX(j).fs, cfg);
        if ~D.valid
            TR.note{i, j} = ['not realisable: ' D.reason];
            continue;
        end
        iRef = localReferenceRecord(CTX(j));
        DM = localDesignTerms({D}, localPhaseDistortion(CTX(j).recs(iRef).x, D), CTX(j).maxRate);
        [~, RM] = localEvaluateDesigns(CTX(j), {D}, cfg, '');
        A = localAggregateRM(RM, true(numel(CTX(j).recs), 1));
        TR.score(i, j) = localComposite(A, DM, cfg.weights.balanced, EV{j}.rng);
        TR.acc(i, j) = A.acc;
        TR.fpi(i, j) = A.fpi;
        TR.note{i, j} = 'redesigned and measured';
    end
end
TR.regret = repmat(diag(TR.score)', n, 1) - TR.score;
end


function FR = localFactorRegret(C, E, cfg)
% For each fault type, size and load on its own: the best configuration,
% and how much score is lost by using the context winner instead.
lv = localFactorLevels(C.recs);
FR.rows = cell(0, 20);
w = cfg.weights.balanced;
for f = 1:numel(lv)
    A  = localAggregateRM(E.RM, lv(f).mask);
    sc = localComposite(A, E.DM, w, E.rng);
    c  = localArgmax(sc);
    if isempty(c), continue; end
    cw = E.win;
    Ar = localAggregateRM(E.rawRM, lv(f).mask);
    Db = E.Dlist{c};
    FR.rows(end+1, :) = {C.name, lv(f).factor, lv(f).level, lv(f).nFault, ...
        Ar.acc, Ar.fpi, ...
        A.acc(cw), A.fpi(cw), A.sep(cw), sc(cw), ...
        strrep(cfg.families{E.famIdx(c)}, '_', ' '), Db.tierName, Db.f1, Db.f2, Db.order, ...
        A.acc(c), A.fpi(c), sc(c), sc(c) - sc(cw), ...
        double(sc(c) - sc(cw) > cfg.equivMarginScore || A.acc(c) - A.acc(cw) > cfg.equivMarginAcc)};
end
FR.header = {'Context','Factor','Level','FaultRecords','Raw_Accuracy','Raw_LineContrast_dB', ...
             'Winner_Accuracy','Winner_LineContrast_dB','Winner_Separation','Winner_Score', ...
             'OwnBest_Family','OwnBest_Tier','OwnBest_f1_Hz','OwnBest_f2_Hz','OwnBest_Order', ...
             'OwnBest_Accuracy','OwnBest_LineContrast_dB','OwnBest_Score','Regret','MaterialDifference'};
end


% ======================= TABLES ========================================

function localWriteCsv(file, header, rows)
% Plain CSV writer (text in quotes, numbers with 6 significant digits).
fid = fopen(file, 'w');
if fid < 0
    warning('opt:CsvOpen', 'Could not write %s', file);
    return;
end
fprintf(fid, '%s\n', strjoin(header, ','));
for i = 1:size(rows, 1)
    parts = cell(1, size(rows, 2));
    for j = 1:size(rows, 2)
        v = rows{i, j};
        if ischar(v)
            parts{j} = ['"' strrep(v, '"', '''') '"'];
        elseif isempty(v)
            parts{j} = '';
        elseif islogical(v)
            parts{j} = sprintf('%d', v);
        elseif isnumeric(v) && isscalar(v) && isfinite(v)
            parts{j} = sprintf('%.6g', v);
        else
            parts{j} = '';
        end
    end
    fprintf(fid, '%s\n', strjoin(parts, ','));
end
fclose(fid);
end


function localWriteGainTables(CTX, SPEC, cfg)
rows = {};
for k = 1:numel(CTX)
    SP = SPEC{k};
    for b = 1:numel(SP.edges) - 1
        rows(end+1, :) = {CTX(k).name, SP.edges(b), SP.edges(b+1), SP.typeGain(1,b), ...
                          SP.typeGain(2,b), SP.typeGain(3,b), SP.worstGain(b)}; %#ok<AGROW>
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'spectral_band_gain.csv'), ...
    {'Context','BandStart_Hz','BandEnd_Hz','OR_gain_dB','IR_gain_dB','B_gain_dB', ...
     'Worst_gain_dB_0p007in_0hp'}, rows);
end


function localWriteScreening(CTX, SCR, G, cfg) %#ok<INUSD>
rows = {};
fr = {};
for k = 1:numel(CTX)
    S = SCR{k};
    for b = 1:size(S.bands, 1)
        rows(end+1, :) = {CTX(k).name, S.bands(b,1), S.bands(b,2), diff(S.bands(b,:)), ...
                          mean(S.bands(b,:)), S.scoreAll(b), S.A.acc(b), S.A.fa(b), S.A.fpi(b), ...
                          S.A.sep(b), 10.^S.A.lkurt(b), S.scoreType(1,b), S.scoreType(2,b), ...
                          S.scoreType(3,b)}; %#ok<AGROW>
    end
    for i = 1:size(S.factorRows, 1)
        fr(end+1, :) = [{CTX(k).name}, S.factorRows(i, :)]; %#ok<AGROW>
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'cutoff_sweep_screening.csv'), ...
    {'Context','f1_Hz','f2_Hz','Width_Hz','Centre_Hz','Score','Accuracy','FalseAlarm', ...
     'LineContrast_dB','Separation','MeanKurtosis','Score_OR','Score_IR','Score_B'}, rows);
localWriteCsv(fullfile(cfg.tableFolder, 'cutoff_best_band_by_factor.csv'), ...
    {'Context','Factor','Level','f1_Hz','f2_Hz','Score','Accuracy','LineContrast_dB','FaultRecords'}, fr);
end


function localWriteDesigns(CTX, EV, cfg)
rows = {};
for k = 1:numel(CTX)
    E = EV{k};
    for c = 1:numel(E.keys)
        D = E.Dlist{c};
        rows(end+1, :) = {CTX(k).name, strrep(cfg.families{E.famIdx(c)}, '_', ' '), D.tierName, ...
            D.f1, D.f2, D.fS1, D.fS2, D.Rp, D.Rs, D.valid, D.reason, D.order, D.estOrder, ...
            D.nTaps, D.nSections, D.ripple, D.atten, D.meets, D.stable, D.maxPole, ...
            D.gdMeanMs, D.gdSpreadMs, D.mults, D.multsFolded, 2*D.mults, D.width90Ms, ...
            E.DM.smear(c), E.DM.phasePct(c), D.settleMs, E.bandSrc{c}}; %#ok<AGROW>
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'filter_designs_all.csv'), ...
    {'Context','Family','Tier','fPass1_Hz','fPass2_Hz','fStop1_Hz','fStop2_Hz','Rp_dB','Rs_dB', ...
     'Valid','WhyInvalid','Order','EstimatedOrder','Taps','Sections','MeasuredRipple_dB', ...
     'MeasuredAttenuation_dB','MeetsSpec','Stable','MaxPoleRadius','GroupDelay_ms', ...
     'GroupDelaySpread_ms','MultipliesPerSample','MultipliesFolded','MultipliesZeroPhase', ...
     'ImpactWidth90_ms','SmearRatio','CausalPhaseError_pct','Settle_ms','BandSource'}, rows);
end


function localWriteRanking(CTX, EV, cfg)
rows = {};
for k = 1:numel(CTX)
    E = EV{k};
    [~, o] = sort(E.score.balanced, 'descend');
    o = o(isfinite(E.score.balanced(o)));
    for i = 1:numel(o)
        c = o(i);
        D = E.Dlist{c};
        rows(end+1, :) = {CTX(k).name, i, E.rank.diagnostic(c), E.rank.implementation(c), ...
            strrep(cfg.families{E.famIdx(c)}, '_', ' '), D.tierName, D.f1, D.f2, D.order, ...
            D.mults, D.ripple, D.atten, D.maxPole, D.gdSpreadMs, E.DM.phasePct(c), E.DM.smear(c), ...
            E.A.acc(c), E.A.fa(c), E.A.fpi(c), E.A.sep(c), 10.^E.A.lkurt(c), E.A.edb(c), ...
            E.score.balanced(c), E.score.diagnostic(c), E.score.implementation(c), E.bandSrc{c}}; %#ok<AGROW>
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'filter_ranking.csv'), ...
    {'Context','Rank_Balanced','Rank_Diagnostic','Rank_Implementation','Family','Tier', ...
     'f1_Hz','f2_Hz','Order','Multiplies','Ripple_dB','Attenuation_dB','MaxPoleRadius', ...
     'GroupDelaySpread_ms','CausalPhaseError_pct','SmearRatio','Accuracy','FalseAlarm', ...
     'LineContrast_dB','Separation','MeanKurtosis','BandEnergyContrast_dB','Score_Balanced', ...
     'Score_Diagnostic','Score_Implementation','BandSource'}, rows);
end


function localWriteCutoffComparison(CTX, EV, SCR, G, cfg) %#ok<INUSD>
rows = {};
for k = 1:numel(CTX)
    E = EV{k};
    for b = 1:size(E.cand, 1)
        ii = find(E.bandIdx == b & isfinite(E.score.balanced));
        bs = find(SCR{k}.bands(:,1) == E.cand(b,1) & SCR{k}.bands(:,2) == E.cand(b,2), 1);
        if isempty(bs), scr = NaN; else, scr = SCR{k}.scoreAll(bs); end
        if isempty(ii)
            rows(end+1, :) = {CTX(k).name, E.cand(b,1), E.cand(b,2), CTX(k).candSources{b}, scr, ...
                              NaN, '', '', NaN, NaN, NaN, NaN}; %#ok<AGROW>
            continue;
        end
        [~, j] = max(E.score.balanced(ii));
        c = ii(j);
        rows(end+1, :) = {CTX(k).name, E.cand(b,1), E.cand(b,2), CTX(k).candSources{b}, scr, ...
                          E.score.balanced(c), strrep(cfg.families{E.famIdx(c)}, '_', ' '), ...
                          E.Dlist{c}.tierName, E.Dlist{c}.order, E.A.acc(c), E.A.fpi(c), E.A.sep(c)}; %#ok<AGROW>
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'cutoff_comparison_real_filters.csv'), ...
    {'Context','f1_Hz','f2_Hz','WhyCandidate','ScreeningScore','BestRealFilterScore', ...
     'BestFamily','BestTier','Order','Accuracy','LineContrast_dB','Separation'}, rows);
end


function localWriteOrderTables(CTX, EV, SW, mainK, cfg)
% Order needed per family and tier at the winner band, and the fixed
% order sweep.
rows = {};
for k = 1:numel(CTX)
    E = EV{k};
    bw = E.bandIdx(E.win);
    for f = 1:numel(cfg.families)
        for t = 1:numel(cfg.tiers)
            c = find(E.bandIdx == bw & E.famIdx == f & E.tierIdx == t, 1);
            D = E.Dlist{c};
            rows(end+1, :) = {CTX(k).name, strrep(cfg.families{f}, '_', ' '), cfg.tiers(t).name, ...
                              D.f1, D.f2, D.valid, D.reason, D.order, D.mults, D.ripple, D.atten, ...
                              D.gdSpreadMs, E.A.acc(c), E.A.fpi(c), E.score.balanced(c)}; %#ok<AGROW>
        end
    end
end
localWriteCsv(fullfile(cfg.tableFolder, 'order_by_tier_at_best_band.csv'), ...
    {'Context','Family','Tier','f1_Hz','f2_Hz','Valid','WhyInvalid','Order','Multiplies', ...
     'Ripple_dB','Attenuation_dB','GroupDelaySpread_ms','Accuracy','LineContrast_dB','Score'}, rows);
rows = {};
for k = mainK
    for i = 1:numel(SW{k}.rows), rows(end+1, :) = SW{k}.rows{i}; end %#ok<AGROW>
end
localWriteCsv(fullfile(cfg.tableFolder, 'order_sweep_fixed_orders.csv'), ...
    {'Context','Family','Order','f1_Hz','f2_Hz','Valid','WhyInvalid','Ripple_dB', ...
     'Attenuation_dB_at_Medium_edges','MeetsMediumSpec','MaxPoleRadius','GroupDelaySpread_ms', ...
     'Multiplies','CausalPhaseError_pct','SmearRatio','Accuracy','LineContrast_dB','Separation','Score'}, rows);
end


function localWriteFactorTables(CTX, EV, FR, TR, cfg)
allRows = {};
for k = 1:numel(CTX), allRows = [allRows; FR{k}.rows]; end %#ok<AGROW>
hdr = FR{1}.header;
localWriteCsv(fullfile(cfg.tableFolder, 'factor_regret_all.csv'), hdr, allRows);
fac = {'FaultType', 'Diameter', 'Load'};
fil = {'fault_type_comparison.csv', 'fault_diameter_comparison.csv', 'motor_load_comparison.csv'};
for i = 1:3
    if isempty(allRows), sub = allRows; else, sub = allRows(strcmp(allRows(:, 2), fac{i}), :); end
    localWriteCsv(fullfile(cfg.tableFolder, fil{i}), hdr, sub);
end
% Transfer matrix, and the two pair comparisons the report needs.
rows = {};
for i = 1:numel(CTX)
    for j = 1:numel(CTX)
        Dw = EV{i}.Dlist{EV{i}.win};
        rows(end+1, :) = {CTX(i).name, CTX(j).name, strrep(cfg.families{EV{i}.famIdx(EV{i}.win)}, '_', ' '), ...
                          Dw.tierName, Dw.f1, Dw.f2, TR.score(i,j), TR.score(j,j), TR.regret(i,j), ...
                          TR.acc(i,j), TR.fpi(i,j), TR.note{i,j}}; %#ok<AGROW>
    end
end
hdr2 = {'WinnerOf','UsedOn','Family','Tier','f1_Hz','f2_Hz','Score','OwnWinnerScore','Regret', ...
        'Accuracy','LineContrast_dB','Note'};
localWriteCsv(fullfile(cfg.tableFolder, 'transfer_between_contexts.csv'), hdr2, rows);
names = {CTX.name};
pick = @(names2) rows(ismember(rows(:,1), names2) & ismember(rows(:,2), names2), :);
localWriteCsv(fullfile(cfg.tableFolder, 'sampling_frequency_comparison.csv'), hdr2, ...
              pick(intersect(names, {'12k_DE', '48k_DE', '48k_DE_at12k'})));
localWriteCsv(fullfile(cfg.tableFolder, 'bearing_location_comparison.csv'), hdr2, ...
              pick(intersect(names, {'12k_DE', '12k_FE'})));
end


function localWriteSummary(CTX, EV, SCR, U, CV, cfg) %#ok<INUSD>
rows = {};
for k = 1:numel(CTX)
    E = EV{k};
    c = E.win;
    D = E.Dlist{c};
    im = find(~cellfun(@isempty, strfind(E.bandSrc, 'main code rule')));
    mainBest = NaN;
    if ~isempty(im), mainBest = max(E.score.balanced(im)); end
    sameDiag = isequal(localArgmax(E.score.diagnostic), c);
    sameImpl = isequal(localArgmax(E.score.implementation), c);
    rows(end+1, :) = {CTX(k).label, numel(CTX(k).recs), strrep(cfg.families{E.famIdx(c)}, '_', ' '), ...
        D.tierName, D.f1, D.f2, D.order, D.mults, D.atten, D.gdSpreadMs, E.A.acc(c), E.A.fa(c), ...
        E.A.fpi(c), E.A.sep(c), 10.^E.A.lkurt(c), E.score.balanced(c), E.rawA.acc, E.rawA.fpi, ...
        mainBest, sameDiag, sameImpl}; %#ok<AGROW>
end
localWriteCsv(fullfile(cfg.tableFolder, 'filter_optimization_summary.csv'), ...
    {'Context','Records','WinnerFamily','WinnerTier','f1_Hz','f2_Hz','Order','Multiplies', ...
     'Attenuation_dB','GroupDelaySpread_ms','Accuracy','FalseAlarm','LineContrast_dB', ...
     'Separation','MeanKurtosis','Score','Unfiltered_Accuracy','Unfiltered_LineContrast_dB', ...
     'BestScore_MainCodeRuleBand','SameWinner_DiagnosticWeights','SameWinner_ImplementationWeights'}, rows);
end


% ======================= PRINTING ======================================

function localPrintTop(E, C, cfg, n)
[~, o] = sort(E.score.balanced, 'descend');
o = o(isfinite(E.score.balanced(o)));
fprintf('    %-4s %-16s %-7s %-12s %6s %7s %6s %7s %6s %7s\n', 'Rank', 'Family', 'Tier', ...
        'Band Hz', 'Order', 'Mults', 'Acc', 'Line dB', 'Sep', 'Score');
for i = 1:min(n, numel(o))
    c = o(i);
    D = E.Dlist{c};
    fprintf('    %-4d %-16s %-7s %-12s %6d %7d %6.2f %7.2f %6.2f %7.3f\n', i, ...
            strrep(cfg.families{E.famIdx(c)}, '_', ' '), D.tierName, ...
            sprintf('%d-%d', D.f1, D.f2), D.order, D.mults, E.A.acc(c), E.A.fpi(c), ...
            E.A.sep(c), E.score.balanced(c));
end
fprintf('    Unfiltered signal: accuracy %.2f, line contrast %.2f dB (%s)\n', ...
        E.rawA.acc, E.rawA.fpi, C.name);
end


function localPrintFactorSummary(CTX, FR, cfg)
fprintf('  Own best configuration per level vs the context winner (in sample)\n');
fprintf('  %-14s %-10s %-8s %5s %-16s %-12s %7s %8s\n', 'Context', 'Factor', 'Level', 'n', ...
        'Own best family', 'Own band', 'Regret', 'Material');
for k = 1:numel(CTX)
    for i = 1:size(FR{k}.rows, 1)
        r = FR{k}.rows(i, :);
        fprintf('  %-14s %-10s %-8s %5d %-16s %-12s %7.3f %8s\n', r{1}, r{2}, r{3}, r{4}, r{11}, ...
                sprintf('%d-%d', r{13}, r{14}), r{19}, localYesNo(r{20} == 1));
    end
end
fprintf('  Material = regret above %.2f or accuracy gain above %.2f. These numbers are\n', ...
        cfg.equivMarginScore, cfg.equivMarginAcc);
fprintf('  in sample (chosen and scored on the same records), so they lean optimistic.\n');
end


% ======================= REPORT ========================================

function L = localBuildReport(CTX, EV, SW, CV, TR, FR, U, G, mainK, cfg)
% Written answers. Every sentence is built from the measured numbers.
L = {};
m = cfg.equivMarginScore;
fam = cellfun(@(s) strrep(s, '_', ' '), cfg.families, 'UniformOutput', false);
L{end+1} = '======================================================================';
L{end+1} = 'FILTER OPTIMIZATION: FINAL DECISION REPORT';
L{end+1} = '======================================================================';
L{end+1} = sprintf('Generated %s. Quick mode: %s. Validation: %s.', ...
                   datestr(now, 'dd-mmm-yyyy HH:MM'), localYesNo(cfg.quickMode), CV.mode);
L{end+1} = 'OBSERVATION = measured on these recordings. GENERAL = textbook background.';
L{end+1} = 'Scores run 0 to 1 and are scaled WITHIN each context, so compare scores';
L{end+1} = 'inside one context. Accuracy and line contrast (dB) can be compared across.';
L{end+1} = '';
for k = 1:numel(CTX)
    tp = [CTX(k).recs.typeIdx];
    L{end+1} = sprintf('  %-44s %2d healthy, %2d OR, %2d IR, %2d B recordings', CTX(k).label, ...
                       sum(tp == 0), sum(tp == 1), sum(tp == 2), sum(tp == 3)); %#ok<AGROW>
end

% ---- Q1 ----
L{end+1} = '';
L{end+1} = '1. WHICH FILTER TYPE PERFORMED BEST OVERALL?';
bf = nan(numel(CTX), numel(cfg.families));
for k = 1:numel(CTX)
    for f = 1:numel(cfg.families)
        v = EV{k}.score.balanced(EV{k}.famIdx == f);
        if any(isfinite(v)), bf(k, f) = max(v); end
    end
end
meanBf = localColMean(bf(mainK, :));
[~, o] = sort(meanBf, 'descend');
o = o(isfinite(meanBf(o)));
L{end+1} = '   Best score reached by each family (best band and tier), per context:';
hdr = sprintf('   %-17s', 'Family');
for k = 1:numel(CTX), hdr = [hdr sprintf('%14s', CTX(k).name)]; end %#ok<AGROW>
L{end+1} = [hdr sprintf('%12s', 'Mean(main)')];
for f = o
    s = sprintf('   %-17s', fam{f});
    for k = 1:numel(CTX), s = [s sprintf('%14s', localNumOrNa(bf(k, f), '%.3f'))]; end %#ok<AGROW>
    L{end+1} = [s sprintf('%12.3f', meanBf(f))]; %#ok<AGROW>
end
if numel(o) >= 2
    tied = fam(o(meanBf(o) >= meanBf(o(1)) - m));
    if numel(tied) > 1
        L{end+1} = sprintf(['   OBSERVATION: %s had the highest mean, but %s %s within %.2f of it, so ' ...
                            'these families are practically equal here. Choose among them on cost and ' ...
                            'phase (see filter_ranking.csv).'], fam{o(1)}, strjoin(tied(2:end), ', '), ...
                            localIsAre(numel(tied) - 1), m);
    else
        L{end+1} = sprintf('   OBSERVATION: %s is best, %.3f ahead of %s.', fam{o(1)}, ...
                           meanBf(o(1)) - meanBf(o(2)), fam{o(2)});
    end
end
for k = 1:numel(CTX)
    c = EV{k}.win;
    L{end+1} = sprintf('   %-44s winner: %s', CTX(k).label, localConfigText(EV{k}, c, cfg)); %#ok<AGROW>
end
L{end+1} = ['   GENERAL: FIR filters have exactly linear phase and cannot go unstable. IIR filters ' ...
            'reach the same magnitude spec with far fewer multiplies but bend the phase; ' ...
            'forward-backward filtering (as used here and in the main code) removes that ' ...
            'phase effect offline, but not in a real time, one pass system.'];

% ---- Q2 ----
L{end+1} = '';
L{end+1} = '2. WHICH CUTOFF FREQUENCY RANGE PRODUCED THE BEST RESULTS?';
for k = 1:numel(CTX)
    E = EV{k};
    D = E.Dlist{E.win};
    im = find(~cellfun(@isempty, strfind(E.bandSrc, 'main code rule')));
    if isempty(im)
        mtxt = 'main code rule gave no band';
    else
        mtxt = sprintf('best filter on the main code rule band %s scored %.3f', ...
                       localBandText(E.cand(E.bandIdx(im(1)), :)), max(E.score.balanced(im)));
    end
    L{end+1} = sprintf('   %-44s best band %s (score %.3f); %s', CTX(k).label, ...
                       localBandText([D.f1 D.f2]), E.score.balanced(E.win), mtxt); %#ok<AGROW>
end
if ~isempty(U.full)
    D = EV{mainK(1)}.Dlist{U.idx(1, U.full)};
    L{end+1} = sprintf('   Best single band usable at every rate (strategy A, all data): %s', ...
                       localBandText([D.f1 D.f2]));
end
L{end+1} = sprintf(['   OBSERVATION basis: swept bands started at or above %d Hz and were at least ' ...
                    '%d Hz wide, so the band holds the resonance and not the fault rates (the main ' ...
                    'code rule band is tested as given). The fault rates (about %.0f to %.0f Hz) ' ...
                    'were read from the envelope spectrum of the filtered signal.'], ...
                    G.fLow, G.minWidth, localMinRate(CTX), localMaxRate(CTX));

% ---- Q3 ----
L{end+1} = '';
L{end+1} = '3. WHICH FILTER ORDER WAS MOST SUITABLE?';
tierBest = nan(numel(CTX), numel(cfg.tiers));
for k = 1:numel(CTX)
    for t = 1:numel(cfg.tiers)
        v = EV{k}.score.balanced(EV{k}.tierIdx == t);
        if any(isfinite(v)), tierBest(k, t) = max(v); end
    end
end
tb = localColMean(tierBest(mainK, :));
s = '   Mean best score per tier (main contexts):';
for t = 1:numel(cfg.tiers)
    s = [s sprintf('  %s %.3f', cfg.tiers(t).name, tb(t))]; %#ok<AGROW>
end
L{end+1} = s;
for k = mainK
    E = EV{k};
    D = E.Dlist{E.win};
    L{end+1} = sprintf('   %-44s winner is %s tier, order %d (%d multiplies per sample)', ...
                       CTX(k).label, D.tierName, D.order, D.mults); %#ok<AGROW>
    if ~isempty(SW{k})
        for f = 1:numel(SW{k}.families)
            L{end+1} = sprintf('      fixed order sweep, %-17s %s', strrep(SW{k}.families{f}, '_', ' '), ...
                               SW{k}.kneeText{f}); %#ok<AGROW>
        end
    end
end
L{end+1} = ['   OBSERVATION basis: the order is set by the specification tier, not chosen by hand. ' ...
            'Within a tier every family meets the same measured spec. A higher order is only ' ...
            'worth it if its score rises by more than the margin.'];

% ---- Q4 ----
L{end+1} = '';
L{end+1} = '4. CAN ONE FILTER CONFIGURATION WORK ACROSS ALL RECORDINGS?';
o2 = CV.overall;
L{end+1} = sprintf('   Held out results, mean over main contexts (score / accuracy / line contrast dB):');
for s2 = 1:3
    L{end+1} = sprintf('     %-18s %s / %s / %s', CV.names{s2}, localNumOrNa(o2(s2,1), '%.3f'), ...
                       localNumOrNa(o2(s2,2), '%.2f'), localNumOrNa(o2(s2,3), '%.2f')); %#ok<AGROW>
end
if CV.pick == 1
    L{end+1} = '   OBSERVATION: yes. A single configuration was not clearly beaten on held out recordings.';
else
    L{end+1} = '   OBSERVATION: not without a measurable loss. Separate configurations did better on held out recordings.';
end
if isempty(U.keys)
    L{end+1} = '   No configuration was valid in every context, so strategy A could not be tested.';
end

% ---- Q5 ----
L{end+1} = '';
L{end+1} = '5. DOES THE OPTIMAL FILTER CHANGE WITH SAMPLING FREQUENCY?';
L = [L, localPairText(CTX, EV, TR, U, '12k_DE', '48k_DE', cfg, ...
     'different recordings, so this mixes rate and recording differences')];
L = [L, localPairText(CTX, EV, TR, U, '48k_DE', '48k_DE_at12k', cfg, ...
     'the SAME recordings, so only the rate differs')];
i48 = localCtxIndex(CTX, '48k_DE');
if ~isempty(i48)
    D = EV{i48}.Dlist{EV{i48}.win};
    if D.f2 > localUpperLimit(12000, cfg)
        L{end+1} = sprintf(['   OBSERVATION: the 48 kHz winner %s reaches above what a 12 kHz recording ' ...
                            'can hold, so the extra bandwidth is used.'], localBandText([D.f1 D.f2]));
    else
        L{end+1} = sprintf(['   OBSERVATION: the 48 kHz winner %s lies below 6 kHz, so the extra ' ...
                            'bandwidth of 48 kHz recordings was not needed for these faults.'], ...
                            localBandText([D.f1 D.f2]));
    end
end

% ---- Q6 ----
L{end+1} = '';
L{end+1} = '6. DOES IT CHANGE BETWEEN DRIVE END AND FAN END?';
L = [L, localPairText(CTX, EV, TR, U, '12k_DE', '12k_FE', cfg, ...
     'different bearings (6205 vs 6203) and different sensor positions')];

% ---- Q7 and Q8 ----
L{end+1} = '';
L{end+1} = '7. DOES IT CHANGE WITH B, IR AND OR FAULTS?';
L = [L, localFactorText(CTX, FR, 'FaultType', cfg)];
L{end+1} = sprintf('   Held out check (strategy C, separate filter per fault and size): %s', CV.verdict);
L{end+1} = '';
L{end+1} = '8. DOES IT CHANGE WITH FAULT DIAMETER AND MOTOR LOAD?';
L{end+1} = '   Fault diameter:';
L = [L, localFactorText(CTX, FR, 'Diameter', cfg)];
L{end+1} = '   Motor load:';
L = [L, localFactorText(CTX, FR, 'Load', cfg)];

% ---- Q9 ----
L{end+1} = '';
L{end+1} = '9. ONE UNIVERSAL FILTER OR SEVERAL OPTIMIZED CONFIGURATIONS?';
L{end+1} = ['   DECISION: ' CV.verdict];
if CV.pick == 1 && ~isempty(U.full)
    L{end+1} = '   Recommended configuration (one setting, redesigned for each sampling rate):';
    for i = 1:numel(mainK)
        k = mainK(i);
        c = U.idx(i, U.full);
        L{end+1} = sprintf('     %-44s %s', CTX(k).label, localConfigText(EV{k}, c, cfg)); %#ok<AGROW>
    end
else
    L{end+1} = '   Recommended configurations (one per sampling rate and bearing end):';
    for k = mainK
        L{end+1} = sprintf('     %-44s %s', CTX(k).label, localConfigText(EV{k}, EV{k}.win, cfg)); %#ok<AGROW>
    end
end
L{end+1} = '   Robustness of each context winner to the score weights:';
wn = {'diagnostic', 'implementation'};
for k = mainK
    for q = 1:2
        c = localArgmax(EV{k}.score.(wn{q}));
        if isequal(c, EV{k}.win)
            L{end+1} = sprintf('     %-8s %-15s weights: same winner', CTX(k).name, wn{q}); %#ok<AGROW>
        elseif ~isempty(c)
            L{end+1} = sprintf(['     %-8s %-15s weights: %s (its balanced score %.3f vs ' ...
                                'winner %.3f)'], CTX(k).name, wn{q}, localConfigText(EV{k}, c, cfg), ...
                                EV{k}.score.balanced(c), EV{k}.score.balanced(EV{k}.win)); %#ok<AGROW>
        end
    end
end
L{end+1} = '';
L{end+1} = 'HOW TO CARRY THIS INTO THE MAIN PROJECT (not done by this script)';
L{end+1} = '   cfg.passBand    = [f1 f2] of the recommended band';
L{end+1} = '   localFilterSpec = transition, Rp and Rs of the recommended tier';
L{end+1} = '   The main code already designs every family to the lowest order that meets that spec.';
L{end+1} = '';
L{end+1} = 'LIMITATIONS';
L{end+1} = sprintf('   - At most %d recording per fault, size and load; results describe these recordings.', ...
                   cfg.maxFilesPerGroup);
L{end+1} = '   - Factor regrets (questions 7 and 8) are in sample; the strategy test is held out.';
L{end+1} = '   - The score weights are a choice; the winner is also checked under two other weightings.';
L{end+1} = '   - No SNR or noise removal is claimed: there is no clean reference for a faulty bearing.';
L{end+1} = '   - Healthy recordings are 48 kHz and were resampled for the 12 kHz contexts (see selected_records.csv).';
L{end+1} = '   - GENERAL: CWRU ball faults are known to give weak envelope lines, so ball accuracy can stay low with any filter.';
end


function lines = localPairText(CTX, EV, TR, U, a, b, cfg, what)
lines = {};
i = localCtxIndex(CTX, a);
j = localCtxIndex(CTX, b);
if isempty(i) || isempty(j)
    lines{1} = sprintf('   %s vs %s: one of the two contexts is not available.', a, b);
    return;
end
Di = EV{i}.Dlist{EV{i}.win};
Dj = EV{j}.Dlist{EV{j}.win};
lines{end+1} = sprintf('   %s vs %s (%s):', a, b, what);
lines{end+1} = sprintf('     %-14s winner %s, accuracy %.2f, line contrast %.2f dB', a, ...
                       localConfigText(EV{i}, EV{i}.win, cfg), EV{i}.A.acc(EV{i}.win), EV{i}.A.fpi(EV{i}.win));
lines{end+1} = sprintf('     %-14s winner %s, accuracy %.2f, line contrast %.2f dB', b, ...
                       localConfigText(EV{j}, EV{j}.win, cfg), EV{j}.A.acc(EV{j}.win), EV{j}.A.fpi(EV{j}.win));
rij = TR.regret(i, j);  rji = TR.regret(j, i);
lines{end+1} = sprintf('     %s winner used on %s: regret %s (%s)', a, b, localNumOrNa(rij, '%.3f'), TR.note{i, j});
lines{end+1} = sprintf('     %s winner used on %s: regret %s (%s)', b, a, localNumOrNa(rji, '%.3f'), TR.note{j, i});
same = strcmp(EV{i}.keys{EV{i}.win}, EV{j}.keys{EV{j}.win});
worst = max([rij rji]);
if same
    lines{end+1} = '     OBSERVATION: the same configuration won in both.';
elseif isnan(worst)
    lines{end+1} = '     OBSERVATION: the winners differ and at least one cannot be realised in the other context.';
elseif worst <= cfg.equivMarginScore
    if Di.f1 == Dj.f1 && Di.f2 == Dj.f2
        dtxt = sprintf('both use %s, only family or tier differ', localBandText([Di.f1 Di.f2]));
    else
        dtxt = sprintf('%s vs %s', localBandText([Di.f1 Di.f2]), localBandText([Dj.f1 Dj.f2]));
    end
    lines{end+1} = sprintf(['     OBSERVATION: the winners differ (%s) but swapping them costs at most ' ...
                            '%.3f, inside the %.2f margin, so in practice it does NOT change.'], ...
                            dtxt, worst, cfg.equivMarginScore);
else
    lines{end+1} = sprintf(['     OBSERVATION: the individual winners DO differ: swapping them costs up to ' ...
                            '%.3f, more than the %.2f margin.'], worst, cfg.equivMarginScore);
end
% A compromise band can still serve both, so the universal configuration
% is checked as well. This is the number that decides strategy A vs B.
if ~isempty(U.full)
    key = U.keys{U.full};
    r = nan(1, 2);  ids = [i j];
    for q = 1:2
        c = find(strcmp(EV{ids(q)}.keys, key), 1);
        if ~isempty(c) && EV{ids(q)}.valid(c)
            r(q) = EV{ids(q)}.score.balanced(EV{ids(q)}.win) - EV{ids(q)}.score.balanced(c);
        end
    end
    lines{end+1} = sprintf(['     The universal configuration (%s) loses %s in %s and %s in %s compared ' ...
                            'with their own winners (in sample).'], localKeyText(key), localNumOrNa(r(1), '%.3f'), ...
                            a, localNumOrNa(r(2), '%.3f'), b);
end
end


function lines = localFactorText(CTX, FR, factor, cfg)
lines = {};
for k = 1:numel(CTX)
    R = FR{k}.rows;
    if isempty(R), continue; end
    R = R(strcmp(R(:, 2), factor), :);
    if isempty(R), continue; end
    mat = cell2mat(R(:, 20)) == 1;
    regs = cell2mat(R(:, 19));
    bands = unique(cellfun(@(a, b) sprintf('%d-%d', a, b), R(:, 13), R(:, 14), 'UniformOutput', false));
    s = sprintf('   %-14s %d levels, own best bands: %s; largest regret %.3f', CTX(k).name, ...
                size(R, 1), strjoin(bands', ', '), max(regs));
    if any(mat)
        s = [s sprintf('; MATERIAL for %s', strjoin(R(mat, 3)', ', '))]; %#ok<AGROW>
    else
        s = [s '; no material difference']; %#ok<AGROW>
    end
    lines{end+1} = s; %#ok<AGROW>
end
if isempty(lines), lines{1} = '   not enough levels to compare'; end
lines{end+1} = sprintf(['   OBSERVATION rule: a level "needs its own filter" only if its own best ' ...
                        'configuration beats the context winner by more than %.2f in score or %.2f ' ...
                        'in accuracy on that level.'], cfg.equivMarginScore, cfg.equivMarginAcc);
end


function s = localKeyText(key)
p = strsplit(key, '|');
s = sprintf('%s, %s tier, %s-%s Hz', strrep(p{1}, '_', ' '), p{2}, p{3}, p{4});
end


function w = localIsAre(n)
if n == 1, w = 'is'; else, w = 'are'; end
end


function i = localCtxIndex(CTX, name)
i = find(strcmp({CTX.name}, name), 1);
end


function v = localMinRate(CTX)
v = inf;
for k = 1:numel(CTX), v = min(v, min(min(vertcat(CTX(k).recs.rates)))); end
end


function v = localMaxRate(CTX)
v = max([CTX.maxRate]);
end


% ======================= SMALL HELPERS ================================

function L = localDone(L, name, tSec)
e = toc(tSec);
L(end+1, :) = {name, e};
fprintf('  [OK] %.1f s\n\n', e);
end


function w = localYesNo(ok)
if ok, w = 'yes'; else, w = 'no'; end
end


function s = localNumList(v, fmt)
if isempty(v), s = '-'; return; end
s = strjoin(arrayfun(@(x) sprintf(fmt, x), v, 'UniformOutput', false), ' ');
end


function s = localBandText(b)
if isempty(b), s = 'none'; else, s = sprintf('%d-%d Hz', round(b(1)), round(b(2))); end
end


function s = localNumOrNa(v, fmt)
if isempty(v) || ~isfinite(v), s = 'n/a'; else, s = sprintf(fmt, v); end
end


function C = localStripSignals(C)
for k = 1:numel(C)
    for r = 1:numel(C(k).recs), C(k).recs(r).x = []; end
end
end


function i = localExampleRecord(C, typeIdx)
% Smallest fault size at the lowest load: the most common reference case.
R = C.recs;
ii = find([R.typeIdx] == typeIdx);
if isempty(ii), i = []; return; end
key = [R(ii).diameter]' * 100 + [R(ii).loadHp]';
if typeIdx == 0, key = [R(ii).loadHp]'; end
[~, j] = min(key);
i = ii(j);
end


% ======================= FIGURES =======================================

function fig = localNewFig(cfg, w, h)
if cfg.showFigures, vis = 'on'; else, vis = 'off'; end
fig = figure('Color', 'w', 'Position', [40 40 w h], 'Visible', vis);
end


function localSaveFig(fig, cfg, name)
file = fullfile(cfg.figureFolder, [name '.png']);
try
    axAll = findall(fig, 'Type', 'axes');
    for k = 1:numel(axAll)
        if isprop(axAll(k), 'Toolbar') && ~isempty(axAll(k).Toolbar)
            axAll(k).Toolbar.Visible = 'off';
        end
    end
    if exist('exportgraphics') > 0 %#ok<EXIST>
        exportgraphics(fig, file, 'Resolution', cfg.figureResolution);
    else
        print(fig, file, '-dpng', sprintf('-r%d', cfg.figureResolution));
    end
catch ME
    warning('opt:SaveFig', 'Figure %s not saved: %s', name, ME.message);
end
close(fig);
end


function localSuperTitle(fig, txt)
if exist('sgtitle') > 0 %#ok<EXIST>
    sgtitle(fig, txt, 'FontWeight', 'bold', 'Interpreter', 'none');
else
    annotation(fig, 'textbox', [0 0.955 1 0.045], 'String', txt, 'EdgeColor', 'none', ...
               'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Interpreter', 'none');
end
end


function localVLine(x, style, col)
yl = ylim;
for i = 1:numel(x)
    plot([x(i) x(i)], yl, style, 'Color', col, 'HandleVisibility', 'off');
end
ylim(yl);
end


function localShadeBand(band, col)
yl = ylim;
patch([band(1) band(2) band(2) band(1)], [yl(1) yl(1) yl(2) yl(2)], col, ...
      'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
ylim(yl);
end


function localPlotCoverage(CTX, cfg)
% Number of recordings per fault type and size, for every context.
fig = localNewFig(cfg, 1100, 260 * numel(CTX) + 60);
for k = 1:numel(CTX)
    R  = CTX(k).recs(~[CTX(k).recs.isNormal]);
    dm = unique([R.diameter]);
    Nm = zeros(numel(dm), 3);
    for t = 1:3
        for d = 1:numel(dm)
            Nm(d, t) = sum([R.typeIdx] == t & abs([R.diameter] - dm(d)) < 1e-9);
        end
    end
    subplot(numel(CTX), 1, k);
    hb = bar(Nm, 'grouped');
    for t = 1:numel(hb), set(hb(t), 'FaceColor', cfg.typeColors(t, :)); end
    set(gca, 'XTick', 1:numel(dm), 'XTickLabel', arrayfun(@(d) sprintf('%.3f in', d), dm, ...
        'UniformOutput', false), 'FontSize', cfg.fontSize - 1);
    grid on; ylabel('Recordings');
    title(sprintf('%s: %d healthy, loads %s hp', CTX(k).label, sum([CTX(k).recs.isNormal]), ...
          localNumList(unique([CTX(k).recs.loadHp]), '%g')), 'Interpreter', 'none');
    if k == 1, legend(cfg.typeLong, 'Location', 'northeast'); end
end
localSaveFig(fig, cfg, 'fig01_dataset_coverage');
end


function localPlotSpectra(C, SP, G, cfg)
fig = localNewFig(cfg, 1100, 760);
subplot(2, 1, 1); hold on;
plot(SP.f, SP.meanPsd(:, 1), 'Color', cfg.normalColor, 'LineWidth', 1, 'DisplayName', 'Normal');
for t = 1:3
    if all(isnan(SP.meanPsd(:, t+1))), continue; end
    plot(SP.f, SP.meanPsd(:, t+1), 'Color', cfg.typeColors(t, :), 'LineWidth', 1, ...
         'DisplayName', cfg.typeLong{t});
end
hold off; grid on; xlim([0 C.fs/2]);
xlabel('Frequency (Hz)'); ylabel('PSD (dB, mean over records)');
title(sprintf('%s: mean power spectral density per condition', C.label), 'Interpreter', 'none');
legend('Location', 'southwest');
set(gca, 'FontSize', cfg.fontSize);

subplot(2, 1, 2); hold on;
ctr = (SP.edges(1:end-1) + SP.edges(2:end)) / 2;
for t = 1:3
    if all(isnan(SP.typeGain(t, :))), continue; end
    plot(ctr, SP.typeGain(t, :), '-o', 'Color', cfg.typeColors(t, :), 'LineWidth', 1.2, ...
         'MarkerSize', 4, 'DisplayName', cfg.typeLong{t});
end
plot([0 C.fs/2], [0 0], 'k-', 'HandleVisibility', 'off');
grid on; xlim([0 C.fs/2]);
if ~isempty(C.mainBand), localShadeBand(C.mainBand, [0.9 0.9 0.4]); end
localVLine(G.fLow, '--', [0.3 0.3 0.3]);
hold off;
xlabel('Frequency (Hz)'); ylabel('Gain over healthy (dB)');
title(sprintf(['Energy rise of each fault over healthy, %d Hz bands. Shaded: band the main ' ...
               'code rule picks. Dashed: lowest allowed lower edge.'], cfg.gainBinHz), 'Interpreter', 'none');
legend('Location', 'northeast');
set(gca, 'FontSize', cfg.fontSize);
localSaveFig(fig, cfg, ['fig02_spectra_' C.name]);
end


function localPlotCutoffMap(C, SCR, G, cfg) %#ok<INUSD>
fig = localNewFig(cfg, 1150, 800);
ttl = {'All faults', cfg.typeLong{1}, cfg.typeLong{2}, cfg.typeLong{3}};
vals = {SCR.scoreAll, SCR.scoreType(1, :), SCR.scoreType(2, :), SCR.scoreType(3, :)};
ctr = mean(SCR.bands, 2);
wid = diff(SCR.bands, 1, 2);
for p = 1:4
    subplot(2, 2, p);
    v = vals{p};
    if all(isnan(v)), axis off; title([ttl{p} ': no records']); continue; end
    scatter(ctr / 1000, wid / 1000, 60, v(:), 's', 'filled');
    hold on;
    i = localArgmax(v);
    plot(ctr(i) / 1000, wid(i) / 1000, 'ko', 'MarkerSize', 12, 'LineWidth', 2);
    hold off; grid on; colorbar;
    xlabel('Band centre (kHz)'); ylabel('Band width (kHz)');
    title(sprintf('%s: best %s', ttl{p}, localBandText(SCR.bands(i, :))), 'Interpreter', 'none');
    set(gca, 'FontSize', cfg.fontSize - 1);
end
localSuperTitle(fig, sprintf('%s: cutoff frequency sweep, screening score of every passband', C.label));
localSaveFig(fig, cfg, ['fig03_cutoff_map_' C.name]);
end


function localPlotCutoffEffect(C, SCR, G, cfg) %#ok<INUSD>
% How three different passbands change one faulty record: the best band,
% the main code rule band (or the second best) and the worst band.
r = localExampleRecord(C, 2);
if isempty(r), r = find(~[C.recs.isNormal], 1); end
R = C.recs(r);
ib = localArgmax(SCR.scoreAll);
iw = localArgmax(-SCR.scoreAll);
bands = {SCR.bands(ib, :), SCR.bands(iw, :)};
names = {'best band', 'worst band'};
if ~isempty(C.mainBand)
    bands = [bands(1), {C.mainBand}, bands(2)];
    names = [names(1), {'main code rule'}, names(2)];
end
fs = C.fs;
X  = fft(R.x);
nZ = round(0.1 * fs);
fig = localNewFig(cfg, 1150, 260 * numel(bands) + 80);
for i = 1:numel(bands)
    H = localTaperMask(numel(R.x), fs, bands{i}(1), bands{i}(2), cfg.screenTaperHz);
    a = ifft(X .* H);
    y = real(a);
    iA = R.iA(1):R.iA(2);
    subplot(numel(bands), 2, 2*i - 1);
    t = (0:nZ-1) / fs * 1000;
    plot(t, y(iA(1:nZ)), 'Color', cfg.typeColors(max(R.typeIdx, 1), :));
    grid on; xlabel('Time (ms)'); ylabel('Amplitude');
    title(sprintf('%s %s: filtered, 100 ms', names{i}, localBandText(bands{i})), 'Interpreter', 'none');
    subplot(numel(bands), 2, 2*i);
    E = localEnvSpectrum(abs(a(iA)), fs, cfg);
    plot(E.f, E.amp, 'k'); hold on; grid on;
    xlim([0 min(E.f(end), 4 * max(R.rates))]);
    for tt = 1:3, localVLine(R.rates(tt) * (1:cfg.nHarmonics), ':', cfg.typeColors(tt, :)); end
    hold off;
    [S, ~] = localLineScores(E, R.rates, cfg);
    xlabel('Envelope frequency (Hz)'); ylabel('Amplitude');
    title(sprintf('Envelope spectrum. Line scores OR %.1f, IR %.1f, B %.1f dB', S), 'Interpreter', 'none');
end
localSuperTitle(fig, sprintf('%s: effect of the passband on %s', C.label, R.label));
localSaveFig(fig, cfg, ['fig04_cutoff_effect_' C.name]);
end


function localPlotRanking(C, E, cfg)
[~, o] = sort(E.score.balanced, 'descend');
o = o(isfinite(E.score.balanced(o)));
o = o(1:min(15, numel(o)));
if isempty(o), return; end
w = cfg.weights.balanced;
terms = {'acc', 'fa', 'fpi', 'sep', 'kurt', 'edb', 'smear', 'cost', 'phase'};
Tm = zeros(numel(o), numel(terms));
A = E.A;  DM = E.DM;  rg = E.rng;
for i = 1:numel(o)
    c = o(i);
    fa = 1 - A.fa(c); if isnan(fa), fa = 1; end
    Tm(i, :) = [w.acc*A.acc(c), w.fa*fa, w.fpi*localN01(A.fpi(c), rg.fpi), ...
                w.sep*localN01(A.sep(c), rg.sep), w.kurt*localN01(A.lkurt(c), rg.lkurt), ...
                w.edb*localN01(A.edb(c), rg.edb), w.smear*(1 - localN01(DM.smear(c), rg.smear)), ...
                w.cost*(1 - localN01(DM.cost(c), rg.cost)), w.phase*(1 - localN01(DM.phase(c), rg.phase))];
end
lbl = arrayfun(@(c) localConfigText(E, c, cfg), o, 'UniformOutput', false);
fig = localNewFig(cfg, 1200, 650);
barh(flipud(Tm), 'stacked');
set(gca, 'YTick', 1:numel(o), 'YTickLabel', flipud(lbl(:)), 'TickLabelInterpreter', 'none', ...
    'FontSize', cfg.fontSize - 2);
grid on; xlabel('Score contribution (balanced weights)');
legend({'accuracy', 'no false alarm', 'line contrast', 'separation', 'kurtosis', 'band energy', ...
        'little smear', 'low cost', 'flat delay'}, 'Location', 'southeast', 'FontSize', 8);
title(sprintf('%s: top %d configurations', C.label, numel(o)), 'Interpreter', 'none');
localSaveFig(fig, cfg, ['fig16_ranking_' C.name]);
end


function localPlotFreqResponse(C, E, cfg)
% Best design of every family at the winner band and tier.
bw = E.bandIdx(E.win);  tw = E.tierIdx(E.win);
fig = localNewFig(cfg, 1100, 760);
ax1 = subplot(2, 1, 1); hold on;
ax2 = subplot(2, 1, 2); hold on;
for f = 1:numel(cfg.families)
    c = find(E.bandIdx == bw & E.tierIdx == tw & E.famIdx == f, 1);
    if isempty(c) || ~E.Dlist{c}.valid, continue; end
    D = E.Dlist{c};
    plot(ax1, D.fPlot, D.HdbPlot, 'Color', cfg.familyColors(f, :), 'LineWidth', 1.2, ...
         'DisplayName', sprintf('%s, order %d', strrep(cfg.families{f}, '_', ' '), D.order));
    inP = D.fPlot >= D.f1 & D.fPlot <= D.f2;
    plot(ax2, D.fPlot(inP), 1000 * D.gdPlot(inP) / D.fs, 'Color', cfg.familyColors(f, :), ...
         'LineWidth', 1.2, 'DisplayName', strrep(cfg.families{f}, '_', ' '));
end
D = E.Dlist{E.win};
axes(ax1); grid on; ylim([-100 5]);
plot([D.fS1 D.fS1], [-100 5], 'k--', 'HandleVisibility', 'off');
plot([D.fS2 D.fS2], [-100 5], 'k--', 'HandleVisibility', 'off');
plot([0 C.fs/2], -D.Rs * [1 1], 'r:', 'HandleVisibility', 'off');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB re passband)');
title(sprintf('%s: every family at %s, %s tier (dashed: stop edges, dotted: required attenuation)', ...
      C.label, localBandText([D.f1 D.f2]), D.tierName), 'Interpreter', 'none');
legend('Location', 'southoutside', 'NumColumns', 4);
axes(ax2); grid on;
xlabel('Frequency (Hz)'); ylabel('Group delay, one pass (ms)');
title('Group delay inside the passband. Flat keeps impact shape in a one pass (causal) filter.');
localSaveFig(fig, cfg, ['fig05_frequency_response_' C.name]);
end


function localPlotOriginalVsFiltered(C, E, cfg)
D = E.Dlist{E.win};
fig = localNewFig(cfg, 1100, 820);
nZ = round(0.1 * C.fs);
for t = 0:3
    r = localExampleRecord(C, t);
    subplot(4, 1, t + 1);
    if isempty(r), axis off; continue; end
    R = C.recs(r);
    y = localZeroPhase(R.x, D);
    iA = R.iA(1) : R.iA(1) + nZ - 1;
    tt = (0:nZ-1) / C.fs * 1000;
    if t == 0, col = cfg.normalColor; else, col = cfg.typeColors(t, :); end
    plot(tt, R.x(iA), 'Color', [0.7 0.7 0.7]); hold on;
    plot(tt, y(iA), 'Color', col, 'LineWidth', 1);
    hold off; grid on; ylabel('Amplitude');
    k0 = localFeatures5(R.x(R.iA(1):R.iA(2)));
    k1 = localFeatures5(y(R.iA(1):R.iA(2)));
    title(sprintf('%s   kurtosis %.1f -> %.1f, crest %.1f -> %.1f', R.label, k0(3), k1(3), k0(5), k1(5)), ...
          'Interpreter', 'none');
    if t == 0, legend({'Original', 'Filtered'}, 'Location', 'northeast'); end
end
xlabel('Time (ms)');
localSuperTitle(fig, sprintf('%s: original vs filtered (%s)', C.label, localConfigText(E, E.win, cfg)));
localSaveFig(fig, cfg, ['fig08_original_vs_filtered_' C.name]);
end


function localPlotEnvelopeSpectra(C, E, cfg)
D = E.Dlist{E.win};
fig = localNewFig(cfg, 1150, 820);
p = 0;
for t = [1 2 3 0]
    r = localExampleRecord(C, t);
    p = p + 1;
    subplot(4, 2, 2*p - 1);
    if isempty(r), axis off; subplot(4, 2, 2*p); axis off; continue; end
    R = C.recs(r);
    iA = R.iA(1):R.iA(2);
    a0 = abs(hilbert(R.x));
    E0 = localEnvSpectrum(a0(iA), C.fs, cfg);
    y  = localZeroPhase(R.x, D);
    a1 = abs(hilbert(y));
    E1 = localEnvSpectrum(a1(iA), C.fs, cfg);
    S0 = localLineScores(E0, R.rates, cfg);
    S1 = localLineScores(E1, R.rates, cfg);
    xl = [0 min(E0.f(end), 3.5 * max(R.rates))];
    plot(E0.f, E0.amp, 'Color', [0.5 0.5 0.5]); hold on; grid on; xlim(xl);
    for tt = 1:3, localVLine(R.rates(tt) * (1:cfg.nHarmonics), ':', cfg.typeColors(tt, :)); end
    hold off; ylabel('Amplitude');
    title(sprintf('%s, unfiltered: OR %.1f IR %.1f B %.1f dB', R.label, S0), 'Interpreter', 'none');
    subplot(4, 2, 2*p);
    if t == 0, col = cfg.normalColor; else, col = cfg.typeColors(t, :); end
    plot(E1.f, E1.amp, 'Color', col); hold on; grid on; xlim(xl);
    for tt = 1:3, localVLine(R.rates(tt) * (1:cfg.nHarmonics), ':', cfg.typeColors(tt, :)); end
    hold off;
    title(sprintf('filtered: OR %.1f IR %.1f B %.1f dB', S1), 'Interpreter', 'none');
end
localSuperTitle(fig, sprintf(['%s: envelope spectra (dotted: predicted BPFO purple, BPFI green, ' ...
                              '2xBSF orange, %d harmonics)'], C.label, cfg.nHarmonics));
localSaveFig(fig, cfg, ['fig09_envelope_spectra_' C.name]);
end


function localPlotFamilyComparison(CTX, EV, cfg)
bf = nan(numel(CTX), numel(cfg.families));
for k = 1:numel(CTX)
    for f = 1:numel(cfg.families)
        v = EV{k}.score.balanced(EV{k}.famIdx == f);
        if any(isfinite(v)), bf(k, f) = max(v); end
    end
end
fig = localNewFig(cfg, 1100, 520);
hb = bar(bf, 'grouped');
for f = 1:numel(hb), set(hb(f), 'FaceColor', cfg.familyColors(f, :)); end
set(gca, 'XTick', 1:numel(CTX), 'XTickLabel', {CTX.label}, 'TickLabelInterpreter', 'none', ...
    'FontSize', cfg.fontSize - 1);
grid on; ylabel('Best balanced score of the family');
legend(cellfun(@(s) strrep(s, '_', ' '), cfg.families, 'UniformOutput', false), ...
       'Location', 'southoutside', 'NumColumns', 4);
title('Filter family comparison (best band and tier for each family)');
localSaveFig(fig, cfg, 'fig17_family_comparison');
end


function localPlotTierOrders(CTX, EV, cfg)
fig = localNewFig(cfg, 1200, 330 * numel(CTX) + 60);
for k = 1:numel(CTX)
    E = EV{k};
    bw = E.bandIdx(E.win);
    ordM = nan(numel(cfg.families), numel(cfg.tiers));
    for f = 1:numel(cfg.families)
        for t = 1:numel(cfg.tiers)
            c = find(E.bandIdx == bw & E.famIdx == f & E.tierIdx == t, 1);
            if E.Dlist{c}.valid, ordM(f, t) = E.Dlist{c}.order; end
        end
    end
    subplot(numel(CTX), 1, k);
    bar(ordM, 'grouped');
    set(gca, 'YScale', 'log', 'XTick', 1:numel(cfg.families), 'XTickLabel', ...
        cellfun(@(s) strrep(s, '_', ' '), cfg.families, 'UniformOutput', false), 'FontSize', cfg.fontSize - 1);
    grid on; ylabel('Order (log)');
    title(sprintf('%s: order needed per tier at %s (missing bar = not reachable)', CTX(k).label, ...
          localBandText(E.cand(bw, :))), 'Interpreter', 'none');
    if k == 1, legend({cfg.tiers.name}, 'Location', 'northeast'); end
end
localSaveFig(fig, cfg, 'fig06_order_by_tier');
end


function localPlotOrderSweep(C, SW, cfg)
fig = localNewFig(cfg, 1150, 760);
yv = {cellfun(@(d) d.atten, SW.Dlist), SW.score, SW.A.acc, SW.A.fpi};
yl = {'Attenuation at Medium edges (dB)', 'Balanced score', 'Accuracy', 'Line contrast (dB)'};
for p = 1:4
    subplot(2, 2, p); hold on;
    for f = 1:numel(SW.families)
        ii = find(SW.fam == f);
        fc = find(strcmp(cfg.families, SW.families{f}));
        plot(SW.ord(ii), yv{p}(ii), '-o', 'Color', cfg.familyColors(fc, :), 'LineWidth', 1.2, ...
             'DisplayName', strrep(SW.families{f}, '_', ' '));
    end
    hold off; grid on; set(gca, 'XScale', 'log', 'FontSize', cfg.fontSize - 1);
    xlabel('Filter order (log)'); ylabel(yl{p});
    if p == 1, legend('Location', 'southeast', 'FontSize', 8); end
end
localSuperTitle(fig, sprintf('%s: fixed order sweep at %s', C.label, localBandText(SW.band)));
localSaveFig(fig, cfg, ['fig07_order_sweep_' C.name]);
end


function localPlotStrategies(CV, cfg)
R = CV.rows;
ctxs = unique(R(:, 2), 'stable');
M = nan(numel(ctxs), 3, 3);   % context, strategy, [score acc fpi]
for i = 1:size(R, 1)
    c = find(strcmp(ctxs, R{i, 2}));
    s = find(strcmp(CV.names, R{i, 1}));
    M(c, s, :) = reshape([R{i, 9}, R{i, 5}, R{i, 7}], 1, 1, 3);
end
fig = localNewFig(cfg, 1200, 480);
tt = {'Held out score', 'Held out accuracy', 'Held out line contrast (dB)'};
for p = 1:3
    subplot(1, 3, p);
    bar(M(:, :, p), 'grouped');
    set(gca, 'XTick', 1:numel(ctxs), 'XTickLabel', ctxs, 'TickLabelInterpreter', 'none', ...
        'FontSize', cfg.fontSize - 2);
    grid on; title(tt{p});
    if p == 1, legend(CV.names, 'Location', 'southoutside'); end
end
localSuperTitle(fig, sprintf('Strategy comparison (%s)', CV.mode));
localSaveFig(fig, cfg, 'fig15_strategy_comparison');
end


function localPlotFactorComparisons(CTX, EV, FR, TR, mainK, cfg)
% Fault type, diameter and load: regret of using the context winner, and
% the band each level would choose for itself.
fac  = {'FaultType', 'Diameter', 'Load'};
file = {'fig10_fault_type_comparison', 'fig13_diameter_comparison', 'fig14_load_comparison'};
for i = 1:3
    fig = localNewFig(cfg, 1200, 300 * numel(CTX) + 80);
    for k = 1:numel(CTX)
        R = FR{k}.rows;
        if ~isempty(R), R = R(strcmp(R(:, 2), fac{i}), :); end
        subplot(numel(CTX), 2, 2*k - 1);
        if isempty(R), axis off; subplot(numel(CTX), 2, 2*k); axis off; continue; end
        vals = [cell2mat(R(:, 6)), cell2mat(R(:, 8)), cell2mat(R(:, 17))];
        bar(vals, 'grouped');
        set(gca, 'XTick', 1:size(R, 1), 'XTickLabel', R(:, 3), 'FontSize', cfg.fontSize - 2);
        grid on; ylabel('Line contrast (dB)');
        title(sprintf('%s: line contrast per %s', CTX(k).label, lower(fac{i})), 'Interpreter', 'none');
        if k == 1, legend({'unfiltered', 'context winner', 'own best'}, 'Location', 'northwest', 'FontSize', 8); end
        subplot(numel(CTX), 2, 2*k); hold on;
        Dw = EV{k}.Dlist{EV{k}.win};
        patch([Dw.f1 Dw.f2 Dw.f2 Dw.f1] / 1000, [0.5 0.5 size(R,1)+0.5 size(R,1)+0.5], [0.85 0.85 0.85], ...
              'EdgeColor', 'none');
        for j = 1:size(R, 1)
            plot([R{j, 13} R{j, 14}] / 1000, [j j], '-', 'LineWidth', 5, 'Color', [0.2 0.4 0.8]);
            text(R{j, 14} / 1000, j, sprintf('  regret %.3f', R{j, 19}), 'FontSize', 8);
        end
        hold off; grid on; xlim([0 CTX(k).fs / 2000]); ylim([0.5 size(R, 1) + 0.5]);
        set(gca, 'YTick', 1:size(R, 1), 'YTickLabel', R(:, 3), 'FontSize', cfg.fontSize - 2);
        xlabel('Frequency (kHz)');
        title('Own best band (blue) vs context winner band (grey)');
    end
    localSuperTitle(fig, sprintf('Does the best filter change with %s?', lower(fac{i})));
    localSaveFig(fig, cfg, file{i});
end

% Sampling frequency and bearing location: winner bands and transfer scores.
pairs = {{'12k_DE', '48k_DE', '48k_DE_at12k'}, {'12k_DE', '12k_FE'}};
file2 = {'fig11_sampling_frequency_comparison', 'fig12_bearing_location_comparison'};
ttl2  = {'Sampling frequency', 'Drive End vs Fan End'};
for p = 1:2
    ids = [];
    for n = 1:numel(pairs{p})
        ids = [ids localCtxIndex(CTX, pairs{p}{n})]; %#ok<AGROW>
    end
    if numel(ids) < 2, continue; end
    fig = localNewFig(cfg, 1200, 480);
    subplot(1, 2, 1); hold on;
    for n = 1:numel(ids)
        D = EV{ids(n)}.Dlist{EV{ids(n)}.win};
        plot([D.f1 D.f2] / 1000, [n n], '-', 'LineWidth', 8, 'Color', [0.2 0.4 0.8]);
        text(D.f2 / 1000, n, sprintf('  %s', localConfigText(EV{ids(n)}, EV{ids(n)}.win, cfg)), ...
             'FontSize', 8, 'Interpreter', 'none');
    end
    hold off; grid on; ylim([0.5 numel(ids) + 0.5]); xlim([0 max([CTX(ids).fs]) / 2000]);
    set(gca, 'YTick', 1:numel(ids), 'YTickLabel', {CTX(ids).name}, 'TickLabelInterpreter', 'none');
    xlabel('Frequency (kHz)'); title('Winning passband per context');
    subplot(1, 2, 2);
    T = TR.score(ids, ids);
    imagesc(T); colorbar; axis square;
    for a = 1:numel(ids)
        for b = 1:numel(ids)
            text(b, a, localNumOrNa(T(a, b), '%.3f'), 'HorizontalAlignment', 'center', 'FontSize', 9);
        end
    end
    set(gca, 'XTick', 1:numel(ids), 'XTickLabel', {CTX(ids).name}, 'YTick', 1:numel(ids), ...
        'YTickLabel', {CTX(ids).name}, 'TickLabelInterpreter', 'none', 'FontSize', cfg.fontSize - 2);
    xlabel('Used on'); ylabel('Winner of');
    title('Score of each winner on each context (NaN = cannot be realised)');
    localSuperTitle(fig, sprintf('%s comparison', ttl2{p}));
    localSaveFig(fig, cfg, file2{p});
end
if isempty(mainK), return; end
end
