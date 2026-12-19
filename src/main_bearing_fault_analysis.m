%% ============================================================
% Bearing Fault Detection in Industrial Machines
% Using Vibration Signal Processing
% ============================================================
% Course   : Digital Signal Processing Lab (EEL-325)
% Software : MATLAB R2023b, Signal Processing Toolbox
% Dataset  : CWRU Bearing Data Centre


clear; clc; close all; diary off;

tAll    = tic;
taskLog = cell(0,2);

cfg = localConfig();
localPreflight(cfg);

logFile = fullfile(cfg.outputFolder, 'analysis_log.txt');
if isfile(logFile), delete(logFile); end
diary(logFile);

fprintf('=== BEARING FAULT DETECTION USING VIBRATION SIGNAL PROCESSING ===\n');
fprintf('Run %s\n\n', char(datetime('now','Format','dd-MMM-yyyy HH:mm:ss')));


%% ============================================================
% Section 1: Dataset Loading
% ============================================================
tSec = tic;
fprintf('[1] DATASET LOADING AND SAMPLING FREQUENCY\n');

records = localGetRecords(cfg);
ctx     = localResolveContext(records, cfg);
nCond   = numel(records);

raw = cell(nCond,1);
for c = 1:nCond
    raw{c} = localLoadSignal(records(c), ctx.channel, ctx.fs(c), ctx.fsSource{c}, cfg);
end

% RPM from the file; if missing, the README nominal speed for the load.
rpmAll = cellfun(@(S) S.rpm, raw);
rpmSrc = repmat({'measured'}, nCond, 1);
for c = 1:nCond
    if ~(isfinite(rpmAll(c)) && rpmAll(c) > 0)
        Lc = records(c).loadHp;
        if isnan(Lc) || Lc < 0 || mod(Lc,1) ~= 0 || Lc >= numel(cfg.nominalRpm)
            error('main:NoRpm', ['%s stores no RPM and its motor load is unknown, so ' ...
                  'the fault frequencies cannot be computed.'], raw{c}.fileName);
        end
        rpmAll(c)  = cfg.nominalRpm(Lc + 1);
        rpmSrc{c}  = sprintf('nominal, %g hp', Lc);
        raw{c}.rpm = rpmAll(c);
    end
end

fprintf('  %-22s %-24s %-16s %9s %9s %7s  %s\n', ...
        'Condition','File','Variable','Native fs','Samples','RPM','RPM source');
for c = 1:nCond
    S = raw{c};
    fprintf('  %-22s %-24s %-16s %9d %9d %7.0f  %s\n', ...
            S.label, S.fileName, S.varName, S.fs, S.nSamples, rpmAll(c), rpmSrc{c});
end
for c = 1:nCond
    for w = 1:numel(raw{c}.warnings)
        fprintf('    note (%s): %s\n', raw{c}.shortName, raw{c}.warnings{w});
    end
end

% Each record gets fault frequencies from its own shaft speed.
Bc = cell(nCond,1);
for c = 1:nCond
    Bc{c} = localBearingFrequencies(rpmAll(c), ctx.bearingEnd);
end
B = localBearingFrequencies(mean(rpmAll), ctx.bearingEnd);   % set average

% Common analysis rate, never above the slowest record (no upsampling).
targetFs = min([cfg.targetFs; cellfun(@(S) S.fs, raw)]);
fspec    = localFilterSpec(targetFs, cfg.passBand, cfg);
fs       = targetFs;

prep = cell(nCond,1);
for c = 1:nCond
    prep{c} = localPrepareSignal(raw{c}, targetFs, cfg);
end

fprintf('  Bearing  : %s (%s end)\n', B.model, ctx.bearingEnd);
fprintf('  Predicted fault rates, from each record''s own shaft speed\n');
fprintf('  %-22s %8s %9s %9s %9s %9s %9s\n', ...
        'Condition','RPM','Shaft Hz','BPFO','BPFI','2xBSF','FTF');
for c = 1:nCond
    fprintf('  %-22s %8.0f %9.3f %9.2f %9.2f %9.2f %9.2f\n', prep{c}.label, ...
            Bc{c}.rpm, Bc{c}.shaftHz, Bc{c}.BPFO, Bc{c}.BPFI, Bc{c}.BSF2, Bc{c}.FTF);
end
fprintf('  Analysis : %d Hz common rate, %.2f to %.2f s, %d samples per record\n', ...
        fs, cfg.segmentStartTime, cfg.segmentStartTime+cfg.segmentDuration, ...
        round(cfg.segmentDuration*fs));
for c = 1:nCond
    if prep{c}.resampled
        fprintf('    %-22s %s\n', prep{c}.label, prep{c}.resampleNote);
    end
end
nativeMin = min(cellfun(@(S) S.fs, raw));
if nativeMin > targetFs
    fprintf(['    note: every record is at %d Hz but cfg.targetFs caps the analysis at\n' ...
             '          %d Hz, so everything above %d Hz is discarded. Raise cfg.targetFs\n' ...
             '          to use the full bandwidth of these recordings.\n'], ...
             nativeMin, targetFs, targetFs/2);
end

% All later comparisons need identical segments.
okPrep = true;
for c = 1:nCond
    P = prep{c};
    okPrep = okPrep && P.fs == fs && P.segSamples == round(cfg.segmentDuration*fs) ...
             && abs(P.t(1) - cfg.segmentStartTime) < 1/fs && all(isfinite(P.segment));
end
fprintf('  Segment consistency : [%s]\n', localPassWord(okPrep));
if ~okPrep
    error('main:SegmentMismatch','The four analysis segments are not identical.');
end
taskLog = localDone(taskLog, '1  Dataset loading', tSec);


%% ============================================================
% Section 2: Time-Domain Analysis
% ============================================================
tSec = tic;
fprintf('[2] TIME DOMAIN ANALYSIS\n');

idxN  = find(strcmp(localShortNames(prep),'Normal'), 1);
if isempty(idxN), idxN = 1; end
segR  = cell(nCond,1);
timeT = zeros(nCond,4);
for c = 1:nCond
    segR{c}    = prep{c}.segment - mean(prep{c}.segment);   % DC is sensor bias
    timeT(c,:) = [mean(prep{c}.segment), std(prep{c}.segment), max(abs(segR{c})), 0];
end
timeT(:,4) = timeT(:,2) / timeT(idxN,2);

fprintf('  %-22s %11s %11s %11s %11s\n','Condition','Mean','Std dev','Peak','vs healthy');
for c = 1:nCond
    fprintf('  %-22s %11.5f %11.5f %11.5f %10.2fx\n', ...
            prep{c}.label, timeT(c,1), timeT(c,2), timeT(c,3), timeT(c,4));
end

% Fig 1: full window, common scale
yLim = 1.1 * max(timeT(:,3)) * [-1 1];
fig  = figure('Name','Time domain','Color','w','Position',[60 40 1000 800]);
tl   = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    ax = nexttile;
    plot(prep{c}.t, prep{c}.segment,'Color',cfg.conditionColors(c,:),'LineWidth',0.5);
    grid on; ylim(yLim); xlim([prep{c}.t(1) prep{c}.t(end)]); ylabel('Amplitude');
    title(sprintf('%s   |   %s, %d Hz', prep{c}.label, prep{c}.varName, prep{c}.fs));
    set(ax,'FontSize',cfg.fontSize);
end
xlabel(tl,'Time (s)','FontSize',cfg.fontSize);
title(tl,sprintf('Vibration signals, %.1f s window, common scale', cfg.segmentDuration), ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig01_time_domain_full');

% Fig 2: zoom, each panel on its own scale
nZoom = round(cfg.zoomDuration * fs);
fig   = figure('Name','Time domain zoom','Color','w','Position',[80 40 1000 800]);
tl    = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    seg = prep{c}.segment(1:nZoom);
    lim = 1.1 * max(abs(seg - mean(seg)));
    ax  = nexttile;
    plot(prep{c}.t(1:nZoom), seg,'Color',cfg.conditionColors(c,:),'LineWidth',0.8);
    grid on; ylim([-lim lim]); xlim([prep{c}.t(1) prep{c}.t(nZoom)]); ylabel('Amplitude');
    title(sprintf('%s   (y range \\pm%.3f)', prep{c}.label, lim));
    set(ax,'FontSize',cfg.fontSize);
end
xlabel(tl,'Time (s)','FontSize',cfg.fontSize);
title(tl,sprintf('Zoom, %.0f ms, own scale per panel', 1000*cfg.zoomDuration), ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig02_time_domain_zoom');

taskLog = localDone(taskLog, '2  Time domain analysis', tSec);


%% ============================================================
% Section 3: Frequency-Domain Analysis (FFT)
% ============================================================
tSec = tic;
fprintf('[3] FREQUENCY DOMAIN ANALYSIS (FFT)\n');

% Validate the FFT scaling on a signal of known amplitudes.
nTest    = round(1.0*fs);
tTest    = (0:nTest-1)'/fs;
testFreq = [150 1000 2500 4000];
testFreq = testFreq(testFreq < fs/2);
testAmp  = [1.000 0.500 0.250 0.100];
testAmp  = testAmp(1:numel(testFreq));
xTest    = 0.75*ones(nTest,1);
for k = 1:numel(testFreq)
    xTest = xTest + testAmp(k)*sin(2*pi*testFreq(k)*tTest);
end
V = localSpectrum(xTest, fs, [], 'hann');
ampErr = zeros(size(testFreq));
for k = 1:numel(testFreq)
    [~, i1] = min(abs(V.f - testFreq(k)));
    ampErr(k) = 100*(V.amp(i1) - testAmp(k))/testAmp(k);
end
rmsExp = sqrt(sum(testAmp.^2)/2);
fprintf('  FFT check : max amplitude error %.4f %%, DC %.1e, Parseval error %.4f %%  [%s]\n', ...
        max(abs(ampErr)), V.amp(1), 100*(V.rmsFromPsd-rmsExp)/rmsExp, ...
        localPassWord(max(abs(ampErr)) < 1 && V.amp(1) < 1e-9));

% Same length and window for all four, so the resolution matches.
spec = cell(nCond,1);
parsErr = zeros(nCond,1);
for c = 1:nCond
    spec{c} = localSpectrum(prep{c}.segment, fs, [], 'hann');
    % The PSD matches the window-weighted mean square (rmsWeighted).
    parsErr(c) = 100*(spec{c}.rmsFromPsd - spec{c}.rmsWeighted)/spec{c}.rmsWeighted;
end
fprintf('  Resolution %.3f Hz, nFFT %d. Parseval error per condition: %s\n', ...
        spec{1}.df, spec{1}.nFFT, strjoin(compose('%.4f%%', parsErr'), ', '));
if any(abs(parsErr) > 1)
    warning('main:Parseval','A Parseval check is off by more than 1 percent.');
end

% Band energy; the passband is where all faults rise above healthy.
bandEdges = 0 : 500 : floor(fs/2/500)*500;
if bandEdges(end) < fs/2, bandEdges(end+1) = floor(fs/2); end
nBands  = numel(bandEdges)-1;
bandRms = zeros(nBands, nCond);
for c = 1:nCond
    for b = 1:nBands
        idx = spec{c}.f >= bandEdges(b) & spec{c}.f < bandEdges(b+1);
        bandRms(b,c) = sqrt(sum(spec{c}.psd(idx))*spec{c}.df);
    end
end
faultIdx   = setdiff(1:nCond, idxN);
bandGaindB = 20*log10(bandRms ./ bandRms(:,idxN));
worstGain  = min(bandGaindB(:,faultIdx), [], 2);

fprintf('  Gain over healthy by band (dB)\n    %-14s', 'Band Hz');
for i = faultIdx, fprintf('%12s', prep{i}.shortName); end
fprintf('%12s\n','WORST');
for b = 1:nBands
    fprintf('    %-14s', sprintf('%d-%d', bandEdges(b), bandEdges(b+1)));
    for i = faultIdx, fprintf('%12.2f', bandGaindB(b,i)); end
    fprintf('%12.2f\n', worstGain(b));
end

[bestGain, bestBand] = max(worstGain);

% A band of width W rings for about 1/W s, so W is kept well above the
% fastest fault rate (factor of eight) to keep impacts separate.
allRates = [cellfun(@(x) x.BPFO, Bc); cellfun(@(x) x.BPFI, Bc); ...
            cellfun(@(x) x.BSF2, Bc)];
maxRate  = max(allRates);
minWidth = max(1000, 8*maxRate);

fprintf('  Strongest single band %d-%d Hz, %.2f dB worst case.\n', ...
        bandEdges(bestBand), bandEdges(bestBand+1), bestGain);
if isempty(cfg.passBand)
    chosenBand = localChooseBand(bandEdges, worstGain, fs, minWidth, cfg.filterTransHz);
    if isempty(chosenBand)
        fprintf('  No band rises clearly for all faults. Keeping %d-%d Hz.\n', ...
                fspec.fPass1, fspec.fPass2);
    else
        fspec = localFilterSpec(fs, chosenBand, cfg);
        fprintf('  Passband chosen from this table : %d-%d Hz\n', ...
                fspec.fPass1, fspec.fPass2);
    end
else
    fprintf('  Passband fixed by cfg.passBand   : %d-%d Hz\n', fspec.fPass1, fspec.fPass2);
end
fprintf('  Widened to at least %.0f Hz so that impacts %.1f ms apart stay separate.\n', ...
        minWidth, 1000/maxRate);

% Fig 3: linear spectra
yTop = max(cellfun(@(S) max(S.amp(S.f > 5)), spec));
fig  = figure('Name','Spectra','Color','w','Position',[60 30 1000 800]);
tl   = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    ax = nexttile;
    plot(spec{c}.f, spec{c}.amp,'Color',cfg.conditionColors(c,:),'LineWidth',0.6);
    grid on; xlim([0 fs/2]); ylim([0 1.05*yTop]); ylabel('Amplitude');
    title(prep{c}.label); set(ax,'FontSize',cfg.fontSize);
end
xlabel(tl,'Frequency (Hz)','FontSize',cfg.fontSize);
title(tl,sprintf('Single sided amplitude spectra, %.1f Hz resolution', spec{1}.df), ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig03_spectra_linear');

% Fig 4: dB overlay with the chosen passband
fig = figure('Name','Spectra dB','Color','w','Position',[80 60 1000 520]);
hold on;
for c = 1:nCond
    plot(spec{c}.f, spec{c}.ampdB,'Color',cfg.conditionColors(c,:),'LineWidth',0.6, ...
         'DisplayName',prep{c}.label);
end
yl = ylim;
patch([fspec.fPass1 fspec.fPass2 fspec.fPass2 fspec.fPass1],[yl(1) yl(1) yl(2) yl(2)], ...
      [0.9 0.9 0.5],'FaceAlpha',0.25,'EdgeColor','none','DisplayName','Filter passband');
hold off; grid on; xlim([0 fs/2]); ylim(yl);
xlabel('Frequency (Hz)'); ylabel('Amplitude (dB)');
title('Amplitude spectra of all four conditions');
legend('Location','southwest'); set(gca,'FontSize',cfg.fontSize);
localSaveFig(fig, cfg, 'fig04_spectra_db_overlay');

% Fig 5: band energy and gain
bandLabels = arrayfun(@(b) sprintf('%d-%d',bandEdges(b),bandEdges(b+1)), 1:nBands, ...
                      'UniformOutput', false);
fig = figure('Name','Band energy','Color','w','Position',[60 40 1050 760]);
tl  = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
ax  = nexttile;
hb  = bar(bandRms,'grouped');
for c = 1:nCond, hb(c).FaceColor = cfg.conditionColors(c,:); end
set(ax,'XTick',1:nBands,'XTickLabel',bandLabels,'FontSize',cfg.fontSize-1);
xtickangle(45); grid on; ylabel('Band RMS');
legend(cellfun(@(p) p.label, prep,'UniformOutput',false),'Location','northwest');
title('Energy in each frequency band');
ax = nexttile;
hg = bar(bandGaindB(:,faultIdx),'grouped');
for i = 1:numel(faultIdx), hg(i).FaceColor = cfg.conditionColors(faultIdx(i),:); end
hold on;
plot(1:nBands, worstGain,'k-o','LineWidth',1.4,'MarkerFaceColor','k','DisplayName','Worst case');
yl   = ylim;
bLo  = find(bandEdges <= fspec.fPass1, 1, 'last');
bHi  = find(bandEdges >= fspec.fPass2, 1, 'first') - 1;
legNames = [cellfun(@(i) prep{i}.shortName, num2cell(faultIdx),'UniformOutput',false), {'Worst case'}];
if ~isempty(bLo) && ~isempty(bHi) && bHi >= bLo
    patch([bLo-0.5 bHi+0.5 bHi+0.5 bLo-0.5],[yl(1) yl(1) yl(2) yl(2)], ...
          [0.9 0.9 0.5],'FaceAlpha',0.25,'EdgeColor','none','DisplayName','Filter passband');
    legNames = [legNames, {'Filter passband'}];
end
yline(0,'k-','HandleVisibility','off');
hold off; ylim(yl);
set(ax,'XTick',1:nBands,'XTickLabel',bandLabels,'FontSize',cfg.fontSize-1);
xtickangle(45); grid on; ylabel('Gain over healthy (dB)');
legend(legNames,'Location','northwest');
title('Gain of each fault over the healthy bearing');
xlabel(tl,'Frequency band (Hz)','FontSize',cfg.fontSize);
localSaveFig(fig, cfg, 'fig05_band_energy');

taskLog = localDone(taskLog, '3  Frequency domain (FFT)', tSec);


%% ============================================================
% Section 4: FIR Filter Design
% ============================================================
tSec = tic;
fprintf('[4] FIR FILTER DESIGN\n');
fprintf('  Spec : bandpass %d-%d Hz, stopbands below %d and above %d Hz,\n', ...
        fspec.fPass1, fspec.fPass2, fspec.fStop1, fspec.fStop2);
fprintf('         ripple <= %.1f dB, attenuation >= %.1f dB, fs %d Hz.\n', ...
        fspec.Rp, fspec.Rs, fspec.fs);
fprintf('         All five filters meet this same spec, which is what makes\n');
fprintf('         the Task 8 comparison fair.\n');

firWin = localDesignFIR('window',     fspec);
firEqr = localDesignFIR('equiripple', fspec);

firColors = [0.0000 0.4470 0.7410; 0.8500 0.3250 0.0980];
firList   = {firWin, firEqr};

% Fig 6: magnitude against the spec mask
fig = figure('Name','FIR magnitude','Color','w','Position',[60 60 1000 560]);
hold on; localDrawMask(fspec);
for k = 1:2
    F = firList{k};
    plot(F.meas.f, F.meas.Hdb - F.meas.passMaxDb,'Color',firColors(k,:),'LineWidth',1.3, ...
         'DisplayName',sprintf('%s, order %d', F.method, F.order));
end
hold off; grid on; xlim([0 fspec.nyquist]); ylim([-90 10]);
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB re passband)');
title('FIR bandpass filters against the specification mask');
legend('Location','southwest'); set(gca,'FontSize',cfg.fontSize);
localSaveFig(fig, cfg, 'fig06_fir_magnitude');

% Fig 7: phase and group delay
fig = figure('Name','FIR phase','Color','w','Position',[100 40 1000 700]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
ax = nexttile; hold on;
for k = 1:2
    plot(firList{k}.meas.f, firList{k}.meas.phaseDeg,'Color',firColors(k,:), ...
         'LineWidth',1.2,'DisplayName',firList{k}.method);
end
hold off; grid on; xlim([0 fspec.nyquist]); ylabel('Phase (degrees)');
title('Unwrapped phase'); legend('Location','southwest'); set(ax,'FontSize',cfg.fontSize);
ax = nexttile; hold on;
for k = 1:2
    plot(firList{k}.meas.f, firList{k}.meas.gd,'Color',firColors(k,:),'LineWidth',1.2, ...
         'DisplayName',sprintf('%s, %g samples', firList{k}.method, firList{k}.groupDelaySamples));
end
localShadePassband(fspec);
hold off; grid on; xlim([0 fspec.nyquist]);
xlabel('Frequency (Hz)'); ylabel('Group delay (samples)');
title('Group delay'); legend('Location','northeast'); set(ax,'FontSize',cfg.fontSize);
localSaveFig(fig, cfg, 'fig07_fir_phase_delay');

taskLog = localDone(taskLog, '4  FIR filter design', tSec);


%% ============================================================
% Section 5: IIR Filter Design (Butterworth, Chebyshev I, Elliptic)
% ============================================================
tSec = tic;
fprintf('[5] IIR FILTER DESIGN\n');

iirBut = localDesignIIR('butterworth', fspec);
iirCh1 = localDesignIIR('chebyshev1',  fspec);
iirEll = localDesignIIR('elliptic',    fspec);

iirList   = {iirBut, iirCh1, iirEll};
iirColors = [0.4660 0.6740 0.1880; 0.4940 0.1840 0.5560; 0.9290 0.6940 0.1250];
filters   = {firWin, firEqr, iirBut, iirCh1, iirEll};
fName     = {'FIR window','FIR equiripple','Butterworth','Chebyshev I','Elliptic'};
fShort    = {'FIRwin','FIRequi','Butter','Cheby1','Ellip'};
fColors   = [firColors; iirColors];
nFilt     = numel(filters);

fprintf('  %-16s %5s %6s %5s %8s %8s %9s %6s %7s\n', ...
        'Filter','Kind','Order','Sect','Ripple','Atten','GD spread','Mult','Stable');
for k = 1:nFilt
    F = filters{k}; M = F.meas;
    if strcmp(F.kind,'fir'), nSec = 1; else, nSec = F.nSections; end
    fprintf('  %-16s %5s %6d %5d %8.3f %8.1f %9.2f %6d %7s\n', ...
            fName{k}, upper(F.kind), F.order, nSec, M.passRippleDb, M.stopAttenDb, ...
            M.groupDelaySpreadSamples, M.multipliesPerSample, localStableWord(F));
end
fprintf('  Ripple in dB, attenuation in dB, group delay spread and multiplies\n');
fprintf('  per output sample. Freedom to ripple buys sharpness: Butterworth\n');
fprintf('  ripples nowhere and needs the highest order, Elliptic ripples in\n');
fprintf('  both bands and needs the least.\n');

% Fig 8: IIR magnitude against the same mask
fig = figure('Name','IIR magnitude','Color','w','Position',[60 60 1000 560]);
hold on; localDrawMask(fspec);
for k = 1:3
    F = iirList{k};
    plot(F.meas.f, F.meas.Hdb - F.meas.passMaxDb,'Color',iirColors(k,:),'LineWidth',1.3, ...
         'DisplayName',sprintf('%s, order %d', F.type, F.order));
end
hold off; grid on; xlim([0 fspec.nyquist]); ylim([-90 10]);
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB re passband)');
title('IIR bandpass filters against the same specification mask');
legend('Location','southwest'); set(gca,'FontSize',cfg.fontSize);
localSaveFig(fig, cfg, 'fig08_iir_magnitude');

% Fig 9: pole-zero plots (all poles inside the unit circle = stable)
fig = figure('Name','IIR pole zero','Color','w','Position',[60 40 1250 440]);
tl  = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
th  = linspace(0,2*pi,400);
for k = 1:3
    F  = iirList{k};
    ax = nexttile;
    plot(cos(th),sin(th),'k-','LineWidth',1.0); hold on;
    plot([-1.2 1.2],[0 0],':','Color',[0.6 0.6 0.6]);
    plot([0 0],[-1.2 1.2],':','Color',[0.6 0.6 0.6]);
    plot(real(F.z),imag(F.z),'o','Color',[0.3 0.3 0.3],'MarkerSize',7,'LineWidth',1.1);
    plot(real(F.p),imag(F.p),'x','Color',iirColors(k,:),'MarkerSize',9,'LineWidth',1.6);
    hold off; grid on; axis equal; xlim([-1.25 1.25]); ylim([-1.25 1.25]);
    xlabel('Real'); ylabel('Imaginary');
    title(sprintf('%s\n%d poles, max radius %.4f', F.type, numel(F.p), F.meas.maxPoleRadius));
    set(ax,'FontSize',cfg.fontSize-1);
end
title(tl,'Poles (x) and zeros (o)','FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig09_iir_polezero');

% Fig 10: group delay of all five filters
fig = figure('Name','Group delay','Color','w','Position',[80 40 1000 560]);
hold on; gdPeak = 0;
for k = 1:nFilt
    M = filters{k}.meas;
    if strcmp(filters{k}.kind,'fir'), ls = '--'; else, ls = '-'; end
    plot(M.f, M.gd,'Color',fColors(k,:),'LineWidth',1.4,'LineStyle',ls, ...
         'DisplayName',sprintf('%s, varies by %.2f', fName{k}, M.groupDelaySpreadSamples));
    vis    = M.f >= fspec.fStop1-200 & M.f <= fspec.fStop2+200;
    gdPeak = max(gdPeak, max(M.gd(vis)));
end
xlim([fspec.fStop1-200 fspec.fStop2+200]); ylim([0 1.15*gdPeak]);
localShadePassband(fspec);
hold off; grid on; xlabel('Frequency (Hz)'); ylabel('Group delay (samples)');
title('Group delay across the passband. Flat keeps pulse shapes, sloped smears them.');
legend('Location','north'); set(gca,'FontSize',cfg.fontSize);
localSaveFig(fig, cfg, 'fig10_group_delay');

% Fig 11: impulse responses
nImp = 160;
fig  = figure('Name','Impulse responses','Color','w','Position',[60 20 1000 800]);
tl   = tiledlayout(nFilt,1,'TileSpacing','compact','Padding','compact');
for k = 1:nFilt
    F = filters{k};
    if strcmp(F.kind,'fir'), h = impz(F.b, F.a, nImp); else, h = F.g*impz(F.sos, nImp); end
    ax = nexttile;
    stem(0:nImp-1, h,'Color',fColors(k,:),'MarkerSize',2,'LineWidth',0.6);
    grid on; xlim([0 nImp-1]); ylabel('h(n)');
    title(sprintf('%s   (order %d)', fName{k}, F.order));
    set(ax,'FontSize',cfg.fontSize-1);
end
xlabel(tl,'Sample n','FontSize',cfg.fontSize);
title(tl,'Impulse responses','FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig11_impulse_responses');

taskLog = localDone(taskLog, '5  IIR filter design', tSec);


%% ============================================================
% Section 6: Statistical Feature Extraction
% ============================================================
tSec = tic;
fprintf('[6] STATISTICAL FEATURE EXTRACTION\n');

featNames = {'RMS','Variance','Kurtosis','Peak','CrestFactor'};
nFeat     = numel(featNames);

% Check the feature formulas on signals with known values.
Nv = round(cfg.segmentDuration*fs); tv = (0:Nv-1)'/fs;
xSine   = sin(2*pi*100*tv);
xSquare = ones(Nv,1); xSquare(mod(floor((0:Nv-1)'/60),2)==1) = -1;
tests = {xSine,   [1/sqrt(2), 0.5*Nv/(Nv-1), 1.5, 1, sqrt(2)]; ...
         xSquare, [1, Nv/(Nv-1), 1, 1, 1]};
maxFeatErr = 0;
for k = 1:size(tests,1)
    got = localFeatures(tests{k,1});
    maxFeatErr = max(maxFeatErr, max(abs(100*(got - tests{k,2})./tests{k,2})));
end
fprintf('  Feature check on a sine and a square wave: max error %.6f %%  [%s]\n', ...
        maxFeatErr, localPassWord(maxFeatErr < 0.01));

% Filter the whole record, then cut the window, so filter start-up
% transients do not enter Peak and Crest Factor.
segF  = cell(nCond, nFilt);
fullF = cell(nCond, nFilt);
for c = 1:nCond
    for k = 1:nFilt
        [segF{c,k}, fullF{c,k}, fInfo] = localFilterSegment(prep{c}, filters{k}, fspec.defaultMode);
    end
end
kEqr = find(strcmp(fName,'FIR equiripple'),1);   % reference design for Task 6
kWin = find(strcmp(fName,'FIR window'),1);       % reference design for Task 7
fprintf('  Mode %s, guard %d samples before and %d after the window.\n', ...
        fInfo.mode, fInfo.guardBefore, fInfo.guardAfter);

fprintf('  Energy kept by the %s filter\n', fName{kEqr});
fprintf('  %-22s %11s %11s %9s %10s\n','Condition','RMS before','RMS after','Kept %','Change dB');
for c = 1:nCond
    r0 = sqrt(mean(segR{c}.^2));
    r1 = sqrt(mean(segF{c,kEqr}.^2));
    fprintf('  %-22s %11.5f %11.5f %9.2f %10.2f\n', prep{c}.label, r0, r1, 100*r1/r0, 20*log10(r1/r0));
end

% Fig 12: original against filtered
fig  = figure('Name','Original vs filtered','Color','w','Position',[40 20 1050 820]);
tl   = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
yMax = max(cellfun(@(p) max(abs(p.segment)), prep));
for c = 1:nCond
    ax = nexttile;
    plot(prep{c}.t, prep{c}.segment,'Color',[0.72 0.72 0.72],'LineWidth',0.5,'DisplayName','Original');
    hold on;
    plot(prep{c}.t, segF{c,kEqr},'Color',cfg.conditionColors(c,:),'LineWidth',0.5, ...
         'DisplayName',sprintf('Filtered %d to %d Hz', fspec.fPass1, fspec.fPass2));
    hold off; grid on; xlim([prep{c}.t(1) prep{c}.t(end)]); ylim(1.1*yMax*[-1 1]);
    ylabel('Amplitude'); title(prep{c}.label);
    if c == 1, legend('Location','northeast'); end
    set(ax,'FontSize',cfg.fontSize);
end
xlabel(tl,'Time (s)','FontSize',cfg.fontSize);
title(tl,sprintf('Original and filtered signals (%s, order %d)', fName{kEqr}, filters{kEqr}.order), ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig12_original_vs_filtered');

% Fig 13: spectra before and after filtering
fig = figure('Name','Spectra before after','Color','w','Position',[60 20 1050 820]);
tl  = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    S1 = localSpectrum(segF{c,kEqr}, fs, [], 'hann');
    ax = nexttile;
    plot(spec{c}.f, spec{c}.ampdB,'Color',[0.72 0.72 0.72],'LineWidth',0.5,'DisplayName','Original');
    hold on;
    plot(S1.f, S1.ampdB,'Color',cfg.conditionColors(c,:),'LineWidth',0.5,'DisplayName','Filtered');
    ylim([-140 0]); localShadePassband(fspec);
    hold off; grid on; xlim([0 fspec.nyquist]); ylabel('Amp (dB)'); title(prep{c}.label);
    if c == 1, legend('Location','southwest'); end
    set(ax,'FontSize',cfg.fontSize);
end
xlabel(tl,'Frequency (Hz)','FontSize',cfg.fontSize);
title(tl,'Spectra before and after bandpass filtering','FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig13_spectra_before_after');

% The five features, before and after filtering.
rawFeat  = zeros(nCond, nFeat);
filtFeat = zeros(nCond, nFeat, nFilt);
for c = 1:nCond
    rawFeat(c,:) = localFeatures(segR{c});
    for k = 1:nFilt
        filtFeat(c,:,k) = localFeatures(segF{c,k});
    end
end
fprintf('  Features of the original signals\n');
localPrintFeatures(prep, rawFeat, featNames);
fprintf('  Features after %s filtering\n', fName{kEqr});
localPrintFeatures(prep, filtFeat(:,:,kEqr), featNames);

spread = zeros(nCond, nFeat);
for c = 1:nCond
    for j = 1:nFeat
        v = squeeze(filtFeat(c,j,:));
        spread(c,j) = 100*(max(v)-min(v))/mean(v);
    end
end
[spreadMax, iSp] = max(spread(:));
[cSp, jSp]       = ind2sub(size(spread), iSp);
energyCols       = [1 2 4];     % RMS, Variance, Peak
energyMax        = max(max(spread(:,energyCols)));
fprintf('  Spread across the five filters, %% of the mean\n');
fprintf('    largest overall   %6.2f %%  (%s, %s)\n', spreadMax, featNames{jSp}, prep{cSp}.shortName);
fprintf('    energy features   %6.2f %%  (RMS, Variance, Peak)\n', energyMax);
fprintf('  The conclusions rest on the energy features, and their spread is what\n');
fprintf('  decides whether the features describe the bearing or the filter.\n');

% Features over sliding windows
winLen = round(cfg.segmentDuration*fs);
hop    = round(winLen/2);
guard  = round(0.25*fs);
winFeat = cell(nCond, nFilt);
for c = 1:nCond
    for k = 1:nFilt
        winFeat{c,k} = localWindowFeatures(fullF{c,k}, winLen, hop, guard);
    end
end
nWin = cellfun(@(W) size(W,1), winFeat(:,kEqr));

sepAll = zeros(nFeat, numel(faultIdx), nFilt);
for k = 1:nFilt
    for j = 1:nFeat
        vN = winFeat{idxN,k}(:,j);
        for i = 1:numel(faultIdx)
            vF = winFeat{faultIdx(i),k}(:,j);
            sepAll(j,i,k) = abs(mean(vF)-mean(vN)) / (std(vF)+std(vN));
        end
    end
end
sepScore = sepAll(:,:,kEqr);
overlap  = false(nFeat, numel(faultIdx));
for j = 1:nFeat
    vN = winFeat{idxN,kEqr}(:,j);
    for i = 1:numel(faultIdx)
        vF = winFeat{faultIdx(i),kEqr}(:,j);
        overlap(j,i) = ~(min(vF) > max(vN) || max(vF) < min(vN));
    end
end

fprintf('  Separation from healthy over %d windows of %.2f s, higher is better\n', ...
        sum(nWin), winLen/fs);
fprintf('  %-14s', 'Feature');
for i = faultIdx, fprintf('%13s', prep{i}.shortName); end
fprintf('%10s %12s\n','WORST','Ranges');
for j = 1:nFeat
    fprintf('  %-14s', featNames{j});
    for i = 1:numel(faultIdx), fprintf('%13.2f', sepScore(j,i)); end
    if any(overlap(j,:)), ov = 'OVERLAP'; else, ov = 'separated'; end
    fprintf('%10.2f %12s\n', min(sepScore(j,:)), ov);
end
[~, bestFeat] = max(min(sepScore,[],2));
fprintf('  Most reliable single feature : %s\n', featNames{bestFeat});
fprintf('  A feature marked OVERLAP cannot tell every fault from a healthy\n');
fprintf('  bearing on its own, whatever its separation score says.\n');

% Fig 14: feature bars
fig = localFeatureBars(filtFeat(:,:,kEqr), featNames, prep, cfg, ...
      sprintf('The five features after %s filtering', fName{kEqr}));
localSaveFig(fig, cfg, 'fig14_features_filtered');

% Fig 15: every window as a point
fig = figure('Name','Window spread','Color','w','Position',[60 20 1100 740]);
tl  = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for j = 1:nFeat
    ax = nexttile; hold on;
    for c = 1:nCond
        v  = winFeat{c,kEqr}(:,j);
        xs = c + 0.16*(rand(size(v))-0.5);
        plot(xs, v,'o','MarkerSize',4,'MarkerFaceColor',cfg.conditionColors(c,:),'MarkerEdgeColor','none');
        plot([c-0.28 c+0.28],[mean(v) mean(v)],'k-','LineWidth',1.6);
    end
    hold off; grid on; xlim([0.5 nCond+0.5]);
    set(ax,'XTick',1:nCond,'XTickLabel',localShortNames(prep));
    xtickangle(25); title(featNames{j}); set(ax,'FontSize',cfg.fontSize-1);
end
nexttile; axis off;
text(0.02,0.6,{'Each dot is one window.','The black line is the mean.','', ...
     'A feature separates two','conditions only when the','clouds do not overlap.'}, ...
     'FontSize',cfg.fontSize-1,'VerticalAlignment','middle');
title(tl,sprintf('Every %.1f s window measured separately', winLen/fs), ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig15_feature_windows');

% Fig 16: separation scores
fig = figure('Name','Separation','Color','w','Position',[80 60 1000 500]);
hb  = bar(sepScore,'grouped');
for i = 1:numel(faultIdx), hb(i).FaceColor = cfg.conditionColors(faultIdx(i),:); end
hold on; yline(1,'--k','clearly apart','LineWidth',1.2); hold off; grid on;
set(gca,'XTickLabel',featNames,'FontSize',cfg.fontSize-1); ylabel('Separation score');
legend(cellfun(@(i) prep{i}.shortName, num2cell(faultIdx),'UniformOutput',false),'Location','northeast');
title('How well each feature tells a fault apart from a healthy bearing');
localSaveFig(fig, cfg, 'fig16_separation_scores');

taskLog = localDone(taskLog, '6  Statistical features', tSec);


%% ============================================================
% Section 7: Comparative Analysis
% ============================================================
tSec = tic;
fprintf('[7] COMPARATIVE ANALYSIS   (filter in use: %s, order %d)\n', ...
        fName{kWin}, filters{kWin}.order);

% Descriptive words are derived from the measured features.
jK = find(strcmp(featNames,'Kurtosis'),1);
jC = find(strcmp(featNames,'CrestFactor'),1);
jR = find(strcmp(featNames,'RMS'),1);
kuRef = filtFeat(idxN,jK,kWin);
cfRef = filtFeat(idxN,jC,kWin);
rmRef = filtFeat(idxN,jR,kWin);

pattern = cell(nCond,1); kuWord = cell(nCond,1);
for c = 1:nCond
    ku = filtFeat(c,jK,kWin);
    cf = filtFeat(c,jC,kWin);
    rr = filtFeat(c,jR,kWin)/rmRef;

    if     ku >= 1.50*kuRef, kuWord{c} = sprintf('%.1f, strongly raised', ku);
    elseif ku >= 1.15*kuRef, kuWord{c} = sprintf('%.1f, raised', ku);
    elseif ku <= 0.85*kuRef, kuWord{c} = sprintf('%.1f, below healthy', ku);
    else,                    kuWord{c} = sprintf('%.1f, about healthy', ku);
    end

    if c == idxN
        pattern{c} = 'baseline vibration';
    elseif ku >= 1.50*kuRef && cf >= 1.30*cfRef
        pattern{c} = 'sharp separate impacts';
    elseif ku >= 1.15*kuRef
        pattern{c} = 'impacts of varying size';
    elseif rr >= 2
        pattern{c} = 'level up, impacts merged';
    else
        pattern{c} = 'close to baseline';
    end
end

% Energy inside the fault band
inBn    = spec{idxN}.f >= fspec.fPass1 & spec{idxN}.f <= fspec.fPass2;
refRms  = sqrt(sum(spec{idxN}.psd(inBn))*spec{idxN}.df);
bandCmp = zeros(nCond,3);
fprintf('  Energy in the fault band %d-%d Hz\n', fspec.fPass1, fspec.fPass2);
fprintf('  %-22s %12s %12s %14s %26s\n','Condition','Band RMS','vs healthy','Share of total','Time domain');
for c = 1:nCond
    inB = spec{c}.f >= fspec.fPass1 & spec{c}.f <= fspec.fPass2;
    rB  = sqrt(sum(spec{c}.psd(inB))*spec{c}.df);
    rT  = sqrt(sum(spec{c}.psd)*spec{c}.df);
    bandCmp(c,:) = [rB, rB/refRms, 100*(rB/rT)^2];
    fprintf('  %-22s %12.5f %11.2fx %13.1f%% %26s\n', ...
            prep{c}.label, rB, rB/refRms, 100*(rB/rT)^2, pattern{c});
end

% Features relative to healthy
relFeat = filtFeat(:,:,kWin) ./ filtFeat(idxN,:,kWin);
fprintf('  Features after filtering, as a multiple of the healthy value\n  %-22s', 'Condition');
for j = 1:nFeat, fprintf('%13s', featNames{j}); end
fprintf('\n');
for c = 1:nCond
    fprintf('  %-22s', prep{c}.label);
    for j = 1:nFeat, fprintf('%13.2f', relFeat(c,j)); end
    fprintf('\n');
end

% Fault type from the impact repetition rate (supporting analysis).
% Method A: envelope autocorrelation.
theoryShort = {'BPFO','BPFI','2xBSF'};
theoryName  = {'BPFO (outer race)','BPFI (inner race)','2xBSF (ball)'};
theoryAlign = {'top','middle','bottom'};
theoryAll   = zeros(nCond,3);
for c = 1:nCond
    theoryAll(c,:) = [Bc{c}.BPFO, Bc{c}.BPFI, Bc{c}.BSF2];
end
fRateLo = min(50,   0.8*min(theoryAll(:)));
fRateHi = min(fs/4, max(300, 1.3*max(theoryAll(:))));

acr = cell(nCond,1);
fprintf('  Method A, autocorrelation of the envelope. The rate is read from the\n');
fprintf('  FIRST strong peak. A repeating signal also correlates at every\n');
fprintf('  MULTIPLE of its period, so the tallest peak can be a sub multiple.\n');
fprintf('  %-20s %9s %9s %8s %10s %4s %-26s\n', ...
        'Condition','Rate Hz','Period ms','Height','Tallest Hz','xN','Closest prediction');
for c = 1:nCond
    acr{c} = localFaultRate(fullF{c,kWin}, fs, fRateLo, fRateHi);
    A = acr{c};
    fprintf('  %-20s %9.2f %9.3f %8.3f %10.2f %4d %-26s\n', ...
            prep{c}.label, A.freq, A.periodMs, A.peakValue, A.freqTallest, A.harmonicOf, ...
            localMatchRate(A.freq, A.isClear, theoryAll(c,:), theoryShort));
end

% Method B: envelope spectrum checked at each predicted rate and its
% first harmonic.
envSpec = cell(nCond,1);
envBest = cell(nCond,1);
envPeak = zeros(nCond,2);
promAll = zeros(nCond,3);
fprintf('  Method B, envelope spectrum checked at every predicted rate. Prominence\n');
fprintf('  is the peak divided by the background beside it, so 1 means nothing there.\n');
fprintf('  %-20s %-18s %10s %9s %7s %7s %-15s\n', ...
        'Condition','Best match','Predicted','Found Hz','Prom','Harm','Verdict');
for c = 1:nCond
    env        = localEnvelope(fullF{c,kWin});
    envSpec{c} = localSpectrum(env - mean(env), fs, winLen, 'hann');
    [best, P]  = localIdentifyRate(envSpec{c}, theoryAll(c,:));
    envBest{c}   = best;
    promAll(c,:) = [P.prom];
    if best.isClear, verdict = 'IDENTIFIED'; else, verdict = 'not identified'; end
    fprintf('  %-20s %-18s %10.2f %9.2f %7.2f %7.2f %-15s\n', ...
            prep{c}.label, theoryName{best.index}, best.f0, best.fFound, ...
            best.prom, best.harm, verdict);
    look = envSpec{c}.f >= fRateLo & envSpec{c}.f <= fRateHi;
    fL = envSpec{c}.f(look); aL = envSpec{c}.amp(look);
    [pa, ip] = max(aL);
    envPeak(c,:) = [fL(ip), pa];
end
fprintf('  Prominence at each predicted rate, and the tallest peak for comparison\n');
fprintf('    %-20s %8s %8s %8s %18s\n','Condition','BPFO','BPFI','2xBSF','Tallest peak Hz');
for c = 1:nCond
    fprintf('    %-20s %8.2f %8.2f %8.2f %18.2f\n', prep{c}.shortName, ...
            promAll(c,1), promAll(c,2), promAll(c,3), envPeak(c,1));
end
fprintf('  Where Method B identifies a rate and Method A agrees with it, the fault\n');
fprintf('  type is named from physics, not from how large the vibration is.\n');

% Diagnostic chart: thresholds at geometric midpoints between
% neighbouring class means.
jRMS  = find(strcmp(featNames,'RMS'),1);
means = cellfun(@(W) mean(W(:,jRMS)), winFeat(:,kWin));
[sortedMeans, order] = sort(means);
thr = sqrt(sortedMeans(1:end-1) .* sortedMeans(2:end));

confusion = zeros(nCond); nTot = 0; nOK = 0;
for c = 1:nCond
    v = winFeat{c,kWin}(:,jRMS);
    for w = 1:numel(v)
        k = find(v(w) > thr, 1, 'last');
        if isempty(k), k = 0; end
        pred = order(k+1);
        confusion(c,pred) = confusion(c,pred) + 1;
        nTot = nTot + 1;
        nOK  = nOK + (pred == c);
    end
end
fprintf('  Diagnostic chart on filtered RMS, thresholds %s\n', ...
        strjoin(compose('%.4f', thr'), ', '));
fprintf('  %-22s', 'True condition');
for c = 1:nCond, fprintf('%11s', prep{c}.shortName); end
fprintf('\n');
for c = 1:nCond
    fprintf('  %-22s', prep{c}.label);
    for p = 1:nCond, fprintf('%11d', confusion(c,p)); end
    fprintf('\n');
end
fprintf('  Correct %d of %d (%.1f %%). STATE IN THE REPORT: the thresholds were\n', ...
        nOK, nTot, 100*nOK/nTot);
fprintf('  read off these same measurements, so this shows separability, not\n');
fprintf('  that the chart would work on a bearing it has never seen.\n');

fprintf('  Summary of the evidence\n');
fprintf('  %-12s %-26s %-12s %-22s %-26s\n', ...
        'Condition','Time domain','Band energy','Kurtosis','Repetition');
for c = 1:nCond
    if envBest{c}.isClear
        rr = sprintf('%s at %.1f Hz', theoryShort{envBest{c}.index}, envBest{c}.fFound);
    elseif acr{c}.isClear
        rr = sprintf('%.0f Hz, %s', acr{c}.freq, ...
                     localMatchRate(acr{c}.freq, true, theoryAll(c,:), theoryShort));
    else
        rr = 'none found';
    end
    fprintf('  %-12s %-26s %-12s %-22s %-26s\n', prep{c}.shortName, pattern{c}, ...
            sprintf('%.1fx', bandCmp(c,2)), kuWord{c}, rr);
end
fprintf('  Energy features say how bad the bearing is, shape features say what\n');
fprintf('  kind of damage it is, the repetition rate names the damaged part.\n');

% Fig 17: all evidence in one view
nZ  = round(0.05*fs);
fig = figure('Name','Master comparison','Color','w','Position',[30 20 1300 860]);
tl  = tiledlayout(nCond,3,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    ax = nexttile;
    y  = segF{c,kWin}(1:nZ);
    plot(prep{c}.t(1:nZ), y,'Color',cfg.conditionColors(c,:),'LineWidth',0.8);
    grid on; xlim([prep{c}.t(1) prep{c}.t(nZ)]); ylim(1.15*max(abs(y))*[-1 1]);
    ylabel(prep{c}.shortName,'FontWeight','bold');
    if c == 1,     title('Filtered signal, 50 ms'); end
    if c == nCond, xlabel('Time (s)'); end
    set(ax,'FontSize',cfg.fontSize-2);

    ax = nexttile;
    plot(spec{c}.f, spec{c}.ampdB,'Color',cfg.conditionColors(c,:),'LineWidth',0.5);
    grid on; xlim([0 fs/2]); ylim([-130 0]);
    if c == 1,     title('Spectrum of the original signal'); end
    if c == nCond, xlabel('Frequency (Hz)'); end
    set(ax,'FontSize',cfg.fontSize-2);

    ax = nexttile;
    bar(relFeat(c,:)','FaceColor',cfg.conditionColors(c,:));
    set(ax,'XTick',1:nFeat,'XTickLabel',{'RMS','Var','Kurt','Peak','CF'},'YScale','log');
    ylim([0.5 max(2000, 2*max(relFeat(:)))]); grid on; yline(1,'--k');
    if c == 1, title('Features, times the healthy value'); end
    set(ax,'FontSize',cfg.fontSize-2);
end
title(tl,'All the evidence, condition by condition','FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig17_master_comparison');

% Fig 18: feature fingerprint
fig = figure('Name','Fingerprint','Color','w','Position',[60 60 1000 520]);
hb  = bar(relFeat','grouped');
for c = 1:nCond, hb(c).FaceColor = cfg.conditionColors(c,:); end
set(gca,'XTickLabel',featNames,'YScale','log','FontSize',cfg.fontSize-1);
grid on; yline(1,'--k','healthy level','HandleVisibility','off');
ylabel('Times the healthy value (log scale)');
legend(localShortNames(prep),'Location','northwest');
title({'Feature fingerprint of each condition', ...
       'Measured against the healthy bearing of this same run'});
localSaveFig(fig, cfg, 'fig18_feature_fingerprint');

% Fig 19: envelope spectra
fig = figure('Name','Envelope spectra','Color','w','Position',[40 20 1100 840]);
tl  = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    S  = envSpec{c};
    ax = nexttile;
    plot(S.f, S.amp,'Color',cfg.conditionColors(c,:),'LineWidth',1.0); hold on;
    for m = 1:size(theoryAll,2)
        xline(theoryAll(c,m),':',theoryShort{m},'Color',[0.35 0.35 0.35],'FontSize',8, ...
              'LabelOrientation','horizontal','LabelVerticalAlignment',theoryAlign{m});
    end
    hold off; grid on; xlim([0 1.3*fRateHi]);
    look = S.f >= fRateLo*0.5 & S.f <= 1.3*fRateHi;
    ylim([0 1.15*max(S.amp(look))]);
    ylabel('Amplitude'); title(prep{c}.label); set(ax,'FontSize',cfg.fontSize-1);
end
xlabel(tl,'Frequency (Hz)','FontSize',cfg.fontSize);
title(tl,'Envelope spectrum with the rates predicted by the bearing geometry', ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig19_envelope_spectra');

% Fig 20: autocorrelation (circle = first strong peak, x = tallest)
fig = figure('Name','Autocorrelation','Color','w','Position',[60 20 1100 840]);
tl  = tiledlayout(nCond,1,'TileSpacing','compact','Padding','compact');
for c = 1:nCond
    R  = acr{c};
    ax = nexttile;
    plot(1000*R.lags/fs, R.acf,'Color',cfg.conditionColors(c,:),'LineWidth',1.0); hold on;
    for m = 1:size(theoryAll,2)
        xline(1000/theoryAll(c,m),':',theoryShort{m},'Color',[0.35 0.35 0.35],'FontSize',8, ...
              'LabelOrientation','horizontal','LabelVerticalAlignment',theoryAlign{m});
    end
    plot(R.periodMs, R.peakValue,'ko','MarkerSize',9,'LineWidth',1.6);
    if R.harmonicOf > 1
        plot(1000*R.tallestLag/fs, R.tallestValue,'kx','MarkerSize',10,'LineWidth',1.4);
        extra = sprintf('   (x = tallest peak, at %dx the period)', R.harmonicOf);
    else
        extra = '';
    end
    hold off; grid on; xlim([0 1000*R.lagMax/fs]); ylabel('Correlation');
    title(sprintf('%s   first strong peak %.2f ms, %.1f Hz%s', ...
          prep{c}.label, R.periodMs, R.freq, extra));
    set(ax,'FontSize',cfg.fontSize-1);
end
xlabel(tl,'Delay (ms)','FontSize',cfg.fontSize);
title(tl,{'Envelope correlated with delayed copies of itself', ...
      'The circle marks the FIRST strong peak, which is the true period'}, ...
      'FontSize',cfg.fontSize+1,'FontWeight','bold');
localSaveFig(fig, cfg, 'fig20_autocorrelation');

% Fig 21: diagnostic chart
fig = figure('Name','Diagnostic chart','Color','w','Position',[80 60 1000 540]);
hold on;
for c = 1:nCond
    v  = winFeat{c,kWin}(:,jRMS);
    xs = c + 0.18*(rand(size(v))-0.5);
    plot(xs, v,'o','MarkerSize',6,'MarkerFaceColor',cfg.conditionColors(c,:),'MarkerEdgeColor','none');
end
for i = 1:numel(thr)
    yline(thr(i),'--k',sprintf('%.4f',thr(i)),'LabelHorizontalAlignment','left','FontSize',9);
end
hold off; grid on;
set(gca,'YScale','log','XTick',1:nCond,'XTickLabel',localShortNames(prep),'FontSize',cfg.fontSize-1);
xlim([0.5 nCond+0.5]); ylabel('Filtered RMS (log scale)');
title(sprintf('Every window placed by its filtered RMS. %d of %d correct.', nOK, nTot));
localSaveFig(fig, cfg, 'fig21_diagnostic_chart');

taskLog = localDone(taskLog, '7  Comparative analysis', tSec);


%% ============================================================
% Section 8: Filter Performance Evaluation
% ============================================================
tSec = tic;
fprintf('[8] FILTER PERFORMANCE EVALUATION\n');

% Cost, impulse spreading and phase distortion
spr   = cell(nFilt,1);
dist  = cell(nFilt,1);
idxOR = find(strcmp(localShortNames(prep),'OuterRace'),1);
if isempty(idxOR), [~, idxOR] = max(timeT(:,2)); end
xTestOR = prep{idxOR}.fullSignal - mean(prep{idxOR}.fullSignal);

fprintf('  Measured on %s, %d samples\n', prep{idxOR}.label, numel(xTestOR));
fprintf('  %-16s %6s %6s %9s %10s %8s %10s %12s\n', ...
        'Filter','Order','Mult','Folded','Spread ms','Skew','Settle ms','Phase err %');
for k = 1:nFilt
    F = filters{k};
    spr{k}  = localImpulseSpread(F, fs);
    dist{k} = localPhaseDistortion(xTestOR, F);
    if strcmp(F.kind,'fir'), fold = sprintf('%d', ceil(F.nTaps/2)); else, fold = 'n/a'; end
    fprintf('  %-16s %6d %6d %9s %10.3f %8.3f %10.3f %12.3f\n', ...
            fName{k}, F.order, F.meas.multipliesPerSample, fold, spr{k}.spreadMs, ...
            spr{k}.skew, spr{k}.settleMs, dist{k}.nrmsePercent);
end
firErr = max([dist{1}.nrmsePercent, dist{2}.nrmsePercent]);
iirErr = min([dist{3}.nrmsePercent, dist{4}.nrmsePercent, dist{5}.nrmsePercent]);
fprintf('  A linear phase FIR shares each coefficient between two samples, so\n');
fprintf('  the Folded column is its real multiply count. Phase error is what is\n');
fprintf('  left after the best possible time alignment: worst FIR %.3f %%, best\n', firErr);
fprintf('  IIR %.3f %%, a factor of %.0f.\n', iirErr, iirErr/max(firErr,1e-9));

% Execution time (machine dependent)
xBench  = repmat(xTestOR, 4, 1);
nRep    = 20;
tCausal = zeros(nFilt,1); tZero = zeros(nFilt,1);
for k = 1:nFilt
    localApplyFilter(xBench, filters{k}, 'causal_raw');
    t0 = tic; for r = 1:nRep, localApplyFilter(xBench, filters{k}, 'causal_raw'); end
    tCausal(k) = toc(t0)/nRep;
    localApplyFilter(xBench, filters{k}, 'zerophase');
    t0 = tic; for r = 1:nRep, localApplyFilter(xBench, filters{k}, 'zerophase'); end
    tZero(k) = toc(t0)/nRep;
end
fprintf('  Time for %d samples, mean of %d runs (ms)\n', numel(xBench), nRep);
fprintf('  %-16s', '');
for k = 1:nFilt, fprintf('%10s', fShort{k}); end
fprintf('\n  %-16s', 'Causal');
for k = 1:nFilt, fprintf('%10.2f', 1000*tCausal(k)); end
fprintf('\n  %-16s', 'Zero phase');
for k = 1:nFilt, fprintf('%10.2f', 1000*tZero(k)); end
fprintf('\n');

% Does the filter choice change the diagnosis?
meanAll = zeros(nCond, nFeat, nFilt);
for k = 1:nFilt
    for c = 1:nCond, meanAll(c,:,k) = mean(winFeat{c,k},1); end
end
fprintf('  Worst case separation score under each filter\n  %-16s', 'Filter');
for j = 1:nFeat, fprintf('%13s', featNames{j}); end
fprintf('\n');
for k = 1:nFilt
    fprintf('  %-16s', fName{k});
    for j = 1:nFeat, fprintf('%13.2f', min(sepAll(j,:,k))); end
    fprintf('\n');
end
fprintf('  Ranking of the four conditions by each feature\n');
for j = 1:nFeat
    [~, ord1] = sort(meanAll(:,j,1),'descend');
    agree = true;
    for k = 2:nFilt
        [~, ord] = sort(meanAll(:,j,k),'descend');
        agree = agree && isequal(ord, ord1);
    end
    names = cellfun(@(i) prep{i}.shortName, num2cell(ord1'),'UniformOutput',false);
    if agree, verdict = 'all five agree'; else, verdict = 'FILTERS DISAGREE'; end
    fprintf('    %-14s %-44s %s\n', featNames{j}, strjoin(names,' > '), verdict);
end

% Scorecard, lower is better in every column
colName = {'Multiplies','Spread ms','|Skew|','Phase err %','GD spread'};
score   = zeros(nFilt, numel(colName));
for k = 1:nFilt
    score(k,:) = [filters{k}.meas.multipliesPerSample, spr{k}.spreadMs, abs(spr{k}.skew), ...
                  dist{k}.nrmsePercent, filters{k}.meas.groupDelaySpreadSamples];
end
fprintf('  Best in each column: ');
for j = 1:numel(colName)
    [~, b] = min(score(:,j));
    fprintf('%s %s', colName{j}, fShort{b});
    if j < numel(colName), fprintf(' | '); end
end
fprintf('\n  No single winner. Elliptic is cheapest, the FIR filters are the only\n');
fprintf('  ones that preserve waveform shape and cannot go unstable.\n');

% Fig 22: order and cost
fig = figure('Name','Order and cost','Color','w','Position',[80 60 1100 460]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile;
hb = bar(cellfun(@(F) F.order, filters),'FaceColor','flat'); hb.CData = fColors;
set(ax,'XTickLabel',fShort,'FontSize',cfg.fontSize-1); xtickangle(30);
grid on; ylabel('Filter order'); title('Order needed for the same specification');
ax = nexttile;
hb = bar(cellfun(@(F) F.meas.multipliesPerSample, filters),'FaceColor','flat'); hb.CData = fColors;
set(ax,'XTickLabel',fShort,'FontSize',cfg.fontSize-1); xtickangle(30);
grid on; ylabel('Multiplies per output sample'); title('Cost to run');
localSaveFig(fig, cfg, 'fig22_order_and_cost');

% Fig 23: phase distortion and measured speed
fig = figure('Name','Phase distortion','Color','w','Position',[60 60 1100 460]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile;
hb = bar(cellfun(@(d) d.nrmsePercent, dist),'FaceColor','flat'); hb.CData = fColors;
set(ax,'XTickLabel',fShort,'FontSize',cfg.fontSize-1); grid on;
ylabel('Error after best alignment (%)');
title({'Waveform distortion caused by phase alone','Lower is better'});
for k = 1:nFilt
    text(k, dist{k}.nrmsePercent, sprintf(' %.2f%%', dist{k}.nrmsePercent), ...
         'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',cfg.fontSize-2);
end
ax = nexttile;
hb = bar(1000*tCausal,'FaceColor','flat'); hb.CData = fColors;
set(ax,'XTickLabel',fShort,'FontSize',cfg.fontSize-1); grid on; ylabel('Time per run (ms)');
title(sprintf('Measured single pass time, %d samples', numel(xBench)));
localSaveFig(fig, cfg, 'fig23_phase_distortion');

% Fig 24: scorecard, each column scaled so the best filter is 1
denom = max(min(score,[],1), 0.01*max(score,[],1));
norm1 = score ./ denom;
norm1(norm1 < 1) = 1;
fig = figure('Name','Scorecard','Color','w','Position',[80 60 1050 520]);
hb  = bar(norm1,'grouped');
cm  = lines(numel(colName));
for j = 1:numel(colName), hb(j).FaceColor = cm(j,:); end
set(gca,'XTickLabel',fName,'FontSize',cfg.fontSize-1); xtickangle(20);
grid on; set(gca,'YScale','log');
ylabel('Times worse than the best filter (log scale)');
legend(colName,'Location','northwest');
title('Scorecard: 1 is best in that column, lower is better everywhere');
localSaveFig(fig, cfg, 'fig24_filter_scorecard');

taskLog = localDone(taskLog, '8  Filter performance', tSec);


%% ============================================================
% Section 9: Save Results and Summary
% ============================================================
% Assigned field by field so cell fields stay cells.
results = struct();
results.cfg = cfg;                 results.fspec       = fspec;
results.context = ctx;             results.bearing     = B;
results.conditions = localShortNames(prep);
results.timeStats = timeT;         results.spectra     = spec;
results.bandEdges = bandEdges;     results.bandRms     = bandRms;
results.bandGaindB = bandGaindB;   results.filterNames = fName;
results.filters = filters;         results.featNames   = featNames;
results.rawFeat = rawFeat;         results.filtFeat    = filtFeat;
results.winFeat = winFeat;         results.sepAll      = sepAll;
results.sepScore = sepScore;       results.overlap     = overlap;
results.bandCmp = bandCmp;         results.relFeat     = relFeat;
results.autocorr = acr;            results.envPeak     = envPeak;
results.bearingPerRecord = Bc;     results.envBest     = envBest;
results.prominence = promAll;      results.theoryRates = theoryAll;
results.thresholds = thr;          results.confusion   = confusion;
results.chartOK = [nOK nTot];      results.impulse     = spr;
results.distortion = dist;         results.timeCausal  = tCausal;
results.timeZero = tZero;          results.score       = score;
results.scoreCols = colName;

matFile = fullfile(cfg.outputFolder,'bearing_fault_results.mat');
save(matFile,'results','prep','-v7.3');

nFigs     = numel(dir(fullfile(cfg.figureFolder,'*.png')));
allMeet   = all(cellfun(@(F) F.meas.meetsSpec, filters));
allStable = all(cellfun(@(F) F.meas.isStable,  filters));
iIR       = find(strcmp(localShortNames(prep),'InnerRace'),1);
iOR       = find(strcmp(localShortNames(prep),'OuterRace'),1);

fprintf('=== EXECUTION SUMMARY ===\n');
for i = 1:size(taskLog,1)
    fprintf('  %-28s OK  %6.2f s\n', taskLog{i,1}, taskLog{i,2});
end
fprintf('  %-28s     %6.2f s\n','TOTAL', toc(tAll));
fprintf('  Rate %d Hz | passband %d-%d Hz | spec met %s | all stable %s\n', ...
        fs, fspec.fPass1, fspec.fPass2, localYesNo(allMeet), localYesNo(allStable));
fprintf('  Best feature %s | chart %d of %d windows correct\n', ...
        featNames{bestFeat}, nOK, nTot);
if ~isempty(iIR)
    fprintf('  Inner race : autocorr %.1f Hz | envelope best %s at %.1f Hz | BPFI %.1f Hz\n', ...
            acr{iIR}.freq, theoryShort{envBest{iIR}.index}, envBest{iIR}.fFound, Bc{iIR}.BPFI);
end
if ~isempty(iOR)
    fprintf('  Outer race : autocorr %.1f Hz | envelope best %s at %.1f Hz | BPFO %.1f Hz\n', ...
            acr{iOR}.freq, theoryShort{envBest{iOR}.index}, envBest{iOR}.fFound, Bc{iOR}.BPFO);
end
fprintf('  %d figures, results and log in %s\n', nFigs, cfg.outputFolder);

diary off;


%% ============================================================
% Section 10: Configuration and Setup
% ============================================================

function cfg = localConfig()
% Paths and analysis settings.

% Paths
cfg.datasetRoot  = 'C:\Users\muham\Desktop\DSP LAB Project\Dataset\CWRU-dataset-main';
cfg.outputFolder = 'C:\Users\muham\Desktop\DSP LAB Project\Results';
cfg.figureFolder = fullfile(cfg.outputFolder,'Figures');

% Preselected conditions in the selection window: the default set
% 97_Normal_0, 118_0 (B), 105_0 (IR), 130@6_0 (OR) at 12 kHz DE, 0 hp.
cfg.defaultSelection = struct('position','drive','rate',12000,'load',0, ...
                              'size',0.007,'orClock','6');

% Nominal speed (rpm) at 0-3 hp from the CWRU README, used only when a
% file stores no RPM.
cfg.nominalRpm = [1797 1772 1750 1730];

% Folder, sampling rate, bearing position, source of the rate.
% The Normal rate is not in the README; 48 kHz was identified from the
% data (record length and spectral peaks matching the 12 kHz X105).
cfg.folderInfo = { ...
    '12k_Drive_End_Bearing_Fault_Data', 12000, 'drive',    'dataset README' ; ...
    '12k_Fan_End_Bearing_Fault_Data',   12000, 'fan',      'dataset README' ; ...
    '48k_Drive_End_Bearing_Fault_Data', 48000, 'drive',    'dataset README' ; ...
    'Normal',                           48000, 'baseline', 'identified from the data' };

cfg.minSignalLength  = 1000;    % a shorter variable is not a signal

% Common analysis rate; 48 kHz records are resampled to it.
cfg.targetFs         = 12000;

% Passband chosen by the filter optimization study (12k/48k, DE/FE).
% It ends below 3.7 kHz to avoid healthy Fan End tones near 4.1-4.3 kHz.
% Leave empty to let Task 3 choose the band from its gain table.
cfg.passBand         = [1650 3650];

% Specification every filter must meet (best tier in the optimization
% study; sharper filters ring longer and smear the impacts).
cfg.filterTransHz    = 600;     % Hz, transition band on each side
cfg.filterRp         = 1;       % dB, passband ripple allowed
cfg.filterRs         = 30;      % dB, stopband attenuation required

cfg.segmentStartTime = 1.0;     % s, clears start up and resampling edges
cfg.tailGuardSec     = 0.25;    % s a record must still have after the window
cfg.segmentDuration  = 1.0;     % s, identical for every condition
cfg.zoomDuration     = 0.1;     % s, about three shaft revolutions

cfg.conditionColors = [0.0000 0.4470 0.7410 ;    % Normal
                       0.8500 0.3250 0.0980 ;    % Ball
                       0.4660 0.6740 0.1880 ;    % Inner race
                       0.4940 0.1840 0.5560];    % Outer race
cfg.fontSize         = 11;
cfg.figureResolution = 200;
end


function fspec = localFilterSpec(fsUsed, band, cfg)
% Filter specification at the rate in use. An empty band uses 2500-4000 Hz
% as a placeholder for the Nyquist check before Task 3 measures the band.

if nargin < 2 || isempty(band), band = [2500 4000]; end
trans = cfg.filterTransHz;

fspec.fs     = fsUsed;
fspec.type   = 'bandpass';
fspec.fPass1 = band(1);
fspec.fPass2 = band(2);
fspec.fStop1 = band(1) - trans;  % transition band on each side
fspec.fStop2 = band(2) + trans;
fspec.transHz = trans;
fspec.Rp     = cfg.filterRp;     % dB passband ripple allowed
fspec.Rs     = cfg.filterRs;     % dB stopband attenuation required

if fspec.fStop1 <= 0
    error('main:BandTooLow','The passband starts at %g Hz, too close to DC.', band(1));
end

fspec.nyquist = fsUsed/2;
if fspec.fStop2 >= fspec.nyquist
    error('main:RateTooLow', ...
        ['The common rate is %d Hz, so the Nyquist limit is %g Hz and the ' ...
         '%d Hz stopband edge cannot be reached. Choose recordings sampled ' ...
         'at %d Hz or higher.'], fsUsed, fspec.nyquist, fspec.fStop2, 2*fspec.fStop2+200);
end

fspec.wStop1 = fspec.fStop1/fspec.nyquist;
fspec.wPass1 = fspec.fPass1/fspec.nyquist;
fspec.wPass2 = fspec.fPass2/fspec.nyquist;
fspec.wStop2 = fspec.fStop2/fspec.nyquist;

% Linear ripple limits for the FIR design helpers.
fspec.devPass = (10^(fspec.Rp/20)-1)/(10^(fspec.Rp/20)+1);
fspec.devStop = 10^(-fspec.Rs/20);

% Zero-phase filtering by default; causal mode is used only in Task 8.
fspec.defaultMode = 'zerophase';
end


function band = localChooseBand(bandEdges, worstGain, fs, minWidth, trans)
% Passband from the Task 3 gain table: start at the band where the weakest
% fault rises most, keep neighbours with at least half that rise, then
% widen towards the stronger side until minWidth is reached.

band = [];
[bestGain, b0] = max(worstGain);
if bestGain <= 3, return; end          % nothing rises clearly anywhere

thr = max(0.5*bestGain, 3);
lo  = b0; hi = b0;
while lo > 1                && worstGain(lo-1) >= thr, lo = lo - 1; end
while hi < numel(worstGain) && worstGain(hi+1) >= thr, hi = hi + 1; end

while (bandEdges(hi+1) - bandEdges(lo)) < minWidth
    gLo = -inf; gHi = -inf;
    if lo > 1,                gLo = worstGain(lo-1); end
    if hi < numel(worstGain), gHi = worstGain(hi+1); end
    if ~isfinite(gLo) && ~isfinite(gHi), break; end
    if gHi >= gLo, hi = hi + 1; else, lo = lo - 1; end
end

band = [bandEdges(lo) bandEdges(hi+1)];
band = 50*round(band/50);

% Keep room for the transition band at both ends.
band(1) = max(band(1), 50*ceil((trans + 50)/50));
band(2) = min(band(2), 50*floor((0.5*fs - trans - 50)/50));   % whole 50 Hz step
if diff(band) < 500, band = []; end
end


function localPreflight(cfg)
% Check the toolbox and prepare the output folders.

fprintf('Environment check\n');
fprintf('  MATLAB release %s\n', version('-release'));

needed  = {'resample','filtfilt','firpm','kaiserord','ellip','sosfilt', ...
           'hilbert','xcorr','grpdelay','impz','zp2sos'};
missing = needed(cellfun(@(f) isempty(which(f)), needed));
if ~isempty(missing)
    error('main:ToolboxMissing', ...
        'The Signal Processing Toolbox is required. Missing: %s', strjoin(missing,', '));
end
fprintf('  Signal Processing Toolbox found\n');

if ~isfolder(cfg.datasetRoot)
    fprintf('  Dataset folder not found, the selection window will ask for it:\n    %s\n', ...
            cfg.datasetRoot);
end

if ~isfolder(cfg.outputFolder), mkdir(cfg.outputFolder); end
if ~isfolder(cfg.figureFolder), mkdir(cfg.figureFolder); end

% Remove figures from an earlier run.
old = dir(fullfile(cfg.figureFolder,'*.png'));
for k = 1:numel(old), delete(fullfile(cfg.figureFolder, old(k).name)); end
if ~isempty(old), fprintf('  Removed %d figure(s) from the previous run\n', numel(old)); end
fprintf('  Output folder %s\n\n', cfg.outputFolder);
end


function records = localGetRecords(cfg)
% The four recordings, chosen in the selection window.

names  = {'Normal (Healthy)','Ball Fault (B)','Inner Race Fault (IR)','Outer Race Fault (OR)'};
shorts = {'Normal','Ball','InnerRace','OuterRace'};

sel = localSelectRecordingsUI(cfg, names, shorts);
if isempty(sel)
    error('main:SelectionCancelled', ...
        'Selection cancelled. All four conditions are needed for a comparative analysis.');
end
paths = cellfun(@(e) e.fullPath, sel(:), 'UniformOutput', false);
loads = cellfun(@(e) e.loadHp,   sel(:), 'UniformOutput', false);
if numel(unique(paths)) < numel(paths)
    error('main:DuplicateSelection', ...
        'The same file was chosen for more than one condition.');
end

records = struct('label',names(:),'shortName',shorts(:),'fullPath',paths, 'loadHp',loads);
end


%% ============================================================
% Section 11: Recording Selection Window
% ============================================================
% Only files with a recognised condition, position, channel and length
% are offered.

function chosen = localSelectRecordingsUI(cfg, names, shorts)
% Single selection window. Filters are filled from the files found.
% Matched set: each row lists only matching files; a missing file leaves
% the row empty and Start disabled (no substitution).
% Allow mismatched set: all valid files are listed and every difference
% is reported. Returns a 1x4 cell of catalogue entries, or {} if cancelled.

chosen = {};
root   = cfg.datasetRoot;
if ~isfolder(root)
    root = uigetdir(pwd,'Select the CWRU dataset root folder');
    if isequal(root,0), return; end
end

nC = numel(names);

fig = uifigure('Name','Select Bearing Recordings','Position',[60 40 1180 720]);
movegui(fig,'center');

gMain = uigridlayout(fig,[6 1]);
gMain.RowHeight   = {24, 30, 24, 190, '1x', 32};
gMain.ColumnWidth = {'1x'};
gMain.RowSpacing  = 8;

% dataset folder
gTop = uigridlayout(gMain,[1 3]);
gTop.Layout.Row = 1; gTop.Layout.Column = 1;
gTop.ColumnWidth = {100,'1x',120};
gTop.Padding = [0 0 0 0]; gTop.ColumnSpacing = 6;
uilabel(gTop,'Text','Dataset folder','FontWeight','bold');
lblRoot = uilabel(gTop,'Text',root,'Tooltip',root);
uibutton(gTop,'Text','Change folder','ButtonPushedFcn',@(~,~) localUIChangeRoot(fig));

% experimental conditions
gOpt = uigridlayout(gMain,[1 11]);
gOpt.Layout.Row = 2; gOpt.Layout.Column = 1;
gOpt.ColumnWidth = {'fit',130,'fit',80,'fit',120,'fit',170,'fit',120,'1x'};
gOpt.Padding = [0 0 0 0]; gOpt.ColumnSpacing = 6;
uilabel(gOpt,'Text','Bearing position','FontWeight','bold');
ddPos   = uidropdown(gOpt,'Items',{'Drive End (DE)','Fan End (FE)'}, ...
                     'ItemsData',{'drive','fan'},'Value',cfg.defaultSelection.position, ...
                     'ValueChangedFcn',@(src,~) localUIFilter(fig,'position',src.Value));
uilabel(gOpt,'Text','Fault rate');
ddRate  = uidropdown(gOpt,'Items',{'(none)'},'ItemsData',{''}, ...
                     'ValueChangedFcn',@(src,~) localUIFilter(fig,'rate',src.Value));
uilabel(gOpt,'Text','Motor load');
ddLoad  = uidropdown(gOpt,'Items',{'(none)'},'ItemsData',{''}, ...
                     'ValueChangedFcn',@(src,~) localUIFilter(fig,'load',src.Value));
uilabel(gOpt,'Text','Defect size');
ddSize  = uidropdown(gOpt,'Items',{'(none)'},'ItemsData',{''}, ...
                     'ValueChangedFcn',@(src,~) localUIFilter(fig,'size',src.Value));
uilabel(gOpt,'Text','OR clock');
ddClock = uidropdown(gOpt,'Items',{'(none)'},'ItemsData',{''}, ...
                     'ValueChangedFcn',@(src,~) localUIFilter(fig,'clock',src.Value));
cbMis = uicheckbox(gOpt,'Text','Allow mismatched set','Value',false, ...
                   'ValueChangedFcn',@(~,~) localUIRefresh(fig,true));

% status line
lblStatus = uilabel(gMain,'Text','','FontWeight','bold');
lblStatus.Layout.Row = 3; lblStatus.Layout.Column = 1;

% the four selectors
pnl = uipanel(gMain,'Title','Recordings');
pnl.Layout.Row = 4; pnl.Layout.Column = 1;
gRec = uigridlayout(pnl,[nC 4]);
gRec.ColumnWidth = {150,'1x',90,170};
gRec.RowHeight   = repmat({30},1,nC);
ddFile  = gobjects(1,nC);
lblStat = gobjects(1,nC);
for c = 1:nC
    uilabel(gRec,'Text',names{c},'FontWeight','bold');
    ddFile(c) = uidropdown(gRec,'Items',{'(scanning)'},'ItemsData',{''}, ...
                           'FontName','Consolas','Enable','off', ...
                           'ValueChangedFcn',@(src,~) localUIPick(fig,c,src));
    uibutton(gRec,'Text','Browse','ButtonPushedFcn',@(~,~) localUIBrowse(fig,c));
    lblStat(c) = uilabel(gRec,'Text','');
end

% table of the selection and the validation result
txtInfo = uitextarea(gMain,'Editable','off','Value',{''},'FontName','Consolas');
txtInfo.Layout.Row = 5; txtInfo.Layout.Column = 1;

% buttons
gBot = uigridlayout(gMain,[1 3]);
gBot.Layout.Row = 6; gBot.Layout.Column = 1;
gBot.ColumnWidth = {'1x',110,140};
gBot.Padding = [0 0 0 0];
uilabel(gBot,'Text','');
uibutton(gBot,'Text','Cancel','ButtonPushedFcn',@(~,~) localUICancel(fig));
btnStart = uibutton(gBot,'Text','Start Analysis','Enable','off', ...
                    'ButtonPushedFcn',@(~,~) localUIStart(fig));

S = struct();
S.cfg = cfg;  S.root = root;  S.names = names;  S.shorts = shorts;
S.lib = localEmptyEntry();  S.lib(:) = [];
S.sel = cell(1,nC);  S.skipped = 0;  S.tooShort = 0;  S.chosen = {};
S.want = cfg.defaultSelection;          % the values the user asked for last
S.rowNote = cell(1,nC);
S.rpmCache = containers.Map();
S.lblRoot = lblRoot;  S.ddPos = ddPos;  S.ddRate = ddRate;  S.ddLoad = ddLoad;
S.ddSize = ddSize;  S.ddClock = ddClock;  S.cbMis = cbMis;  S.lblStatus = lblStatus;
S.ddFile = ddFile;  S.lblStat = lblStat;  S.txtInfo = txtInfo;  S.btnStart = btnStart;
fig.UserData = S;

fig.CloseRequestFcn = @(src,~) localUICancel(src);

localUIScan(fig);
uiwait(fig);

if isvalid(fig)
    S = fig.UserData;
    chosen = S.chosen;
    delete(fig);
end
end


function localUIScan(fig)
% Read the dataset once and build the catalogue.
S   = fig.UserData;
dlg = uiprogressdlg(fig,'Title','Reading the dataset', ...
                    'Message','Looking for .mat files','Indeterminate','on');
[S.lib, S.skipped, S.tooShort] = localScanDataset(S.root, S.cfg, dlg);
close(dlg);
fig.UserData = S;

if isempty(S.lib)
    uialert(fig, sprintf(['No usable recording was found under\n%s\n\n' ...
        'Use "Change folder" to point at the CWRU dataset root.'], S.root), 'Nothing found');
end
localUIRefresh(fig, false);
end


function localUIFilter(fig, name, value)
% Store the filter choice, then rebuild the lists below it.
S = fig.UserData;
switch name
    case 'position', S.want.position = value;
    case 'rate',     S.want.rate     = str2double(value);
    case 'load',     S.want.load     = str2double(value);
    case 'size',     S.want.size     = str2double(value);
    case 'clock',    S.want.orClock  = value;
end
fig.UserData = S;
localUIRefresh(fig, false);
end


function localUIRefresh(fig, keepRows)
% Rebuild the filters and the four rows. keepRows keeps current choices
% that are still allowed (used when only the mismatch box changes).
S   = fig.UserData;
pos = S.ddPos.Value;
chF = localChanField(pos);
lib = S.lib;
faultNames = {'Ball','InnerRace','OuterRace'};
shortType  = {'B','IR','OR'};

if isempty(lib)
    F = lib; N = lib;
else
    F = lib(ismember({lib.condition}, faultNames) & strcmp({lib.bearingEnd}, pos) & [lib.(chF)]);
    N = lib(strcmp({lib.condition}, 'Normal') & [lib.(chF)]);
end

% fault sampling rate
rates = unique([F.fs]);
localSetDropdown(S.ddRate, arrayfun(@(r) sprintf('%g kHz', r/1000), rates, 'UniformOutput', false), ...
                 arrayfun(@(r) sprintf('%d', r), rates, 'UniformOutput', false), ...
                 true(size(rates)), sprintf('%d', S.want.rate));
rate = str2double(S.ddRate.Value);
F1 = F([F.fs] == rate);

% motor load, labelled with any condition that has no file at that load
loads = unique([[F1.loadHp] [N.loadHp]]);
loads = loads(~isnan(loads));
lab = cell(size(loads)); ok = true(size(loads));
for k = 1:numel(loads)
    has = [any([N.loadHp] == loads(k)), ...
           arrayfun(@(t) any(strcmp({F1.condition}, faultNames{t}) & [F1.loadHp] == loads(k)), 1:3)];
    [lab{k}, ok(k)] = localLevelText(sprintf('%g hp', loads(k)), has, [{'Normal'} shortType]);
end
localSetDropdown(S.ddLoad, lab, arrayfun(@(v) sprintf('%g', v), loads, 'UniformOutput', false), ...
                 ok, sprintf('%g', S.want.load));
L  = str2double(S.ddLoad.Value);
F2 = F1([F1.loadHp] == L);

% defect size, labelled with any fault type that is missing at that size
sizes = unique([F2.faultSize]);
sizes = sizes(~isnan(sizes));
lab = cell(size(sizes)); ok = true(size(sizes));
for k = 1:numel(sizes)
    has = arrayfun(@(t) any(strcmp({F2.condition}, faultNames{t}) & ...
                            abs([F2.faultSize] - sizes(k)) < 1e-9), 1:3);
    [lab{k}, ok(k)] = localLevelText(sprintf('%.3f in', sizes(k)), has, shortType);
end
localSetDropdown(S.ddSize, lab, arrayfun(@(v) sprintf('%.3f', v), sizes, 'UniformOutput', false), ...
                 ok, sprintf('%.3f', S.want.size));
sz = str2double(S.ddSize.Value);
F3 = F2(abs([F2.faultSize] - sz) < 1e-9);

% outer race clock position, only where an OR file exists
OR3 = F3(strcmp({F3.condition}, 'OuterRace'));
ck  = {OR3.clockPos};
ck(cellfun(@isempty, ck)) = {'unknown'};
ck  = unique(ck);
[~, o] = sort(cellfun(@(c) localClockOrder(c), ck));
ck  = ck(o);
localSetDropdown(S.ddClock, cellfun(@(c) localClockText(c), ck, 'UniformOutput', false), ...
                 ck, true(size(ck)), S.want.orClock);
clk = S.ddClock.Value;

% the four rows
mis = S.cbMis.Value;
for c = 1:numel(S.names)
    cond = S.shorts{c};
    if strcmp(cond, 'Normal')
        matched = N([N.loadHp] == L);
        allPool = N;
        where   = sprintf('%g hp, %s channel', L, localChanName(pos));
    else
        matched = F3(strcmp({F3.condition}, cond));
        allPool = F(strcmp({F.condition}, cond));
        where   = sprintf('%s, %g kHz, %g hp, %.3f in', localChanName(pos), rate/1000, L, sz);
        if strcmp(cond, 'OuterRace')
            matched = matched(strcmp(localClockList(matched), clk));
            if ~isempty(clk), where = sprintf('%s, %s', where, localClockText(clk)); end
        end
    end
    matched = localSortPool(matched);
    if mis, pool = localSortPool(allPool); else, pool = matched; end

    cur = '';
    if ~isempty(S.sel{c}), cur = S.sel{c}.fullPath; end
    if keepRows && ~isempty(cur) && any(strcmp({pool.fullPath}, cur))
        pick = S.sel{c};
    elseif ~isempty(matched)
        pick = matched(1);
    else
        pick = [];
    end

    if isempty(pool)
        set(S.ddFile(c),'Items',{sprintf('(no %s recording found)', S.names{c})},'ItemsData',{''});
        S.ddFile(c).Value = ''; S.ddFile(c).Enable = 'off';
    else
        items = arrayfun(@(e) localEntryText(e), pool, 'UniformOutput', false);
        data  = {pool.fullPath};
        if isempty(pick)
            items = [{'(choose a recording)'}, items]; data = [{''}, data];
        end
        set(S.ddFile(c),'Items',items,'ItemsData',data);
        S.ddFile(c).Enable = 'on';
        if isempty(pick), S.ddFile(c).Value = ''; else, S.ddFile(c).Value = pick.fullPath; end
    end
    S.sel{c} = pick;
    if isempty(matched)
        S.rowNote{c} = sprintf('No %s recording exists for %s.', S.names{c}, where);
    else
        S.rowNote{c} = '';
    end
end
fig.UserData = S;
localUISummary(fig);
end


function localUIPick(fig, c, src)
S = fig.UserData;
if isempty(src.Value)
    S.sel{c} = [];
else
    k = find(strcmp({S.lib.fullPath}, src.Value), 1);
    if isempty(k), S.sel{c} = []; else, S.sel{c} = S.lib(k); end
end
fig.UserData = S;
localUISummary(fig);
end


function localUIBrowse(fig, c)
% Manual file choice, checked with the same rules as the listed files.
S = fig.UserData;
startDir = S.root;
if ~isempty(S.sel{c}), startDir = fileparts(S.sel{c}.fullPath); end
[f, p] = uigetfile(fullfile(startDir,'*.mat'), ...
          sprintf('Select the recording for %s', S.names{c}));
figure(fig);
if isequal(f,0), return; end

pos = S.ddPos.Value;
e   = localClassifyFile(fullfile(p,f), S.cfg, S.root, true);
why = localWhyNotUsable(e, S.shorts{c}, pos, S.names{c}, S.cfg);
if ~isempty(why)
    uialert(fig, why, 'This file cannot be used');
    return;
end
diffs = localFilterDiffs(S, e, c);
if ~isempty(diffs) && ~S.cbMis.Value
    uialert(fig, sprintf(['%s does not match the selected conditions:\n  %s\n\n' ...
        'Change the filters above, or tick "Allow mismatched set" to compare ' ...
        'different conditions on purpose.'], e.fileName, strjoin(diffs, sprintf('\n  '))), ...
        'Mismatched recording');
    return;
end
if ~any(strcmp({S.lib.fullPath}, e.fullPath)), S.lib(end+1) = e; end
S.sel{c} = e;
fig.UserData = S;
localUIRefresh(fig, true);
end


function localUIChangeRoot(fig)
S = fig.UserData;
newRoot = uigetdir(S.root,'Select the CWRU dataset root folder');
if isequal(newRoot,0), return; end
S.root            = newRoot;
S.lblRoot.Text    = newRoot;
S.lblRoot.Tooltip = newRoot;
S.sel(:)          = {[]};
S.rpmCache        = containers.Map();
fig.UserData      = S;
localUIScan(fig);
end


function localUISummary(fig)
% Selection table and validation. Start needs no errors; a mismatched
% set also needs "Allow mismatched set".
S   = fig.UserData;
cfg = S.cfg;
pos = S.ddPos.Value;
chN = localChanName(pos);
chF = localChanField(pos);
minSec = cfg.segmentStartTime + cfg.segmentDuration + cfg.tailGuardSec;

errs = {}; mism = {}; notes = {};
sel  = S.sel;
have = ~cellfun(@isempty, sel);

% analysis rate, same rule as Task 1
fsSel = cellfun(@(e) e.fs, sel(have));
fsAna = min([cfg.targetFs, fsSel]);

L = {sprintf(['%-10s %-17s %-14s %-3s %-7s %-16s %-6s %-9s %-10s %-20s %s'], ...
     'Condition','File','Variable','Ch','Native','Analysis','Load','Size','OR clock','RPM','Length')};
for c = 1:numel(S.names)
    if ~have(c)
        L{end+1} = sprintf('%-10s NOT SELECTED', S.shorts{c}); %#ok<AGROW>
        if ~isempty(S.rowNote{c})
            errs{end+1} = S.rowNote{c}; %#ok<AGROW>
        else
            errs{end+1} = sprintf('%s: no recording chosen.', S.names{c}); %#ok<AGROW>
        end
        S.lblStat(c).Text = 'missing'; S.lblStat(c).FontColor = [0.75 0 0];
        continue;
    end
    e = sel{c};
    if strcmp(chF,'okFE'), var = e.varFE; nS = e.nFE; else, var = e.varDE; nS = e.nDE; end
    [rpm, rpmSrc, S] = localEntryRpm(S, e);
    if e.fs == fsAna
        ana = sprintf('%g kHz', fsAna/1000);
    else
        [pN, qD] = rat(fsAna/e.fs);
        ana = sprintf('%g kHz (x%d/%d)', fsAna/1000, pN, qD);
    end
    if isnan(e.faultSize), szT = '-'; else, szT = sprintf('%.3f in', e.faultSize); end
    if isempty(e.clockPos), ckT = '-'; else, ckT = localClockText(e.clockPos); end
    if isnan(rpm), rpmT = rpmSrc; else, rpmT = sprintf('%.0f %s', rpm, rpmSrc); end
    L{end+1} = sprintf('%-10s %-17s %-14s %-3s %-7s %-16s %-6s %-9s %-10s %-20s %.2f s', ...
        S.shorts{c}, e.fileName, var, chN, sprintf('%g kHz', e.fs/1000), ana, ...
        sprintf('%g hp', e.loadHp), szT, ckT, rpmT, nS/e.fs); %#ok<AGROW>
    L{end+1} = sprintf('%-10s %s', '', e.relPath); %#ok<AGROW>

% hard rules
    rowOk = true;
    if ~e.(chF)
        errs{end+1} = sprintf('%s: %s has no usable %s channel.', S.names{c}, e.fileName, chN); %#ok<AGROW>
        rowOk = false;
    elseif nS/e.fs < minSec
        errs{end+1} = sprintf('%s: %s is %.2f s long, %.2f s needed.', ...
                      S.names{c}, e.fileName, nS/e.fs, minSec); %#ok<AGROW>
        rowOk = false;
    end
    if c > 1 && ~strcmp(e.bearingEnd, pos)
        errs{end+1} = sprintf('%s: %s is a %s recording, the set is %s.', S.names{c}, ...
                      e.fileName, localPosLabel(e.bearingEnd), localPosLabel(pos)); %#ok<AGROW>
        rowOk = false;
    end
    if e.fs < cfg.targetFs
        errs{end+1} = sprintf('%s: native rate %g Hz is below the %g Hz analysis rate.', ...
                      S.names{c}, e.fs, cfg.targetFs); %#ok<AGROW>
        rowOk = false;
    end
    if isnan(rpm)
        errs{end+1} = sprintf(['%s: %s stores no RPM and its load is unknown, so the ' ...
                      'fault frequencies cannot be computed.'], S.names{c}, e.fileName); %#ok<AGROW>
        rowOk = false;
    end
    if rowOk
        S.lblStat(c).Text = 'ready'; S.lblStat(c).FontColor = [0 0.45 0];
    else
        S.lblStat(c).Text = 'cannot be used'; S.lblStat(c).FontColor = [0.75 0 0];
    end
    if startsWith(rpmSrc, 'nominal')
        notes{end+1} = sprintf('%s: no RPM stored in %s, the documented nominal speed for %g hp is used.', ...
                       S.names{c}, e.fileName, e.loadHp); %#ok<AGROW>
    end
    if e.fs ~= fsAna
        notes{end+1} = sprintf('%s: recorded at %g kHz, resampled to the %g kHz analysis rate.', ...
                       S.names{c}, e.fs/1000, fsAna/1000); %#ok<AGROW>
    end
    if c == 4 && ~isempty(e.clockPos) && ~strcmp(e.clockPos, '6')
        notes{end+1} = sprintf(['Outer Race: defect at %s. The 6 o''clock position ' ...
                       'is in the load zone and is the usual reference.'], localClockText(e.clockPos)); %#ok<AGROW>
    end
end

paths = cellfun(@(e) e.fullPath, sel(have), 'UniformOutput', false);
if numel(unique(paths)) < numel(paths)
    errs{end+1} = 'The same file is chosen for more than one condition.';
end

% intentional differences between the chosen files
if all(have)
    E = [sel{:}];
    fr = [E(2:4).fs];
    if numel(unique(fr)) > 1
        mism{end+1} = sprintf('Fault sampling rates differ: B %g, IR %g, OR %g kHz.', fr/1000);
    end
    ld = [E.loadHp];
    if numel(unique(ld(~isnan(ld)))) > 1 || any(isnan(ld))
        mism{end+1} = sprintf('Motor loads differ: Normal %g, B %g, IR %g, OR %g hp.', ld);
    end
    sz = [E(2:4).faultSize];
    if numel(unique(sz(~isnan(sz)))) > 1 || any(isnan(sz))
        mism{end+1} = sprintf('Defect sizes differ: B %.3f, IR %.3f, OR %.3f in.', sz);
    end
end

% status and Start button
if ~isempty(errs)
    S.lblStatus.Text = sprintf('CANNOT START: %d problem(s), see below.', numel(errs));
    S.lblStatus.FontColor = [0.75 0 0];
    canStart = false;
elseif ~isempty(mism) && ~S.cbMis.Value
    S.lblStatus.Text = 'CANNOT START: the files do not match. Tick "Allow mismatched set" to compare them on purpose.';
    S.lblStatus.FontColor = [0.75 0 0];
    canStart = false;
elseif ~isempty(mism)
    S.lblStatus.Text = sprintf('INTENTIONAL COMPARISON: %d mismatch(es), listed below.', numel(mism));
    S.lblStatus.FontColor = [0.80 0.45 0];
    canStart = true;
else
    E = [sel{:}];
    S.lblStatus.Text = sprintf('MATCHED SET: %s, %g kHz faults, %g hp, %.3f in, OR at %s.', ...
        localPosLabel(pos), E(2).fs/1000, E(1).loadHp, E(2).faultSize, ...
        localClockText(E(4).clockPos));
    S.lblStatus.FontColor = [0 0.45 0];
    canStart = true;
end

L{end+1} = '';
for k = 1:numel(errs),  L{end+1} = ['ERROR     ' errs{k}];  end %#ok<AGROW>
for k = 1:numel(mism),  L{end+1} = ['MISMATCH  ' mism{k}];  end %#ok<AGROW>
for k = 1:numel(notes), L{end+1} = ['NOTE      ' notes{k}]; end %#ok<AGROW>
L{end+1} = sprintf(['NOTE      Analysis rate %g kHz for all four. Analysis window %.1f to ' ...
           '%.1f s. Normal exists only at 48 kHz in this dataset.'], fsAna/1000, ...
           cfg.segmentStartTime, cfg.segmentStartTime + cfg.segmentDuration);
if S.skipped > 0
    L{end+1} = sprintf(['NOTE      %d file(s) not listed: condition, position or channel ' ...
               'could not be confirmed.'], S.skipped);
end
if S.tooShort > 0
    L{end+1} = sprintf('NOTE      %d file(s) not listed: shorter than the %.2f s needed.', ...
               S.tooShort, minSec);
end

S.txtInfo.Value = L;
if canStart, S.btnStart.Enable = 'on'; else, S.btnStart.Enable = 'off'; end
fig.UserData = S;
end


function localUIStart(fig)
S = fig.UserData;
if any(cellfun(@isempty, S.sel)) || strcmp(S.btnStart.Enable,'off'), return; end
S.chosen = S.sel;
fig.UserData = S;
uiresume(fig);
end


function localUICancel(fig)
S = fig.UserData;
S.chosen = {};
fig.UserData = S;
uiresume(fig);
end


%% ============================================================
% Section 12: Dataset Catalogue
% ============================================================

function [lib, skipped, tooShort] = localScanDataset(root, cfg, dlg)
% Scan the dataset and keep only usable recordings.
lib = localEmptyEntry(); lib(:) = [];
skipped = 0; tooShort = 0;

files = dir(fullfile(root,'**','*.mat'));
if ~isempty(files), files = files(~[files.isdir]); end
n = numel(files);
if n == 0, return; end
if ~isempty(dlg) && isvalid(dlg), dlg.Indeterminate = 'off'; end

minSec = cfg.segmentStartTime + cfg.segmentDuration + cfg.tailGuardSec;
for k = 1:n
    if ~isempty(dlg) && isvalid(dlg) && (mod(k,5) == 0 || k == n)
        dlg.Value   = k/n;
        dlg.Message = sprintf('Checking recording %d of %d', k, n);
    end
    e = localClassifyFile(fullfile(files(k).folder, files(k).name), cfg, root, false);
    if isempty(e.condition) || isempty(e.bearingEnd) || ~isempty(e.note) ...
            || ~(e.okDE || e.okFE)
        skipped = skipped + 1;
        continue;
    end
    if e.okDE && e.nDE/e.fs < minSec, e.okDE = false; end
    if e.okFE && e.nFE/e.fs < minSec, e.okFE = false; end
    if ~(e.okDE || e.okFE)
        tooShort = tooShort + 1;
        continue;
    end
    lib(end+1) = e; %#ok<AGROW>
end
end


function e = localClassifyFile(fullPath, cfg, root, forceHeader)
% Condition, position and rate from the folder names; channels from the
% file header.

if nargin < 4, forceHeader = false; end
e = localEmptyEntry();
[folder, base, ext] = fileparts(fullPath);
e.fullPath = fullPath;
e.fileName = [base ext];
e.relPath  = e.fileName;
if ~isempty(root) && startsWith(folder, root)
    e.relPath = regexprep(extractAfter(fullPath, numel(root)), '^[\\/]+', '');
end

parts = regexp(e.relPath,'[\\/]','split');
dirs  = parts(1:end-1);

% sampling rate and bearing position from the documented folder names
for k = 1:size(cfg.folderInfo,1)
    if any(strcmpi(dirs, cfg.folderInfo{k,1}))
        e.fs         = cfg.folderInfo{k,2};
        e.bearingEnd = cfg.folderInfo{k,3};
        e.fsSource   = cfg.folderInfo{k,4};
        break;
    end
end

% condition from the folder names, then from the file name
for k = 1:numel(dirs)
    switch upper(dirs{k})
        case {'B','BALL'},                    e.condition = 'Ball';
        case {'IR','INNERRACE','INNER_RACE'}, e.condition = 'InnerRace';
        case {'OR','OUTERRACE','OUTER_RACE'}, e.condition = 'OuterRace';
        case {'NORMAL','N'},                  e.condition = 'Normal';
    end
end
if isempty(e.condition)
    t = regexpi(base,'(?:^|[_\-])(IR|OR|B|Normal)(?:[_\-]|$)','tokens','once');
    if ~isempty(t)
        switch upper(t{1})
            case 'B',      e.condition = 'Ball';
            case 'IR',     e.condition = 'InnerRace';
            case 'OR',     e.condition = 'OuterRace';
            case 'NORMAL', e.condition = 'Normal';
        end
    end
end

% defect size in inches, outer race clock position, motor load, file number
for k = 1:numel(dirs)
    t = regexp(dirs{k},'^0*(\d{3})$','tokens','once');
    if ~isempty(t), e.faultSize = str2double(t{1})/1000; end
    t = regexp(dirs{k},'@(\d{1,2})','tokens','once');
    if ~isempty(t), e.clockPos = t{1}; end
end
t = regexp(base,'@(\d{1,2})','tokens','once');
if ~isempty(t), e.clockPos = t{1}; end
t = regexp(base,'_(\d)$','tokens','once');
if ~isempty(t), e.loadHp = str2double(t{1}); end
t = regexp(base,'^(\d+)','tokens','once');
if ~isempty(t), e.fileNumber = str2double(t{1}); end

% read the header only once the folder names are understood
if ~forceHeader && (isempty(e.condition) || isempty(e.bearingEnd)), return; end
try
    info = whos('-file', fullPath);
catch ME
    e.note = sprintf('The file header could not be read. %s', ME.message);
    return;
end
[e.okDE, e.varDE, e.nDE] = localPickChannelVar(info,'DE',e.fileNumber,cfg);
[e.okFE, e.varFE, e.nFE] = localPickChannelVar(info,'FE',e.fileNumber,cfg);
e.hasRpm = ~isempty(info) && any(~cellfun(@isempty, regexp({info.name},'^X\d+RPM$','once')));
end


function [ok, name, nSamp] = localPickChannelVar(info, channel, fileNumber, cfg)
% Same rules as localLoadSignal.
ok = false; name = ''; nSamp = 0;
pat = sprintf('^X(\\d+)_%s_time$', channel);
candName = {}; candID = []; candN = [];
for k = 1:numel(info)
    t = regexp(info(k).name, pat, 'tokens','once');
    if isempty(t) || ~ismember(info(k).class, {'double','single'}), continue; end
    sz = info(k).size;
    if numel(sz) == 2 && min(sz) == 1 && max(sz) >= cfg.minSignalLength
        candName{end+1} = info(k).name;     %#ok<AGROW>
        candID(end+1)   = str2double(t{1}); %#ok<AGROW>
        candN(end+1)    = max(sz);          %#ok<AGROW>
    end
end
if isempty(candName), return; end
if numel(candName) == 1
    pick = 1;
else
    pick = find(candID == fileNumber, 1);
    if isempty(pick), return; end   % ambiguous, so it is not offered
end
ok = true; name = candName{pick}; nSamp = candN(pick);
end


function why = localWhyNotUsable(e, wantCond, pos, condName, cfg)
% Reason a hand-picked file is rejected.
why = '';
if isempty(e.condition)
    why = sprintf(['%s\n\nThe bearing condition could not be identified from the folder ' ...
        'names. Choose a file from a Normal, B, IR or OR folder inside the dataset.'], e.fileName);
elseif ~strcmp(e.condition, wantCond)
    why = sprintf('%s\n\nThis is a %s recording, not %s.', e.fileName, e.condition, condName);
elseif isempty(e.bearingEnd) || isnan(e.fs)
    why = sprintf(['%s\n\nThe sampling rate and the bearing position could not be read ' ...
        'from the folder name, so this file cannot be used safely.'], e.fileName);
elseif ~strcmp(e.condition,'Normal') && ~strcmp(e.bearingEnd, pos)
    why = sprintf(['%s\n\nThis is a %s recording. All three faults must come from the ' ...
        'selected position (%s), because the two bearings have different geometries ' ...
        'and different fault frequencies.'], e.fileName, ...
        localPosLabel(e.bearingEnd), localPosLabel(pos));
elseif ~isempty(e.note)
    why = sprintf('%s\n\n%s', e.fileName, e.note);
elseif ~e.(localChanField(pos))
    why = sprintf('%s\n\nThis file has no usable %s channel.', e.fileName, localChanName(pos));
else
    minSec = cfg.segmentStartTime + cfg.segmentDuration + cfg.tailGuardSec;
    if strcmp(pos,'fan'), nS = e.nFE; else, nS = e.nDE; end
    if nS/e.fs < minSec
        why = sprintf(['%s\n\nThis recording is only %.2f s long. The analysis window ' ...
            'needs at least %.2f s.'], e.fileName, nS/e.fs, minSec);
    end
end
end


function localSetDropdown(dd, items, data, complete, want)
% Fill a filter list, keeping the wanted value if it is available.
if isempty(items)
    set(dd,'Items',{'(none)'},'ItemsData',{''});
    dd.Value = ''; dd.Enable = 'off';
    return;
end
set(dd,'Items',items,'ItemsData',data);
dd.Enable = 'on';
k = find(strcmp(data, want), 1);
if isempty(k), k = find(complete, 1); end
if isempty(k), k = 1; end
dd.Value = data{k};
end


function [txt, complete] = localLevelText(base, has, names)
% e.g. "1 hp" or "0.028 in (no OR)"
complete = all(has);
if complete
    txt = base;
else
    txt = sprintf('%s (no %s)', base, strjoin(names(~has), ', '));
end
end


function s = localClockText(c)
if isempty(c),                s = '-';
elseif strcmp(c, 'unknown'),  s = 'unknown';
else,                         s = sprintf('%s o''clock', c);
end
end


function n = localClockOrder(c)
% 6 o'clock first (usual reference), then 3 and 12
switch c
    case '6',  n = 1;
    case '3',  n = 2;
    case '12', n = 3;
    otherwise, n = 9;
end
end


function ck = localClockList(pool)
ck = {pool.clockPos};
ck(cellfun(@isempty, ck)) = {'unknown'};
end


function pool = localSortPool(pool)
% Sort by rate, load, size, clock, file number.
if numel(pool) < 2, return; end
key = [[pool.fs]', [pool.loadHp]', [pool.faultSize]', ...
       cellfun(@(c) localClockOrder(c), localClockList(pool))', [pool.fileNumber]'];
key(isnan(key)) = inf;
[~, o] = sortrows(key);
pool = pool(o);
end


function d = localFilterDiffs(S, e, c)
% Differences between a file and the filters of its row.
d = {};
L = str2double(S.ddLoad.Value);
if e.loadHp ~= L, d{end+1} = sprintf('load %g hp, filter %g hp', e.loadHp, L); end
if c == 1, return; end
rate = str2double(S.ddRate.Value);
sz   = str2double(S.ddSize.Value);
if e.fs ~= rate, d{end+1} = sprintf('rate %g kHz, filter %g kHz', e.fs/1000, rate/1000); end
if ~(abs(e.faultSize - sz) < 1e-9)
    d{end+1} = sprintf('size %.3f in, filter %.3f in', e.faultSize, sz);
end
if c == 4
    ck = e.clockPos; if isempty(ck), ck = 'unknown'; end
    if ~strcmp(ck, S.ddClock.Value)
        d{end+1} = sprintf('OR at %s, filter %s', localClockText(ck), localClockText(S.ddClock.Value));
    end
end
end


function [rpm, src, S] = localEntryRpm(S, e)
% Cached RPM lookup for the summary table.
key = e.fullPath;
if isKey(S.rpmCache, key)
    v = S.rpmCache(key); rpm = v{1}; src = v{2};
    return;
end
[rpm, src] = localRpmForRecord(e.fullPath, e.loadHp, e.fileNumber, S.cfg);
S.rpmCache(key) = {rpm, src};
end


function [rpm, src] = localRpmForRecord(fullPath, loadHp, fileNumber, cfg)
% RPM stored in the file, otherwise the nominal speed for the load.
% NaN if neither is available.
rpm = NaN; src = 'no RPM, load unknown';
try
    info = whos('-file', fullPath);
catch
    info = [];
end
names = {}; ids = [];
for k = 1:numel(info)
    t = regexp(info(k).name, '^X(\d+)RPM$', 'tokens', 'once');
    if ~isempty(t) && isequal(info(k).size, [1 1])
        names{end+1} = info(k).name;     %#ok<AGROW>
        ids(end+1)   = str2double(t{1}); %#ok<AGROW>
    end
end
if ~isempty(names)
    pick = find(ids == fileNumber, 1);
    if isempty(pick), pick = 1; end
    tmp = load(fullPath, names{pick});
    v = double(tmp.(names{pick}));
    if isscalar(v) && isfinite(v) && v > 0
        rpm = v; src = 'measured';
        return;
    end
end
if ~isnan(loadHp) && loadHp >= 0 && mod(loadHp,1) == 0 && loadHp < numel(cfg.nominalRpm)
    rpm = cfg.nominalRpm(loadHp + 1);
    src = 'nominal';
end
end


function [s, detail] = localEntryText(e)
bits = {};
if ~isnan(e.faultSize),  bits{end+1} = sprintf('%.3f in', e.faultSize); end
if ~isempty(e.clockPos), bits{end+1} = sprintf('%s o''clock', e.clockPos); end
if ~isnan(e.loadHp),     bits{end+1} = sprintf('%g hp', e.loadHp); end
bits{end+1} = sprintf('%g kHz', e.fs/1000);
detail = strjoin(bits, ', ');
s = sprintf('%-16s  %s', e.fileName, detail);
end


function e = localEmptyEntry()
e = struct('fullPath','','fileName','','relPath','','condition','','bearingEnd','', ...
           'fs',NaN,'fsSource','','faultSize',NaN,'loadHp',NaN,'clockPos','', ...
           'fileNumber',NaN,'okDE',false,'okFE',false,'varDE','','varFE','', ...
           'nDE',0,'nFE',0,'hasRpm',false,'note','');
end


function f = localChanField(pos)
if strcmp(pos,'fan'), f = 'okFE'; else, f = 'okDE'; end
end


function s = localChanName(pos)
if strcmp(pos,'fan'), s = 'FE'; else, s = 'DE'; end
end


function s = localPosLabel(pos)
switch pos
    case 'drive',    s = 'Drive End';
    case 'fan',      s = 'Fan End';
    case 'baseline', s = 'baseline';
    otherwise,       s = pos;
end
end


%% ============================================================
% Section 13: Signal Loading
% ============================================================

function ctx = localResolveContext(records, cfg)
% Sampling rate, bearing position and sensor channel of the selected set.
% Mixing drive end and fan end faults is rejected.

n = numel(records);
ctx.fs = zeros(n,1);
ctx.fsSource = cell(n,1);
ends = cell(n,1);

for c = 1:n
    parts = regexp(records(c).fullPath, '[\\/]', 'split');
    ctx.fs(c) = NaN; ends{c} = '';
    for k = 1:size(cfg.folderInfo,1)
        if any(strcmpi(parts, cfg.folderInfo{k,1}))
            ctx.fs(c)       = cfg.folderInfo{k,2};
            ends{c}         = cfg.folderInfo{k,3};
            ctx.fsSource{c} = cfg.folderInfo{k,4};
            break;
        end
    end
    if isnan(ctx.fs(c))
        error('main:NoFs','Sampling rate of %s is not known from its folder.', records(c).fullPath);
    end
end

% Bearing position from the fault recordings
faultEnds = ends(2:end);
known = unique(faultEnds(~cellfun(@isempty, faultEnds) & ~strcmpi(faultEnds,'baseline')));
if numel(known) > 1
    error('main:MixedBearings', ...
        ['The fault recordings come from different bearing positions (%s). The two ' ...
         'bearings have different geometries and different fault frequencies, so a ' ...
         'four condition comparison would not be valid. Choose all three faults from ' ...
         'the same position.'], strjoin(known', ' and '));
elseif isempty(known)
    error('main:NoBearing','The bearing position of the fault recordings is not known.');
else
    ctx.bearingEnd = known{1};
end

% Sensor channel of the tested bearing
if strcmp(ctx.bearingEnd,'fan'), ctx.channel = 'FE'; else, ctx.channel = 'DE'; end
end


function S = localLoadSignal(rec, channel, fs, fsSource, cfg)
% Load one channel. X<number>_<channel>_time is found in the header;
% ties are broken by the file number.

if ~isfile(rec.fullPath)
    error('main:FileMissing','File not found:\n  %s', rec.fullPath);
end
[~, baseName, ext] = fileparts(rec.fullPath);

S = struct('label',rec.label,'shortName',rec.shortName,'fullPath',rec.fullPath, ...
           'fileName',[baseName ext],'channel',channel,'fs',fs,'fsSource',fsSource, ...
           'warnings',{{}});

try
    info = whos('-file', rec.fullPath);
catch ME
    error('main:HeaderReadFailed','Could not read:\n  %s\n%s', rec.fullPath, ME.message);
end

tok = regexp(baseName,'^(\d+)','tokens','once');
if isempty(tok), fileNumber = NaN; else, fileNumber = str2double(tok{1}); end

% Only long real vectors (rejects stray Nx2 arrays in a few files).
pat = sprintf('^X(\\d+)_%s_time$', channel);
candName = {}; candID = [];
for k = 1:numel(info)
    t = regexp(info(k).name, pat, 'tokens','once');
    if isempty(t) || ~ismember(info(k).class, {'double','single'}), continue; end
    sz = info(k).size;
    if numel(sz) == 2 && min(sz) == 1 && max(sz) >= cfg.minSignalLength
        candName{end+1} = info(k).name;     %#ok<AGROW>
        candID(end+1)   = str2double(t{1}); %#ok<AGROW>
    end
end
if isempty(candName)
    error('main:NoChannel', ...
        ['No "%s" channel in:\n  %s\nVariables present: %s\nThis recording cannot be ' ...
         'used with the others, which are read on the %s channel.'], ...
        channel, rec.fullPath, strjoin({info.name},', '), channel);
end

if numel(candName) == 1
    chosen = 1;
else
    chosen = find(candID == fileNumber, 1);
    if isempty(chosen)
        error('main:AmbiguousChannel', ...
            'File holds %d "%s" signals and none matches the file number %d:\n  %s', ...
            numel(candName), channel, fileNumber, rec.fullPath);
    end
    S.warnings{end+1} = sprintf('File holds %d %s signals, selected %s by file number.', ...
                                numel(candName), channel, candName{chosen});
end

S.varName  = candName{chosen};
tmp        = load(rec.fullPath, S.varName);
S.signal   = double(tmp.(S.varName));
S.signal   = S.signal(:);
S.nSamples = numel(S.signal);
S.duration = S.nSamples / S.fs;
if any(~isfinite(S.signal))
    error('main:BadSamples','%s contains Inf or NaN samples.', S.fileName);
end

% Motor speed
rpmName = {}; rpmID = [];
for k = 1:numel(info)
    t = regexp(info(k).name,'^X(\d+)RPM$','tokens','once');
    if ~isempty(t) && isequal(info(k).size,[1 1])
        rpmName{end+1} = info(k).name;      %#ok<AGROW>
        rpmID(end+1)   = str2double(t{1});  %#ok<AGROW>
    end
end
S.rpm = NaN;
if isempty(rpmName)
    S.warnings{end+1} = 'No RPM variable in this file.';
else
    pick = find(rpmID == candID(chosen), 1);
    if isempty(pick), pick = find(rpmID == fileNumber, 1); end
    if isempty(pick), pick = 1; end
    tmpR  = load(rec.fullPath, rpmName{pick});
    S.rpm = double(tmpR.(rpmName{pick}));
end
end


function P = localPrepareSignal(S, targetFs, cfg)
% Resample to the common rate (resample includes anti-aliasing) and cut
% the analysis segment.

P = struct();
for f = {'label','shortName','varName','channel','rpm','fsSource','fileName'}
    if isfield(S, f{1}), P.(f{1}) = S.(f{1}); end
end
P.nativeFs      = S.fs;
P.nativeSamples = S.nSamples;

if S.fs == targetFs
    x = S.signal;
    P.resampled    = false;
    P.resampleNote = sprintf('already at %d Hz', targetFs);
else
    [pNum, qDen]   = rat(targetFs / S.fs);
    x              = resample(S.signal, pNum, qDen);
    P.resampled    = true;
    P.resampleNote = sprintf('resample(x,%d,%d): %d Hz to %d Hz', pNum, qDen, S.fs, targetFs);
end

P.fs          = targetFs;
P.fullSignal  = x;
P.fullSamples = numel(x);

iStart = round(cfg.segmentStartTime*targetFs) + 1;
nSeg   = round(cfg.segmentDuration*targetFs);
iEnd   = iStart + nSeg - 1;
if iEnd > numel(x)
    error('main:SegmentTooLong', ...
        ['%s gives only %d samples at %d Hz (%.2f s), but the analysis window runs ' ...
         'from %.2f to %.2f s. Choose a longer recording or reduce ' ...
         'cfg.segmentStartTime and cfg.segmentDuration.'], ...
        P.fileName, numel(x), targetFs, numel(x)/targetFs, ...
        cfg.segmentStartTime, cfg.segmentStartTime+cfg.segmentDuration);
end

P.segment       = x(iStart:iEnd);
P.segStartIndex = iStart;
P.segEndIndex   = iEnd;
P.segSamples    = nSeg;
P.t             = ((iStart:iEnd)' - 1)/targetFs;
end


function B = localBearingFrequencies(rpm, endName)
% CWRU bearing fault frequencies: published multipliers times shaft speed.
% They appear as impact repetition rates, read from the envelope in Task 7.

switch lower(endName)
    case 'fan'
        B.model = 'SKF 6203-2RS JEM';
        m = struct('BPFO',3.0530,'BPFI',4.9469,'BSF',1.9874,'FTF',0.3817);
    otherwise
        B.model = 'SKF 6205-2RS JEM';
        m = struct('BPFO',3.5848,'BPFI',5.4152,'BSF',2.3568,'FTF',0.3983);
end

B.position = lower(endName);
B.source   = 'CWRU Bearing Data Centre published multipliers';
B.rpm      = rpm;
B.shaftHz  = rpm/60;
B.mult     = m;
B.BPFO = m.BPFO * B.shaftHz;   % ball passes a point on the fixed outer race
B.BPFI = m.BPFI * B.shaftHz;   % ball passes a point on the rotating inner race
B.BSF  = m.BSF  * B.shaftHz;   % a rolling element spinning about its own axis
B.FTF  = m.FTF  * B.shaftHz;   % the cage
B.BSF2 = 2 * B.BSF;            % a ball defect strikes a race twice per spin
end


%% ============================================================
% Section 14: Signal Analysis and Filter Functions
% ============================================================

function R = localSpectrum(x, fs, nFFT, windowType)
% Single-sided amplitude spectrum and PSD. Amplitude is corrected for the
% window's coherent gain; the mean is removed first.

if nargin < 4 || isempty(windowType), windowType = 'hann';   end
if nargin < 3 || isempty(nFFT),       nFFT       = numel(x); end

x    = x(:) - mean(x(:));
nFFT = floor(nFFT);
if nFFT > numel(x)
    error('main:SpectrumTooShort','nFFT = %d but the signal has %d samples.', nFFT, numel(x));
end

switch lower(windowType)
    case 'hann', w = hann(nFFT,'periodic');
    case 'rect', w = ones(nFFT,1);
    otherwise,   error('main:BadWindow','windowType must be hann or rect.');
end
coherentGain = sum(w);
powerGain    = sum(w.^2);

nBlocks = floor(numel(x)/nFFT);
nHalf   = floor(nFFT/2) + 1;
accAmp  = zeros(nHalf,1); accPsd = zeros(nHalf,1); accW = 0;
for b = 1:nBlocks
    seg    = x((b-1)*nFFT+1 : b*nFFT);
    Xh     = fft(seg .* w);
    Xh     = Xh(1:nHalf);
    accAmp = accAmp + abs(Xh)/coherentGain;
    accPsd = accPsd + abs(Xh).^2/(fs*powerGain);
    accW   = accW + sum(seg.^2 .* w.^2)/powerGain;
end
amp = accAmp/nBlocks;
psd = accPsd/nBlocks;

% Double every bin except DC (and Nyquist for even nFFT).
if mod(nFFT,2) == 0, dbl = 2:nHalf-1; else, dbl = 2:nHalf; end
amp(dbl) = 2*amp(dbl);
psd(dbl) = 2*psd(dbl);

R.df          = fs/nFFT;
R.f           = (0:nHalf-1)'*R.df;
R.amp         = amp;
R.ampdB       = 20*log10(amp + eps);
R.psd         = psd;
R.nFFT        = nFFT;
R.nBlocks     = nBlocks;
R.fs          = fs;
R.rmsFromPsd  = sqrt(sum(psd)*R.df);
R.rmsWeighted = sqrt(accW/nBlocks);
R.rmsFromTime = sqrt(mean(x(1:nBlocks*nFFT).^2));
end


function F = localDesignFIR(method, fspec)
% FIR bandpass checked against the spec. The estimated order is raised by
% 2 until the measured response passes; an even order gives Type I linear
% phase with an integer group delay of order/2.

fcuts = [fspec.fStop1 fspec.fPass1 fspec.fPass2 fspec.fStop2];
mags  = [0 1 0];
devs  = [fspec.devStop fspec.devPass fspec.devStop];

switch lower(method)
    case 'window'
        [nEst, Wn, beta, ftype] = kaiserord(fcuts, mags, devs, fspec.fs);
        nEst = nEst + mod(nEst,2);
        n = nEst;
        for it = 1:40
            F = localPackFIR(fir1(n, Wn, ftype, kaiser(n+1,beta),'noscale'), n, 'window (Kaiser)');
            F.meas = localMeasure(F, fspec);
            if F.meas.meetsSpec, break; end
            n = n + 2;
        end
    case 'equiripple'
        [nEst, fo, ao, w] = firpmord(fcuts, mags, devs, fspec.fs);
        nEst = nEst + mod(nEst,2);
        n = nEst;
        for it = 1:40
            F = localPackFIR(firpm(n, fo, ao, w), n, 'equiripple (Parks McClellan)');
            F.meas = localMeasure(F, fspec);
            if F.meas.meetsSpec, break; end
            n = n + 2;
        end
    otherwise
        error('main:BadFirMethod','method must be window or equiripple.');
end

F.estimatedOrder = nEst;
F.iterations     = it;
if ~F.meas.meetsSpec
    warning('main:FirSpecNotMet','%s fails the spec at order %d.', F.method, F.order);
end
fprintf('  %-30s order %3d (est %3d, %d try) ripple %.3f dB, atten %.1f dB, delay %.1f  [%s]\n', ...
        F.method, F.order, F.estimatedOrder, F.iterations, F.meas.passRippleDb, ...
        F.meas.stopAttenDb, F.meas.groupDelaySamples, localPassWord(F.meas.meetsSpec));
end


function F = localPackFIR(b, n, methodName)
% Standard filter structure for an FIR design.
F.kind              = 'fir';
F.b                 = b(:).';
F.a                 = 1;
F.order             = n;
F.nTaps             = n + 1;
F.method            = methodName;
F.type              = methodName;
F.groupDelaySamples = n/2;        % exact for Type I linear phase
end


function F = localDesignIIR(type, fspec)
% IIR bandpass checked against the same spec. The bandpass order is twice
% the prototype order; designed as zpk and converted to second order
% sections for numerical stability.

Wp = [fspec.wPass1 fspec.wPass2];
Ws = [fspec.wStop1 fspec.wStop2];

switch lower(type)
    case 'butterworth'
        [nEst, Wn] = buttord(Wp, Ws, fspec.Rp, fspec.Rs);
        name = 'Butterworth';      designFcn = @(n) butter(n, Wn, 'bandpass');
    case 'chebyshev1'
        [nEst, Wn] = cheb1ord(Wp, Ws, fspec.Rp, fspec.Rs);
        name = 'Chebyshev Type I'; designFcn = @(n) cheby1(n, fspec.Rp, Wn, 'bandpass');
    case 'elliptic'
        [nEst, Wn] = ellipord(Wp, Ws, fspec.Rp, fspec.Rs);
        name = 'Elliptic';         designFcn = @(n) ellip(n, fspec.Rp, fspec.Rs, Wn, 'bandpass');
    otherwise
        error('main:BadIirType','type must be butterworth, chebyshev1 or elliptic.');
end

n = nEst;
for it = 1:10
    [z, p, k] = designFcn(n);
    [sos, g]  = zp2sos(z, p, k);
    F = struct('kind','iir','type',name,'method',name,'sos',sos,'g',g, ...
               'z',z,'p',p,'k',k,'protoOrder',n,'order',2*n, ...
               'nSections',size(sos,1),'Wn',Wn);
    F.meas = localMeasure(F, fspec);
    if F.meas.meetsSpec && F.meas.isStable, break; end
    n = n + 1;
end

F.estimatedProtoOrder = nEst;
F.iterations          = it;
if ~F.meas.meetsSpec
    warning('main:IirSpecNotMet','%s fails the spec at prototype order %d.', name, n);
end
if ~F.meas.isStable
    warning('main:IirUnstable','%s has a pole at radius %.6f.', name, F.meas.maxPoleRadius);
end
fprintf('  %-18s proto %2d, order %2d, %2d sections, ripple %.3f dB, atten %.1f dB, pole %.4f  [%s]\n', ...
        name, F.protoOrder, F.order, F.nSections, F.meas.passRippleDb, F.meas.stopAttenDb, ...
        F.meas.maxPoleRadius, localPassWord(F.meas.meetsSpec && F.meas.isStable));
end


function M = localMeasure(filt, fspec)
% Measured response; pass or fail is decided on the measurement.

nPoints = 8192;
switch filt.kind
    case 'fir'
        [H, f] = freqz(filt.b, filt.a, nPoints, fspec.fs);
        gd     = grpdelay(filt.b, filt.a, nPoints, fspec.fs);
    case 'iir'
        [H, f] = freqz(filt.sos, nPoints, fspec.fs);
        H      = H * filt.g;                % include the overall gain
        gd     = grpdelay(filt.sos, nPoints, fspec.fs);
    otherwise
        error('main:BadFilterKind','filt.kind must be fir or iir.');
end
Hdb = 20*log10(abs(H) + eps);

inPass         = f >= fspec.fPass1 & f <= fspec.fPass2;
M.passMaxDb    = max(Hdb(inPass));
M.passMinDb    = min(Hdb(inPass));
M.passRippleDb = M.passMaxDb - M.passMinDb;
% Small tolerance (0.01 dB ripple, 0.1 dB attenuation) so a tiny
% frequency-grid overshoot does not inflate the order.
M.meetsPass    = M.passRippleDb <= fspec.Rp + 0.01;

% Attenuation measured relative to the passband gain.
inStop        = f <= fspec.fStop1 | f >= fspec.fStop2;
M.stopWorstDb = max(Hdb(inStop));
M.stopAttenDb = M.passMaxDb - M.stopWorstDb;
M.meetsStop   = M.stopAttenDb >= fspec.Rs - 0.1;
M.meetsSpec   = M.meetsPass && M.meetsStop;

% Flat group delay keeps pulse shape.
M.groupDelaySamples       = mean(gd(inPass));
M.groupDelaySpreadSamples = max(gd(inPass)) - min(gd(inPass));
M.groupDelayMs            = 1000*M.groupDelaySamples/fspec.fs;

switch filt.kind
    case 'fir'
        M.maxPoleRadius       = 0;
        M.isStable            = true;          % no feedback, always stable
        M.multipliesPerSample = numel(filt.b);
    case 'iir'
        p = [];
        for k = 1:size(filt.sos,1)
            p = [p; roots(filt.sos(k,4:6))]; %#ok<AGROW>
        end
        M.poles               = p;
        M.maxPoleRadius       = max(abs(p));
        M.isStable            = M.maxPoleRadius < 1;
        M.multipliesPerSample = 5*size(filt.sos,1) + 1;
end

M.f = f; M.H = H; M.Hdb = Hdb; M.gd = gd;
M.phaseDeg = unwrap(angle(H))*180/pi;
end


function [y, info] = localApplyFilter(x, filt, mode)
% zerophase : filtfilt, no delay or phase distortion
% causal    : one forward pass; the integer FIR delay is removed
% causal_raw: one forward pass, delay kept

if nargin < 3 || isempty(mode), mode = 'zerophase'; end
x    = x(:);
info = struct('mode',mode,'kind',filt.kind,'shift',0);

switch lower(mode)
    case 'zerophase'
        switch filt.kind
            case 'fir', y = filtfilt(filt.b, filt.a, x);
            case 'iir', y = filtfilt(filt.sos, filt.g, x);
        end
        info.note = 'filtfilt, no delay';

    case {'causal','causal_raw'}
        switch filt.kind
            case 'fir'
                y = filter(filt.b, filt.a, x);
            case 'iir'
                % filter() does not accept SOS, so use sosfilt and the gain.
                y = filt.g * sosfilt(filt.sos, x);
        end
        if strcmpi(mode,'causal') && strcmpi(filt.kind,'fir')
            d = filt.groupDelaySamples;
            if mod(d,1) ~= 0
                error('main:NonIntegerDelay','FIR group delay must be a whole number of samples.');
            end
            y          = [y(d+1:end); zeros(d,1)];
            info.shift = d;
            info.note  = sprintf('filter, %d sample delay removed', d);
        else
            info.note = 'filter, delay left in place';
        end

    otherwise
        error('main:BadFilterMode','mode must be zerophase, causal or causal_raw.');
end
end


function [y, yFull, info] = localFilterSegment(P, filt, mode)
% Filter the whole record, then cut the window, so start-up transients
% do not appear in Peak and Crest Factor.

if nargin < 3 || isempty(mode), mode = 'zerophase'; end

xFull         = P.fullSignal - mean(P.fullSignal);
[yFull, info] = localApplyFilter(xFull, filt, mode);
i1 = P.segStartIndex;
i2 = P.segEndIndex;
if i2 > numel(yFull)
    error('main:FilteredTooShort','Filtered record has %d samples, window ends at %d.', ...
          numel(yFull), i2);
end
y                = yFull(i1:i2);
info.guardBefore = i1 - 1;
info.guardAfter  = numel(yFull) - i2;
end


function [v, F] = localFeatures(x)
% v = [RMS Variance Kurtosis Peak CrestFactor], mean removed first.
% Written out directly, so no Statistics Toolbox is needed.
% Kurtosis = m4/m2^2 (Gaussian 3), Crest Factor = Peak/RMS.

x = double(x(:));
N = numel(x);
if N < 2,             error('main:FeaturesTooShort','Need at least 2 samples.'); end
if any(~isfinite(x)), error('main:FeaturesNotFinite','Signal contains Inf or NaN.'); end

x  = x - mean(x);
mu = mean(x);
m2 = sum((x-mu).^2)/N;
m4 = sum((x-mu).^4)/N;

F.RMS            = sqrt(sum(x.^2)/N);
F.Variance       = sum((x-mu).^2)/(N-1);
F.Kurtosis       = m4/(m2^2);
F.Peak           = max(abs(x));
F.CrestFactor    = F.Peak/F.RMS;
F.ExcessKurtosis = F.Kurtosis - 3;
F.nSamples       = N;

v = [F.RMS, F.Variance, F.Kurtosis, F.Peak, F.CrestFactor];
end


function W = localWindowFeatures(y, winLen, hop, guard)
% Features of each window along a filtered record.
starts = (guard+1) : hop : (numel(y) - guard - winLen + 1);
W = zeros(numel(starts), 5);
for w = 1:numel(starts)
    W(w,:) = localFeatures(y(starts(w) : starts(w)+winLen-1));
end
end


function S = localImpulseSpread(filt, fs)
% Energy spread and skew of the impulse response: near zero skew for a
% linear phase FIR, positive for an IIR.

nImp = 4096;
switch filt.kind
    case 'fir', h = impz(filt.b, filt.a, nImp);
    case 'iir', h = filt.g * impz(filt.sos, nImp);
end
h = h(:);
n = (0:numel(h)-1)';
e = h.^2; e = e/sum(e);

centre = sum(n .* e);
spread = sqrt(sum((n-centre).^2 .* e));
cum = cumsum(e);
i5  = find(cum >= 0.05, 1, 'first');
i95 = find(cum >= 0.95, 1, 'first');

S.centreSamples  = centre;
S.centreMs       = 1000*centre/fs;
S.spreadSamples  = spread;
S.spreadMs       = 1000*spread/fs;
S.skew           = sum((n-centre).^3 .* e)/(spread^3);
S.width90Samples = i95 - i5;
S.width90Ms      = 1000*(i95-i5)/fs;
iTail            = find(abs(h) > max(abs(h))*1e-3, 1, 'last');
S.settleSamples  = iTail;
S.settleMs       = 1000*iTail/fs;
S.h              = h;
end


function D = localPhaseDistortion(x, filt)
% Phase distortion: causal output, best aligned by cross correlation,
% against the ideal zero-phase reference yRef = ifft(fft(x).*|H|).

trim = 1000;
x = x(:);
N = numel(x);

switch filt.kind
    case 'fir', H = freqz(filt.b, filt.a, N, 'whole');
    case 'iir', H = filt.g * freqz(filt.sos, N, 'whole');
end
yRef = ifft(fft(x) .* abs(H), 'symmetric');
yCau = localApplyFilter(x, filt, 'causal_raw');

[r, lags]  = xcorr(yCau, yRef, 400);
[~, iBest] = max(r);
bestLag    = lags(iBest);
if bestLag >= 0
    yAligned = [yCau(bestLag+1:end); zeros(bestLag,1)];
else
    yAligned = [zeros(-bestLag,1); yCau(1:end+bestLag)];
end

% Trim ends affected by start-up and the shift.
idx = (trim+1) : (N-trim);
a = yAligned(idx);
b = yRef(idx);
c = corrcoef(a, b);

D.bestLag      = bestLag;
D.nrmse        = norm(a-b)/norm(b);
D.nrmsePercent = 100*D.nrmse;
D.correlation  = c(1,2);
end


function env = localEnvelope(y)
% Envelope (Hilbert magnitude): keeps the impact pattern, removes the
% resonance carrier.
y = y(:) - mean(y);
if ~isempty(which('hilbert'))
    env = abs(hilbert(y));
else
    env = y.^2;
end
end


function R = localFaultRate(y, fs, fMin, fMax)
% Impact repetition rate from the envelope autocorrelation. The earliest
% strong peak is used, because the tallest can be a multiple of the period
% when the impacts are amplitude modulated.

strongFraction = 0.40;   % a peak must reach this fraction of the tallest
minPeak        = 0.15;   % below this, no repetition is claimed

env = localEnvelope(y);
env = env - mean(env);
lagMin = round(fs/fMax);
lagMax = round(fs/fMin);

[acf, lags] = xcorr(env, lagMax, 'coeff');
keep = lags >= 0;
acf  = acf(keep);
lags = lags(keep);

idxBand = find(lags >= lagMin & lags <= lagMax);
isPeak  = false(size(acf));
isPeak(2:end-1) = acf(2:end-1) > acf(1:end-2) & acf(2:end-1) > acf(3:end);
pkIdx = idxBand(isPeak(idxBand));

R = struct('lags',lags,'acf',acf,'lagMin',lagMin,'lagMax',lagMax);

if isempty(pkIdx)
    [pk, iRel] = max(acf(idxBand));
    chosen = idxBand(iRel);
    R.freq = fs/lags(chosen); R.freqTallest = R.freq;
    R.peakValue = pk; R.tallestValue = pk; R.tallestLag = lags(chosen);
    R.isClear = false; R.harmonicOf = 1;
    R.periodMs = 1000*lags(chosen)/fs;
    return;
end

[tallVal, iTall] = max(acf(pkIdx));
tallLag   = lags(pkIdx(iTall));
strongIdx = pkIdx(acf(pkIdx) >= strongFraction*tallVal);
firstLag  = lags(strongIdx(1));

R.freq         = fs/firstLag;
R.periodMs     = 1000*firstLag/fs;
R.peakValue    = acf(strongIdx(1));
R.freqTallest  = fs/tallLag;
R.tallestLag   = tallLag;
R.tallestValue = tallVal;
R.harmonicOf   = round(tallLag/firstLag);   % above 1 means the tallest misled
R.isClear      = tallVal >= minPeak;
end


function s = localMatchRate(fHz, isClear, theoryHz, theoryShort)
% Name the closest predicted rate, also testing 2x and 0.5x.

mults = [1 2 0.5];
forms = {'%s, %.1f%% off', '2x %s, %.1f%% off', 'half %s, %.1f%% off'};

if isClear, pre = ''; else, pre = 'weak, '; end
bestRel = 0.08; s = [pre 'no match'];
for k = 1:numel(mults)
    target   = theoryHz*mults(k);
    [err, i] = min(abs(target - fHz));
    rel      = err/target(i);
    if rel < bestRel
        bestRel = rel;
        s = [pre sprintf(forms{k}, theoryShort{i}, 100*rel)];
    end
end
end


function [best, P] = localIdentifyRate(S, theoryHz, minProm)
% Prominence at each predicted rate and at its first harmonic.

if nargin < 3 || isempty(minProm), minProm = 3; end
n = numel(theoryHz);
P = repmat(struct('f0',NaN,'fFound',NaN,'amp',0,'prom',0,'harm',0,'score',0), 1, n);
for m = 1:n
    p1 = localRatePeak(S, theoryHz(m));
    p2 = localRatePeak(S, 2*theoryHz(m));
    P(m).f0     = theoryHz(m);
    P(m).fFound = p1.fFound;
    P(m).amp    = p1.amp;
    P(m).prom   = p1.prom;
    P(m).harm   = p2.prom;
    P(m).score  = p1.prom + 0.5*max(0, p2.prom - 1);
end
[~, i]       = max([P.score]);
best         = P(i);
best.index   = i;
best.isClear = best.prom >= minProm;
end


function p = localRatePeak(S, f0)
% Tallest peak within 3 % of f0 and its ratio to the nearby background.
p = struct('fFound',NaN,'amp',0,'prom',0);
if ~isfinite(f0) || f0 <= 0, return; end
tol = max(0.03*f0, 3*S.df);
if f0 + 10*tol > S.f(end), return; end
win = abs(S.f - f0) <= tol;
bg  = abs(S.f - f0) <= 10*tol & ~win & S.f > 0;
if ~any(win) || ~any(bg), return; end
fw = S.f(win); aw = S.amp(win);
[p.amp, i] = max(aw);
p.fFound   = fw(i);
base = median(S.amp(bg));
if base > 0, p.prom = p.amp/base; end
end


%% ============================================================
% Section 15: Printing and Figures
% ============================================================

function localPrintFeatures(prep, M, featNames)
fprintf('  %-22s', 'Condition');
for j = 1:numel(featNames), fprintf('%13s', featNames{j}); end
fprintf('\n');
for c = 1:numel(prep)
    fprintf('  %-22s', prep{c}.label);
    for j = 1:numel(featNames), fprintf('%13.5f', M(c,j)); end
    fprintf('\n');
end
end


function fh = localFeatureBars(M, featNames, prep, cfg, headline)
% One panel per feature, since their scales differ widely.
nCond = numel(prep);
fh = figure('Color','w','Position',[60 30 1100 700]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for j = 1:numel(featNames)
    ax = nexttile;
    hb = bar(M(:,j),'FaceColor','flat');
    hb.CData = cfg.conditionColors(1:nCond,:);
    set(ax,'XTickLabel',localShortNames(prep));
    xtickangle(25); grid on; title(featNames{j}); set(ax,'FontSize',cfg.fontSize-1);
end
nexttile; axis off;
text(0.02,0.6,{'RMS and Variance measure','ENERGY.','', ...
     'Kurtosis and Crest Factor','measure SHAPE, how spiky.','', ...
     'Peak is the single largest','excursion.'}, ...
     'FontSize',cfg.fontSize-1,'VerticalAlignment','middle');
title(tl, headline,'FontSize',cfg.fontSize+1,'FontWeight','bold');
end


function localDrawMask(fspec)
% Spec mask: a passing response stays out of the shaded regions.
red = [0.85 0.33 0.10]; yTop = 10; yBot = -90;
patch([0 fspec.fStop1 fspec.fStop1 0],[-fspec.Rs -fspec.Rs yTop yTop], red, ...
      'FaceAlpha',0.13,'EdgeColor',red,'LineStyle','--','DisplayName','Forbidden by the spec');
patch([fspec.fStop2 fspec.nyquist fspec.nyquist fspec.fStop2], ...
      [-fspec.Rs -fspec.Rs yTop yTop], red, ...
      'FaceAlpha',0.13,'EdgeColor',red,'LineStyle','--','HandleVisibility','off');
patch([fspec.fPass1 fspec.fPass2 fspec.fPass2 fspec.fPass1], ...
      [-fspec.Rp -fspec.Rp yBot yBot], red, ...
      'FaceAlpha',0.13,'EdgeColor',red,'LineStyle','--','HandleVisibility','off');
end


function localShadePassband(fspec)
yl = ylim;
patch([fspec.fPass1 fspec.fPass2 fspec.fPass2 fspec.fPass1],[yl(1) yl(1) yl(2) yl(2)], ...
      [0.9 0.9 0.5],'FaceAlpha',0.25,'EdgeColor','none','HandleVisibility','off');
ylim(yl);
end


function localSaveFig(fig, cfg, name)
% Hide the axes toolbar so exportgraphics does not warn.
axAll = findall(fig,'Type','axes');
for k = 1:numel(axAll)
    if isprop(axAll(k),'Toolbar') && ~isempty(axAll(k).Toolbar)
        axAll(k).Toolbar.Visible = 'off';
    end
end
exportgraphics(fig, fullfile(cfg.figureFolder,[name '.png']),'Resolution',cfg.figureResolution);
end


function names = localShortNames(prep)
names = cellfun(@(p) p.shortName, prep,'UniformOutput',false);
end


function w = localPassWord(ok)
if ok, w = 'PASS'; else, w = 'CHECK'; end
end


function w = localYesNo(ok)
if ok, w = 'yes'; else, w = 'NO, see warnings'; end
end


function w = localStableWord(F)
if strcmp(F.kind,'fir')
    w = 'always';
elseif F.meas.isStable
    w = 'yes';
else
    w = 'NO';
end
end


function L = localDone(L, name, tSec)
e = toc(tSec);
L(end+1,:) = {name, e};
fprintf('  [OK] %.2f s\n\n', e);
end