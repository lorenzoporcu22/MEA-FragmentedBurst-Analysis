%% MAIN_PIPELINE.M
% Automated phenotypic analysis pipeline for 12-electrode MEA recordings.
% Compares Control vs. Pathological (Condition X) neuronal cultures across three tiers:
%   1. General Spiking Activity (MFR, ISI)
%   2. Burst & Network Burst (NB) Dynamics
%   3. Intra-Burst Firing Structure (Peak-and-Valley Fragmentation)
%
% Author: Lorenzo Porcu

clear; clc; close all;

%% 1. CONFIGURATION & FOLDER SETUP
% Define paths to the data folders
ctrl.folder  = 'Data/Control';
patho.folder = 'Data/Condition_X';

% Group display names and color palette
ctrl.name  = 'Control';
patho.name = 'Condition X';
colors.ctrl  = [0.2 0.4 0.8]; % Blue
colors.patho = [0.8 0.2 0.2]; % Red

% Create output directories if they do not exist
imgDir = 'images';
resDir = 'results';
if ~exist(imgDir, 'dir'), mkdir(imgDir); end
if ~exist(resDir, 'dir'), mkdir(resDir); end

% Analysis parameters
fs = 12500;              % Sampling frequency (Hz)
minActiveRate = 0.1;     % Minimum firing rate (Hz) to consider an electrode active
ifrBinSize = 0.010;      % Bin size (10 ms) for Population IFR
ifrSmoothSigma = 0.020;  % Gaussian smoothing kernel sigma (20 ms)

%% 2. DATA LOADING & PREPROCESSING
fprintf('--- Loading MEA Data ---\n');
ctrl  = loadGroupData(ctrl, fs, minActiveRate);
patho = loadGroupData(patho, fs, minActiveRate);

%% 3. TIER 1 & TIER 2: GENERAL ACTIVITY & NETWORK BURST METRICS
fprintf('\n--- Computing Spiking & Network Burst Metrics ---\n');
ctrl  = computeWellMetrics(ctrl, ifrBinSize, ifrSmoothSigma);
patho = computeWellMetrics(patho, ifrBinSize, ifrSmoothSigma);

% Statistical comparison & plotting for key metrics
metricsToPlot = {
    'mfr',        'Mean Firing Rate (Hz)',          'MFR_Comparison.png';
    'isi_cv',     'ISI Coefficient of Variation',   'ISI_CV_Comparison.png';
    'nb_rate',    'Network Burst Rate (NB/min)',    'NB_Rate_Comparison.png';
    'nb_dur',     'Network Burst Duration (s)',     'NB_Duration_Comparison.png';
    'nb_spikes',  'Spikes per Network Burst',       'NB_Spikes_Comparison.png'
};

fprintf('\n--- Statistical Summary (Wilcoxon Rank-Sum Test) ---\n');
for m = 1:size(metricsToPlot, 1)
    field   = metricsToPlot{m, 1};
    yLbl    = metricsToPlot{m, 2};
    outFile = fullfile(imgDir, metricsToPlot{m, 3});
    
    compareAndPlot(ctrl.metrics.(field), patho.metrics.(field), ...
        yLbl, yLbl, ctrl.name, patho.name, colors, outFile);
end

%% 4. RASTER PLOTS & POPULATION IFR VISUALIZATION
fprintf('\n--- Generating Raster & Population IFR Figures ---\n');
nWells = length(patho.wells);
for w = 1:nWells
    fig = figure('Color', 'w', 'Position', [100, 100, 900, 550], 'Visible', 'off');
    
    % Top subplot: Spike Raster
    subplot(2, 1, 1);
    hold on;
    spikesCell = patho.spikes{w};
    for ch = 1:length(spikesCell)
        spk = spikesCell{ch};
        if ~isempty(spk)
            plot(spk, ch * ones(size(spk)), '.', 'Color', [0.15 0.15 0.15], 'MarkerSize', 4);
        end
    end
    ylabel('Electrode #', 'FontWeight', 'bold');
    title(sprintf('%s - Well %d: Raster & Population IFR', patho.name, patho.wells{w}), 'FontSize', 12);
    ylim([0.5, max(1.5, length(spikesCell) + 0.5)]);
    xlim([0, patho.duration(w)]);
    set(gca, 'Box', 'off');
    
    % Bottom subplot: Smoothed Population IFR & Detected Network Bursts
    subplot(2, 1, 2);
    hold on;
    tVec = patho.ifrTime{w};
    ifrVec = patho.ifr{w};
    plot(tVec, ifrVec, 'Color', colors.patho, 'LineWidth', 1.2);
    
    % Highlight Network Bursts
    nbMat = patho.bursts{w};
    for b = 1:size(nbMat, 1)
        xPatch = [nbMat(b, 1), nbMat(b, 2), nbMat(b, 2), nbMat(b, 1)];
        yPatch = [0, 0, max(ifrVec)*1.05, max(ifrVec)*1.05];
        patch(xPatch, yPatch, [0.9 0.7 0.7], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    end
    xlabel('Time (s)', 'FontWeight', 'bold');
    ylabel('Population IFR (Hz)', 'FontWeight', 'bold');
    xlim([0, patho.duration(w)]);
    grid on;
    set(gca, 'Box', 'off');
    
    % Save Raster and IFR figures
    figName = sprintf('Raster_IFR_%s_Well_%d.png', strrep(patho.name, ' ', '_'), patho.wells{w});
    exportgraphics(fig, fullfile(imgDir, figName), 'Resolution', 300);
    close(fig);
end
fprintf('Successfully saved %d Raster/IFR pairs in the "images" folder.\n', nWells);

%% 5. TIER 3: INTRA-BURST FIRING STRUCTURE (FRAGMENTATION ANALYSIS)
fprintf('\n--- Starting Intra-Burst Fragmentation Analysis ---\n');

% Select a representative pathological well for detailed intra-burst inspection
targetWellIdx = 1; % Well 8 by default
sampleSpikes = patho.spikes{targetWellIdx};
sampleBursts = patho.bursts{targetWellIdx};

ctrl  = computeFragmentationMetrics(ctrl);
patho = computeFragmentationMetrics(patho);

compareAndPlot(ctrl.metrics.frag_index, patho.metrics.frag_index, ...
    'Intra-Burst Fragmentation Index (Peaks/NB)', 'Peaks per Network Burst', ...
    ctrl.name, patho.name, colors, fullfile(imgDir, 'Fragmentation_Comparison.png'));

% Save summary table to CSV
summaryTable = buildSummaryTable(ctrl, patho);
writetable(summaryTable, fullfile(resDir, 'Phenotypic_Summary_Metrics.csv'));
fprintf('\nPipeline completed successfully. Results saved in "%s" and "%s".\n', imgDir, resDir);


%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================

function group = loadGroupData(group, fs, minActiveRate)
    wellDirs = dir(fullfile(group.folder, 'Well*'));
    wellDirs = wellDirs([wellDirs.isdir]);
    
    nW = length(wellDirs);
    group.wells    = cell(nW, 1);
    group.spikes   = cell(nW, 1);
    group.duration = zeros(nW, 1);
    
    for w = 1:nW
        wName = wellDirs(w).name;
        wNum  = sscanf(wName, 'Well_%d');
        if isempty(wNum), wNum = w; end
        group.wells{w} = wNum;
        
        matFiles = dir(fullfile(group.folder, wName, '*.mat'));
        nCh = length(matFiles);
        chSpikes = cell(nCh, 1);
        maxT = 0;
        activeCount = 0;
        
        for c = 1:nCh
            data = load(fullfile(group.folder, wName, matFiles(c).name));
            if isfield(data, 'spikeTimes')
                spk = data.spikeTimes(:);
            elseif isfield(data, 'ts')
                spk = data.ts(:) / fs;
            else
                fNames = fieldnames(data);
                spk = data.(fNames{1})(:);
            end
            
            if ~isempty(spk)
                maxT = max(maxT, max(spk));
            end
            chSpikes{c} = spk;
        end
        
        if maxT == 0, maxT = 300; end % Default 5-min recording fallback
        group.duration(w) = maxT;
        
        % Filter active electrodes
        for c = 1:nCh
            if (length(chSpikes{c}) / maxT) >= minActiveRate
                activeCount = activeCount + 1;
            else
                chSpikes{c} = [];
            end
        end
        
        group.spikes{w} = chSpikes;
        fprintf('[%s] Well %d: %d/%d active electrodes (Duration: %.1f s)\n', ...
            group.name, wNum, activeCount, nCh, maxT);
    end
end

function group = computeWellMetrics(group, binSize, smoothSigma)
    nW = length(group.wells);
    group.metrics.mfr       = nan(nW, 1);
    group.metrics.isi_cv    = nan(nW, 1);
    group.metrics.nb_rate   = nan(nW, 1);
    group.metrics.nb_dur    = nan(nW, 1);
    group.metrics.nb_spikes = nan(nW, 1);
    
    group.ifr     = cell(nW, 1);
    group.ifrTime = cell(nW, 1);
    group.bursts  = cell(nW, 1);
    
    for w = 1:nW
        chSpikes = group.spikes{w};
        dur = group.duration(w);
        
        activeMask = ~cellfun(@isempty, chSpikes);
        activeSpikes = chSpikes(activeMask);
        nActive = length(activeSpikes);
        
        if nActive == 0
            continue;
        end
        
        % Tier 1: MFR and ISI CV across active electrodes
        chMFR = zeros(nActive, 1);
        chCV  = nan(nActive, 1);
        for c = 1:nActive
            spk = sort(activeSpikes{c});
            chMFR(c) = length(spk) / dur;
            if length(spk) > 2
                isi = diff(spk);
                chCV(c) = std(isi) / mean(isi);
            end
        end
        group.metrics.mfr(w)    = mean(chMFR, 'omitnan');
        group.metrics.isi_cv(w) = mean(chCV, 'omitnan');
        
        % Population IFR computation
        allSpk = sort(vertcat(activeSpikes{:}));
        edges = 0:binSize:dur;
        counts = histcounts(allSpk, edges);
        rawIFR = counts / (binSize * nActive); % Hz per active electrode
        
        % Gaussian smoothing
        winSamples = max(1, round(smoothSigma / binSize));
        ifrSmooth = smoothdata(rawIFR, 'gaussian', winSamples * 5);
        tVec = edges(1:end-1) + binSize / 2;
        
        group.ifr{w}     = ifrSmooth;
        group.ifrTime{w} = tVec;
        
        % Tier 2: Network Burst (NB) detection via adaptive threshold
        thresh = mean(ifrSmooth) + 2.5 * std(ifrSmooth);
        above = ifrSmooth > thresh;
        dAbove = diff([0, above, 0]);
        starts = find(dAbove == 1);
        ends   = find(dAbove == -1) - 1;
        
        nbMat = [];
        nbSpkCounts = [];
        for b = 1:length(starts)
            tStart = tVec(starts(b));
            tEnd   = tVec(ends(b));
            if (tEnd - tStart) >= 0.05 % Minimum NB duration 50 ms
                nSpkInNB = sum(allSpk >= tStart & allSpk <= tEnd);
                if nSpkInNB >= 10
                    nbMat = [nbMat; tStart, tEnd]; %#ok<AGROW>
                    nbSpkCounts = [nbSpkCounts; nSpkInNB]; %#ok<AGROW>
                end
            end
        end
        
        group.bursts{w} = nbMat;
        if ~isempty(nbMat)
            group.metrics.nb_rate(w)   = size(nbMat, 1) / (dur / 60);
            group.metrics.nb_dur(w)    = mean(nbMat(:, 2) - nbMat(:, 1));
            group.metrics.nb_spikes(w) = mean(nbSpkCounts);
        else
            group.metrics.nb_rate(w) = 0;
        end
    end
end

function group = computeFragmentationMetrics(group)
    nW = length(group.wells);
    group.metrics.frag_index = nan(nW, 1);
    
    for w = 1:nW
        nbMat  = group.bursts{w};
        tVec   = group.ifrTime{w};
        ifrVec = group.ifr{w};
        
        if isempty(nbMat) || isempty(ifrVec)
            continue;
        end
        
        peaksPerNB = zeros(size(nbMat, 1), 1);
        for b = 1:size(nbMat, 1)
            idx = tVec >= nbMat(b, 1) & tVec <= nbMat(b, 2);
            seg = ifrVec(idx);
            if length(seg) >= 3
                minProm = 0.20 * max(seg);
                pks = findpeaks(seg, 'MinPeakProminence', minProm);
                peaksPerNB(b) = max(1, length(pks));
            else
                peaksPerNB(b) = 1;
            end
        end
        group.metrics.frag_index(w) = mean(peaksPerNB);
    end
end

function compareAndPlot(dataCtrl, dataPatho, metricName, yLabelStr, ctrlName, pathoName, colors, savePath)
    % Remove NaN values for statistical analysis
    cValid = dataCtrl(~isnan(dataCtrl));
    pValid = dataPatho(~isnan(dataPatho));
    
    % Non-parametric statistical test (Wilcoxon rank-sum / Mann-Whitney U)
    if ~isempty(cValid) && ~isempty(pValid)
        pVal = ranksum(cValid, pValid);
    else
        pVal = NaN;
    end
    
    fprintf('%s -> %s: %.3f ± %.3f | %s: %.3f ± %.3f (p = %.4f)\n', ...
        metricName, ctrlName, mean(cValid), std(cValid), pathoName, mean(pValid), std(pValid), pVal);
    
    % Create Boxplot + Jittered Scatter Plot
    fig = figure('Color', 'w', 'Position', [200, 200, 450, 500], 'Visible', 'off');
    hold on;
    
    % Prepare grouped data for boxplot
    allData = [cValid(:); pValid(:)];
    groups  = [ones(length(cValid), 1); 2 * ones(length(pValid), 1)];
    
    boxplot(allData, groups, 'Labels', {ctrlName, pathoName}, 'Widths', 0.4, 'Symbol', '');
    
    % Color the boxes
    h = findobj(gca, 'Tag', 'Box');
    if length(h) >= 2
        patch(get(h(2), 'XData'), get(h(2), 'YData'), colors.ctrl, 'FaceAlpha', 0.3, 'EdgeColor', colors.ctrl, 'LineWidth', 1.5);
        patch(get(h(1), 'XData'), get(h(1), 'YData'), colors.patho, 'FaceAlpha', 0.3, 'EdgeColor', colors.patho, 'LineWidth', 1.5);
    end
    
    % Overlay individual well data points with horizontal jitter
    jitterAmount = 0.08;
    xCtrl  = 1 + (rand(size(cValid)) - 0.5) * 2 * jitterAmount;
    xPatho = 2 + (rand(size(pValid)) - 0.5) * 2 * jitterAmount;
    
    scatter(xCtrl, cValid, 50, colors.ctrl, 'filled', 'MarkerEdgeColor', 'k');
    scatter(xPatho, pValid, 50, colors.patho, 'filled', 'MarkerEdgeColor', 'k');
    
    % Formatting and statistical annotation
    ylabel(yLabelStr, 'FontSize', 11, 'FontWeight', 'bold');
    title(sprintf('%s\n(p = %.4f)', metricName, pVal), 'FontSize', 12);
    grid on;
    set(gca, 'FontSize', 10, 'Box', 'off');
    
    % Save figure
    exportgraphics(fig, savePath, 'Resolution', 300);
    close(fig);
end

function tbl = buildSummaryTable(ctrl, patho)
    groupCol = [repmat({ctrl.name}, length(ctrl.wells), 1); repmat({patho.name}, length(patho.wells), 1)];
    wellCol  = [cell2mat(ctrl.wells); cell2mat(patho.wells)];
    mfrCol   = [ctrl.metrics.mfr; patho.metrics.mfr];
    cvCol    = [ctrl.metrics.isi_cv; patho.metrics.isi_cv];
    nbRate   = [ctrl.metrics.nb_rate; patho.metrics.nb_rate];
    nbDur    = [ctrl.metrics.nb_dur; patho.metrics.nb_dur];
    nbSpk    = [ctrl.metrics.nb_spikes; patho.metrics.nb_spikes];
    fragCol  = [ctrl.metrics.frag_index; patho.metrics.frag_index];
    
    tbl = table(groupCol, wellCol, mfrCol, cvCol, nbRate, nbDur, nbSpk, fragCol, ...
        'VariableNames', {'Group', 'Well', 'MFR_Hz', 'ISI_CV', 'NB_Rate_min', 'NB_Duration_s', 'NB_Spikes', 'Fragmentation_Index'});
end
