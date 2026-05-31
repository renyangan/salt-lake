%% MGWR_ClimateDecoupling_SaltLake.m
% -------------------------------------------------------------------------
%
% Selected climate factors

% Key output for manuscript revision
%   MGWR_marginalImpactSensitivity_std.tif
% -------------------------------------------------------------------------

clear; clc;

%% ===================== 1. User configuration ===========================
cfg = struct();

% Core files. Put this script in the same folder as these files, or use
% absolute paths.
cfg.impactFile  = 'Impact.tif';
cfg.eco2000File = 'ecology_health1.tif';
cfg.eco2020File = 'ecology_health2.tif';

% Climate-factor folders supplied by the user.
cfg.extremeDir = '';
cfg.bioDir     = '';

% Extreme-climate year. Only files whose LAST four-digit year token equals
% this year are used, e.g. dataset_CDD_1950_2025_CDD_2025.tif.
cfg.extremeYear = 2025;

% Output folder.
cfg.outDir = fullfile(pwd, 'MGWR_outputs');

% Domain definition. Recommended default is 'finite': the model domain is the
% finite-value area of Impact.tif intersected with finite ecological-change
% pixels. Use 'positive' only if Impact > threshold is truly the intended
% mining-influence mask.
cfg.impactDomainMode = 'finite';  % 'finite', 'positive', or 'threshold'
cfg.impactThreshold  = 0;

% Minimum required modeling pixels after all alignment and filling.
cfg.minValidPixels = 200;

% Resampling and CRS handling.
cfg.resampleContinuousMethod = 'linear';     % 'linear' or 'nearest'
cfg.retryNearestIfNoOverlap  = true;
cfg.allowProjectedGeographicTransform = true;

% Last-resort fallback. Keep false for strict geospatial analysis. Set true
% only when the rasters have already been pre-cropped to the same area but
% have missing/incorrect GeoTIFF georeferencing metadata.
cfg.allowIndexResizeFallback = false;

% Climate gaps. This fills small NoData gaps inside the Impact-defined domain
% using nearest finite climate pixels after alignment. It will not fabricate a
% variable if it has zero overlap with the Impact domain.
cfg.fillClimateGapsWithinDomain = true;
cfg.minClimateOverlapFraction   = 0.001;  % at least 0.1% overlap before filling

% Standardization. Recommended for MGWR stability and comparability.
cfg.standardizePredictors = true;
cfg.standardizeResponse   = true;

% Reviewer-response interaction terms: Impact x extreme climate.
cfg.includeInteractions = true;
cfg.interactionVars = {'CDD','WSDI','RX5day','Dry_hot','R95p','warm_heavyrain','FD'};

% Collinearity diagnosis. Selected variables are kept by default; VIF is
% reported. Set applyVIF=true only if you want automatic high-VIF removal.
cfg.applyVIF = false;
cfg.maxVIF   = 15;
cfg.forceKeepVars = {'Impact'};

% MGWR calibration sampling. Full-resolution MGWR is computationally costly;
% calibration points are spatially stratified from valid pixels.
cfg.maxCalibrationPoints = 8000;
cfg.randomSeed = 20260527;

% MGWR bandwidth and iteration settings.
cfg.maxMGWRIter = 5;
cfg.tolerance   = 1e-3;
cfg.reselectBandwidthEachIter = true;
cfg.maxBandwidthK = 3000;
cfg.bandwidthCandidates = [];  % empty = automatic candidate sequence
cfg.kernel = 'bisquare';       % 'bisquare' or 'gaussian'
cfg.ridge  = 1e-6;

% Prediction/output settings.
cfg.queryBatchSize = 6000;
cfg.outputAllBetas = true;
cfg.noDataValue = -9999;
cfg.extraNoDataValues = [-32768, 32767, 32768, 65535];

% Stop after alignment only. Useful for checking Raster_alignment_diagnostics.csv.
cfg.stopAfterAlignment = false;

if ~exist(cfg.outDir, 'dir'); mkdir(cfg.outDir); end
rng(cfg.randomSeed);

%% ===================== 2. Variable specification =======================
varSpecs = [ ...
    makeSpec('BIO1',  'bio',     '(^|[^a-z0-9])bio[_-]?0?1([^a-z0-9]|$)|annual[_ -]?mean[_ -]?temperature'), ...
    makeSpec('BIO4',  'bio',     '(^|[^a-z0-9])bio[_-]?0?4([^a-z0-9]|$)|temperature[_ -]?seasonality'), ...
    makeSpec('BIO6',  'bio',     '(^|[^a-z0-9])bio[_-]?0?6([^a-z0-9]|$)|min[_ -]?temperature[_ -]?of[_ -]?coldest[_ -]?month'), ...
    makeSpec('BIO12', 'bio',     '(^|[^a-z0-9])bio[_-]?0?12([^a-z0-9]|$)|annual[_ -]?precipitation'), ...
    makeSpec('BIO15', 'bio',     '(^|[^a-z0-9])bio[_-]?0?15([^a-z0-9]|$)|precipitation[_ -]?seasonality'), ...
    makeSpec('BIO17', 'bio',     '(^|[^a-z0-9])bio[_-]?0?17([^a-z0-9]|$)|precipitation[_ -]?of[_ -]?driest[_ -]?quarter'), ...
    makeSpec('BIO18', 'bio',     '(^|[^a-z0-9])bio[_-]?0?18([^a-z0-9]|$)|precipitation[_ -]?of[_ -]?warmest[_ -]?quarter'), ...
    makeSpec('CDD',   'extreme', '(^|[^a-z0-9])cdd([^a-z0-9]|$)|consecutive[_ -]?dry[_ -]?days'), ...
    makeSpec('WSDI',  'extreme', '(^|[^a-z0-9])wsdi([^a-z0-9]|$)|warm[_ -]?spell[_ -]?duration'), ...
    makeSpec('RX5day','extreme', 'rx5[_ -]?day|rx5day|maximum[_ -]?5[_ -]?day[_ -]?precipitation'), ...
    makeSpec('Dry_hot','extreme','dry[_ -]?hot|dryhot|compound[_ -]?dry[_ -]?hot'), ...
    makeSpec('R95p',  'extreme', '(^|[^a-z0-9])r95p([^a-z0-9]|$)|very[_ -]?wet'), ...
    makeSpec('warm_heavyrain','extreme','warm[_ -]?heavyrain|warm[_ -]?heavy[_ -]?rain'), ...
    makeSpec('FD',    'extreme', '(^|[^a-z0-9])fd([^a-z0-9]|$)|frost[_ -]?days') ...
];

%% ===================== 3. Read Impact and ecological health ============
fprintf('\n[1/8] Reading target grid and ecological health rasters...\n');
[Impact, Rtarget, infoTarget] = readRasterAny(cfg.impactFile, cfg);
Impact = reduceRasterBands(Impact, cfg.impactFile, cfg, []);
Impact = cleanRaster(Impact, cfg);
targetSize = size(Impact);

Eco2000 = readAndAlignSingleRaster(cfg.eco2000File, Rtarget, infoTarget, targetSize, cfg, 'EcoHealth2000', []);
Eco2020 = readAndAlignSingleRaster(cfg.eco2020File, Rtarget, infoTarget, targetSize, cfg, 'EcoHealth2020', []);
DeltaEco = Eco2020 - Eco2000;

switch lower(cfg.impactDomainMode)
    case 'finite'
        baseMask = isfinite(Impact) & isfinite(DeltaEco);
    case 'positive'
        baseMask = isfinite(Impact) & isfinite(DeltaEco) & Impact > 0;
    case 'threshold'
        baseMask = isfinite(Impact) & isfinite(DeltaEco) & Impact > cfg.impactThreshold;
    otherwise
        error('Unsupported cfg.impactDomainMode: %s', cfg.impactDomainMode);
end

fprintf('  Impact finite pixels: %d\n', nnz(isfinite(Impact)));
fprintf('  DeltaEco finite pixels: %d\n', nnz(isfinite(DeltaEco)));
fprintf('  Initial modeling-domain pixels after Impact/Eco intersection: %d\n', nnz(baseMask));

if nnz(baseMask) < cfg.minValidPixels
    error(['Too few pixels after Impact/Eco intersection (%d). ', ...
           'Check ecological-health rasters and cfg.impactDomainMode.'], nnz(baseMask));
end

if std(Impact(baseMask), 0, 'omitnan') == 0
    warning('Impact values have zero variance in the modeling domain. The Impact coefficient will not be interpretable.');
end

writeRasterLike(fullfile(cfg.outDir, 'DeltaEco_2020_minus_2000.tif'), DeltaEco, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'Impact_aligned_targetGrid.tif'), Impact, Rtarget, infoTarget, cfg);

%% ===================== 4. Read and align climate factors ===============
fprintf('\n[2/8] Reading, selecting and aligning climate factors...\n');
climateNames = cell(numel(varSpecs),1);
climateStack = nan([targetSize, numel(varSpecs)], 'single');
sourceLog = strings(numel(varSpecs),1);
AlignDiag = table();

for v = 1:numel(varSpecs)
    spec = varSpecs(v);
    if strcmpi(spec.group, 'bio')
        rootDir = cfg.bioDir;
        targetYear = [];
    else
        rootDir = cfg.extremeDir;
        targetYear = cfg.extremeYear;
    end

    fprintf('  - Loading %-16s from %s\n', spec.name, rootDir);
    [Araw, Rsrc, infoSrc, usedFiles] = loadClimateVariable(rootDir, spec, cfg, targetYear);
    Araw = cleanRaster(Araw, cfg);

    [Aalign, d] = resampleToTargetGrid(Araw, Rsrc, infoSrc, Rtarget, infoTarget, targetSize, ...
        cfg.resampleContinuousMethod, cfg, spec.name);
    Aalign = cleanRaster(Aalign, cfg);

    nBase = nnz(baseMask);
    nOverlapBeforeFill = nnz(baseMask & isfinite(Aalign));
    fracBeforeFill = nOverlapBeforeFill / max(nBase, 1);
    nOverlapAfterFill = nOverlapBeforeFill;

    if nOverlapBeforeFill == 0
        msg = sprintf(['Climate variable %s has zero valid overlap with the Impact/Eco domain after alignment.\n', ...
                       'See Raster_alignment_diagnostics.csv. Likely causes: CRS mismatch without EPSG code, wrong file selected, ', ...
                       'or non-overlapping raster extent.'], spec.name);
        AlignDiag = appendAlignmentDiagnostic(AlignDiag, spec, usedFiles, Araw, d, Aalign, nOverlapBeforeFill, fracBeforeFill, nOverlapAfterFill);
        writetable(AlignDiag, fullfile(cfg.outDir, 'Raster_alignment_diagnostics.csv'));
        error(msg);
    end

    if fracBeforeFill < cfg.minClimateOverlapFraction
        msg = sprintf('Climate variable %s overlap is too small: %.4f%% of the modeling domain.', ...
            spec.name, 100*fracBeforeFill);
        AlignDiag = appendAlignmentDiagnostic(AlignDiag, spec, usedFiles, Araw, d, Aalign, nOverlapBeforeFill, fracBeforeFill, nOverlapAfterFill);
        writetable(AlignDiag, fullfile(cfg.outDir, 'Raster_alignment_diagnostics.csv'));
        error(msg);
    end

    if cfg.fillClimateGapsWithinDomain
        Aalign = fillRasterGapsNearest(Aalign, baseMask, cfg, spec.name);
    end

    nOverlapAfterFill = nnz(baseMask & isfinite(Aalign));
    climateStack(:,:,v) = single(Aalign);
    climateNames{v} = spec.name;
    sourceLog(v) = strjoin(string(usedFiles), '; ');

    writeRasterLike(fullfile(cfg.outDir, ['Aligned_' sanitizeName(spec.name) '.tif']), Aalign, Rtarget, infoTarget, cfg);
    AlignDiag = appendAlignmentDiagnostic(AlignDiag, spec, usedFiles, Araw, d, Aalign, nOverlapBeforeFill, fracBeforeFill, nOverlapAfterFill);

    fprintf('    overlap before fill: %d / %d (%.2f%%); after fill: %d / %d\n', ...
        nOverlapBeforeFill, nBase, 100*fracBeforeFill, nOverlapAfterFill, nBase);
end

Tsource = table(string(climateNames), sourceLog, 'VariableNames', {'Variable','SourceFiles'});
writetable(Tsource, fullfile(cfg.outDir, 'Climate_source_files.csv'));
writetable(AlignDiag, fullfile(cfg.outDir, 'Raster_alignment_diagnostics.csv'));

if cfg.stopAfterAlignment
    fprintf('\nStopped after alignment because cfg.stopAfterAlignment = true.\n');
    return;
end

%% ===================== 5. Build model matrix ===========================
fprintf('\n[3/8] Building MGWR design matrix...\n');
validMask = baseMask;
validCounts = zeros(numel(climateNames),1);
for v = 1:numel(climateNames)
    tmp = climateStack(:,:,v);
    validCounts(v) = nnz(validMask & isfinite(tmp));
    validMask = validMask & isfinite(tmp);
end

validIdx = find(validMask);
N = numel(validIdx);
if N < cfg.minValidPixels
    Tvalid = table(string(climateNames(:)), validCounts(:), 'VariableNames', {'Variable','ValidPixelsBeforeIntersect'});
    writetable(Tvalid, fullfile(cfg.outDir, 'Valid_pixel_counts_before_final_intersection.csv'));
    error(['Too few valid pixels after intersecting all predictors (%d). ', ...
           'Open Raster_alignment_diagnostics.csv and Valid_pixel_counts_before_final_intersection.csv.'], N);
end
fprintf('  Final valid modeling pixels: %d\n', N);

Yraw = DeltaEco(validMask);
baseNames = [{'Impact'}, climateNames(:)'];
Xraw = nan(N, numel(baseNames));
Xraw(:,1) = Impact(validMask);
for v = 1:numel(climateNames)
    tmp = climateStack(:,:,v);
    Xraw(:,v+1) = double(tmp(validMask));
end

% Standardize base predictors.
if cfg.standardizePredictors
    [XbaseZ, xMu, xSd] = standardizeMatrix(Xraw);
else
    XbaseZ = Xraw;
    xMu = zeros(1,size(Xraw,2));
    xSd = ones(1,size(Xraw,2));
end

% Response standardization.
if cfg.standardizeResponse
    yMu = mean(Yraw, 'omitnan');
    ySd = std(Yraw, 0, 'omitnan');
    if ySd == 0 || ~isfinite(ySd); ySd = 1; end
    Y = (Yraw - yMu) ./ ySd;
else
    yMu = 0;
    ySd = 1;
    Y = Yraw;
end

% Add interaction terms: standardized Impact x standardized extreme factors.
XmodelNoIntercept = XbaseZ;
modelNoInterceptNames = baseNames;
interactionInfo = struct('name',{},'climateName',{},'baseIndex',{},'prodMu',{},'prodSd',{});

if cfg.includeInteractions
    impactBaseIdx = find(strcmp(baseNames, 'Impact'), 1);
    for ii = 1:numel(cfg.interactionVars)
        cName = cfg.interactionVars{ii};
        cBaseIdx = find(strcmp(baseNames, cName), 1);
        if isempty(cBaseIdx)
            warning('Interaction variable %s not found; skipped.', cName);
            continue;
        end
        prodRaw = XbaseZ(:,impactBaseIdx) .* XbaseZ(:,cBaseIdx);
        prodMu = mean(prodRaw, 'omitnan');
        prodSd = std(prodRaw, 0, 'omitnan');
        if prodSd == 0 || ~isfinite(prodSd); prodSd = 1; end
        prodZ = (prodRaw - prodMu) ./ prodSd;
        termName = ['Impact_x_' cName];
        XmodelNoIntercept(:,end+1) = prodZ; %#ok<SAGROW>
        modelNoInterceptNames{end+1} = termName; %#ok<SAGROW>
        interactionInfo(end+1).name = termName; %#ok<SAGROW>
        interactionInfo(end).climateName = cName;
        interactionInfo(end).baseIndex = cBaseIdx;
        interactionInfo(end).prodMu = prodMu;
        interactionInfo(end).prodSd = prodSd;
    end
end

% VIF diagnostics and optional filtering.
vifValues = calcVIF(XmodelNoIntercept);
Tvif = table(string(modelNoInterceptNames(:)), vifValues(:), 'VariableNames', {'Variable','VIF'});
writetable(Tvif, fullfile(cfg.outDir, 'VIF_before_filtering.csv'));

if cfg.applyVIF
    [XmodelNoIntercept, modelNoInterceptNames, keptMask] = applyVIFFilter(XmodelNoIntercept, modelNoInterceptNames, cfg.forceKeepVars, cfg.maxVIF);
    fprintf('  VIF filtering retained %d variables.\n', numel(modelNoInterceptNames));
    keepInter = false(1,numel(interactionInfo));
    for k = 1:numel(interactionInfo)
        keepInter(k) = any(strcmp(modelNoInterceptNames, interactionInfo(k).name));
    end
    interactionInfo = interactionInfo(keepInter);
    Tvif2 = table(string(modelNoInterceptNames(:)), calcVIF(XmodelNoIntercept), 'VariableNames', {'Variable','VIF'});
    writetable(Tvif2, fullfile(cfg.outDir, 'VIF_after_filtering.csv'));
else
    keptMask = true(1,numel(modelNoInterceptNames)); %#ok<NASGU>
end

Xmodel = [ones(N,1), XmodelNoIntercept];
modelNames = [{'Intercept'}, modelNoInterceptNames];
P = size(Xmodel,2);
fprintf('  Model terms including intercept: %d\n', P);

%% ===================== 6. Coordinates and calibration sample ===========
fprintf('\n[4/8] Preparing coordinates and calibration sample...\n');
[validRows, validCols] = ind2sub(targetSize, validIdx);
[xWorld, yWorld, isGeoTarget] = cellCentersFromSubscripts(Rtarget, validRows, validCols);
coords = convertCoordsForDistance(xWorld, yWorld, isGeoTarget);

calLocalIdx = stratifiedSampleFromValidMask(validMask, cfg.maxCalibrationPoints, cfg.randomSeed);
[~, calPos] = ismember(calLocalIdx, validIdx);
calPos = calPos(calPos > 0);
calPos = unique(calPos, 'stable');

Xcal = Xmodel(calPos,:);
Ycal = Y(calPos);
coordsCal = coords(calPos,:);
fprintf('  Calibration points used for MGWR: %d\n', numel(calPos));

%% ===================== 7. Baseline diagnostics: OLS ====================
fprintf('\n[5/8] Fitting baseline OLS for comparison...\n');
ols = fitOLS(Ycal, Xcal, cfg.ridge);
Tols = table({'OLS_calibration'}, ols.R2, ols.AdjR2, ols.RMSE, ols.MAE, ...
    'VariableNames', {'Model','R2','AdjustedR2','RMSE','MAE'});
writetable(Tols, fullfile(cfg.outDir, 'OLS_diagnostics_calibration.csv'));

%% ===================== 8. Fit operational MGWR =========================
fprintf('\n[6/8] Fitting operational MGWR with variable-specific bandwidths...\n');
mgwr = fitMGWRBackfitting(Ycal, Xcal, coordsCal, modelNames, cfg);

Tbw = table(string(modelNames(:)), mgwr.bandwidthK(:), mgwr.bandwidthK(:)./numel(Ycal), mgwr.cvSSE(:), ...
    'VariableNames', {'Term','AdaptiveBandwidth_K','BandwidthFraction','LastCVSSE'});
writetable(Tbw, fullfile(cfg.outDir, 'MGWR_bandwidths.csv'));

Titer = struct2table(mgwr.iterHistory);
writetable(Titer, fullfile(cfg.outDir, 'MGWR_iteration_history.csv'));

%% ===================== 9. Predict coefficients on full Impact grid =====
fprintf('\n[7/8] Predicting MGWR coefficient surfaces on the full Impact domain...\n');
Bfull = zeros(N, P, 'single');
for j = 1:P
    fprintf('  - Coefficient surface %2d/%2d: %s, K=%d\n', j, P, modelNames{j}, mgwr.bandwidthK(j));
    Bfull(:,j) = single(predictUnivariateLocalCoeff(coords, coordsCal, Xcal(:,j), mgwr.partialResiduals(:,j), mgwr.bandwidthK(j), cfg));
end

Yhat = sum(double(Bfull) .* Xmodel, 2);
YhatRaw = yMu + ySd .* Yhat;
residualRaw = Yraw - YhatRaw;

fullDiagZ = modelMetrics(Y, Yhat, P);
fullDiagRaw = modelMetrics(Yraw, YhatRaw, P);

residRaster = nan(targetSize);
residRaster(validMask) = residualRaw;
residMoranI = calcMoran8(residRaster, validMask);

Tdiag = table({'MGWR_full_standardized'; 'MGWR_full_raw'}, ...
    [fullDiagZ.R2; fullDiagRaw.R2], [fullDiagZ.AdjR2; fullDiagRaw.AdjR2], ...
    [fullDiagZ.RMSE; fullDiagRaw.RMSE], [fullDiagZ.MAE; fullDiagRaw.MAE], ...
    [residMoranI; residMoranI], ...
    'VariableNames', {'Model','R2','AdjustedR2','RMSE','MAE','ResidualMoranI_8neighbor'});
writetable(Tdiag, fullfile(cfg.outDir, 'MGWR_diagnostics_full.csv'));

%% ===================== 10. Derive reviewer-response products ===========
fprintf('\n[8/8] Writing coefficient and climate-correction rasters...\n');

impactTermIdx = find(strcmp(modelNames, 'Impact'), 1);
if isempty(impactTermIdx)
    error('Impact term is missing from model. Check VIF filtering and forceKeepVars.');
end
interactionTermIdx = find(startsWith(string(modelNames), 'Impact_x_'));
baseClimateTermIdx = [];
for c = 1:numel(climateNames)
    idx = find(strcmp(modelNames, climateNames{c}), 1);
    if ~isempty(idx); baseClimateTermIdx(end+1) = idx; end %#ok<SAGROW>
end
climateTermIdx = [1, baseClimateTermIdx];  % intercept + direct climate terms
developmentTermIdx = [impactTermIdx, interactionTermIdx(:)'];

YclimateZ = sum(double(Bfull(:,climateTermIdx)) .* Xmodel(:,climateTermIdx), 2);
YdevelopmentZ = sum(double(Bfull(:,developmentTermIdx)) .* Xmodel(:,developmentTermIdx), 2);

climateFittedRaw = yMu + ySd .* YclimateZ;
developmentContributionRaw = ySd .* YdevelopmentZ;
climateCorrectedDeltaRaw = Yraw - climateFittedRaw;

% Marginal impact sensitivity: dY/dImpact under extreme-event interactions.
% Standardized version: effect on standardized DeltaEco per 1 SD increase in Impact.
marginalImpactStd = double(Bfull(:,impactTermIdx));
for k = 1:numel(interactionInfo)
    termIdx = find(strcmp(modelNames, interactionInfo(k).name), 1);
    if isempty(termIdx); continue; end
    cBaseIdx = interactionInfo(k).baseIndex;
    climateZ = XbaseZ(:,cBaseIdx);
    marginalImpactStd = marginalImpactStd + double(Bfull(:,termIdx)) .* (climateZ ./ interactionInfo(k).prodSd);
end
impactRawSd = xSd(strcmp(baseNames, 'Impact'));
if isempty(impactRawSd) || impactRawSd == 0 || ~isfinite(impactRawSd); impactRawSd = 1; end
marginalImpactRaw = (ySd ./ impactRawSd) .* marginalImpactStd;

A_yhat = nan(targetSize); A_yhat(validMask) = YhatRaw;
A_resid = nan(targetSize); A_resid(validMask) = residualRaw;
A_climCorr = nan(targetSize); A_climCorr(validMask) = climateCorrectedDeltaRaw;
A_dev = nan(targetSize); A_dev(validMask) = developmentContributionRaw;
A_climFit = nan(targetSize); A_climFit(validMask) = climateFittedRaw;
A_margStd = nan(targetSize); A_margStd(validMask) = marginalImpactStd;
A_margRaw = nan(targetSize); A_margRaw(validMask) = marginalImpactRaw;
A_betaImpact = nan(targetSize); A_betaImpact(validMask) = double(Bfull(:,impactTermIdx));

writeRasterLike(fullfile(cfg.outDir, 'MGWR_fittedDeltaEco_raw.tif'), A_yhat, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_residual_raw.tif'), A_resid, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_climateFittedComponent_raw.tif'), A_climFit, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_climateCorrectedDeltaEco_raw.tif'), A_climCorr, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_developmentContribution_raw.tif'), A_dev, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_beta_Impact_std.tif'), A_betaImpact, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_marginalImpactSensitivity_std.tif'), A_margStd, Rtarget, infoTarget, cfg);
writeRasterLike(fullfile(cfg.outDir, 'MGWR_marginalImpactSensitivity_raw.tif'), A_margRaw, Rtarget, infoTarget, cfg);

if cfg.outputAllBetas
    betaDir = fullfile(cfg.outDir, 'Coefficient_surfaces_std');
    if ~exist(betaDir, 'dir'); mkdir(betaDir); end
    for j = 1:P
        Aj = nan(targetSize);
        Aj(validMask) = double(Bfull(:,j));
        outName = fullfile(betaDir, ['MGWR_beta_' sanitizeName(modelNames{j}) '_std.tif']);
        writeRasterLike(outName, Aj, Rtarget, infoTarget, cfg);
    end
end

coefStats = table();
for j = 1:P
    bj = double(Bfull(:,j));
    coefStats.Term(j,1) = string(modelNames{j}); %#ok<SAGROW>
    coefStats.Mean(j,1) = mean(bj, 'omitnan'); %#ok<SAGROW>
    coefStats.Std(j,1) = std(bj, 0, 'omitnan'); %#ok<SAGROW>
    coefStats.Min(j,1) = min(bj, [], 'omitnan'); %#ok<SAGROW>
    coefStats.P05(j,1) = prctile(bj, 5); %#ok<SAGROW>
    coefStats.Median(j,1) = median(bj, 'omitnan'); %#ok<SAGROW>
    coefStats.P95(j,1) = prctile(bj, 95); %#ok<SAGROW>
    coefStats.Max(j,1) = max(bj, [], 'omitnan'); %#ok<SAGROW>
end
writetable(coefStats, fullfile(cfg.outDir, 'MGWR_coefficient_statistics.csv'));

save(fullfile(cfg.outDir, 'MGWR_metadata.mat'), 'cfg', 'modelNames', 'baseNames', 'climateNames', ...
    'xMu', 'xSd', 'yMu', 'ySd', 'interactionInfo', 'fullDiagZ', 'fullDiagRaw', 'residMoranI', '-v7.3');

fprintf('\nDone. Outputs written to:\n  %s\n', cfg.outDir);
fprintf('Key raster for manuscript revision: MGWR_marginalImpactSensitivity_std.tif\n');
fprintf('Negative values indicate stronger ecological degradation sensitivity under development impact.\n');

%% ============================ Local functions ==========================
function AlignDiag = appendAlignmentDiagnostic(AlignDiag, spec, usedFiles, Araw, d, Aalign, nOverlapBeforeFill, fracBeforeFill, nOverlapAfterFill)
    newRow = table(string(spec.name), string(spec.group), string(strjoin(string(usedFiles), '; ')), ...
        size(Araw,1), size(Araw,2), nnz(isfinite(Araw)), ...
        d.SourceRefType, d.TargetRefType, string(d.TransformMode), ...
        d.SourceXMin, d.SourceXMax, d.SourceYMin, d.SourceYMax, ...
        d.TargetXMin, d.TargetXMax, d.TargetYMin, d.TargetYMax, ...
        nnz(isfinite(Aalign)), nOverlapBeforeFill, fracBeforeFill, nOverlapAfterFill, ...
        'VariableNames', {'Variable','Group','SourceFiles','SourceRows','SourceCols','SourceFinitePixels', ...
        'SourceRefType','TargetRefType','TransformMode','SourceXMin','SourceXMax','SourceYMin','SourceYMax', ...
        'TargetXMin','TargetXMax','TargetYMin','TargetYMax','AlignedFinitePixels','OverlapBeforeFill','OverlapFractionBeforeFill','OverlapAfterFill'});
    AlignDiag = [AlignDiag; newRow]; %#ok<AGROW>
end

function s = makeSpec(name, group, regexPattern)
    s = struct('name', name, 'group', group, 'regex', regexPattern);
end

function [A, R, info] = readRasterAny(filePath, cfg)
    if ~isfile(filePath)
        error('File not found: %s', filePath);
    end
    try
        [A, R] = readgeoraster(filePath);
    catch
        [A, R] = geotiffread(filePath); %#ok<GTIFFRD>
    end
    try
        info = geotiffinfo(filePath);
    catch
        info = [];
    end
    A = double(A);
    A = cleanRaster(A, cfg);
end

function A = cleanRaster(A, cfg)
    A = double(A);
    A(abs(A) > 1e30) = NaN;
    A(A == cfg.noDataValue) = NaN;
    for ii = 1:numel(cfg.extraNoDataValues)
        A(A == cfg.extraNoDataValues(ii)) = NaN;
    end
    A(A <= -3.3e38) = NaN;
    A(A >=  3.3e38) = NaN;
end

function A2 = reduceRasterBands(A, filePath, cfg, targetYear)
    A = double(A);
    if ndims(A) < 3 || size(A,3) == 1
        A2 = A;
        if ndims(A2) == 3; A2 = A2(:,:,1); end
        return;
    end

    [startYear, endYear] = parseYearRange(filePath);
    if ~isempty(targetYear) && ~isnan(startYear) && ~isnan(endYear) && ...
            targetYear >= startYear && targetYear <= endYear && (endYear-startYear+1) == size(A,3)
        bandIdx = targetYear - startYear + 1;
        A2 = A(:,:,bandIdx);
        return;
    end

    % For non-annual multi-band rasters, average bands. If your BIO data are
    % stored as one 19-band file, split them into individual BIO rasters or
    % modify this function to select the appropriate BIO band.
    A2 = mean(A, 3, 'omitnan');
end

function Aalign = readAndAlignSingleRaster(filePath, Rtarget, infoTarget, targetSize, cfg, varName, targetYear)
    [A, Rsrc, infoSrc] = readRasterAny(filePath, cfg);
    A = reduceRasterBands(A, filePath, cfg, targetYear);
    A = cleanRaster(A, cfg);
    [Aalign, ~] = resampleToTargetGrid(A, Rsrc, infoSrc, Rtarget, infoTarget, targetSize, cfg.resampleContinuousMethod, cfg, varName);
end

function [Aagg, Rsrc, infoSrc, usedFiles] = loadClimateVariable(rootDir, spec, cfg, targetYear)
    if ~isfolder(rootDir)
        error('Climate folder not found: %s', rootDir);
    end
    files = findMatchingTifs(rootDir, spec.regex);
    if isempty(files)
        error('No TIF found for variable %s in %s. Regex: %s', spec.name, rootDir, spec.regex);
    end

    if strcmpi(spec.group, 'extreme')
        lastYears = nan(numel(files),1);
        for i = 1:numel(files)
            lastYears(i) = parseLastYearToken(files{i});
        end
        exact = lastYears == targetYear;
        if ~any(exact)
            preview = files(1:min(10,numel(files)));
            error(['No %d annual TIF found for extreme variable %s. ', ...
                   'The script filters by the LAST year token in filename. Candidate examples:\n%s'], ...
                   targetYear, spec.name, strjoin(preview, '\n'));
        end
        filesUse = files(exact);
    else
        filesUse = files;
    end

    usedFiles = filesUse(:)';
    for i = 1:numel(filesUse)
        [Ai, Ri, infoi] = readRasterAny(filesUse{i}, cfg);
        Ai = reduceRasterBands(Ai, filesUse{i}, cfg, targetYear);
        Ai = cleanRaster(Ai, cfg);
        if i == 1
            Rsrc = Ri;
            infoSrc = infoi;
            sumA = zeros(size(Ai));
            cntA = zeros(size(Ai));
        else
            if ~isequal(size(Ai), size(sumA))
                [Ai, ~] = resampleToTargetGrid(Ai, Ri, infoi, Rsrc, infoSrc, size(sumA), cfg.resampleContinuousMethod, cfg, spec.name);
            end
        end
        m = isfinite(Ai);
        sumA(m) = sumA(m) + Ai(m);
        cntA(m) = cntA(m) + 1;
    end
    Aagg = sumA ./ cntA;
    Aagg(cntA == 0) = NaN;
end

function files = findMatchingTifs(rootDir, regexPattern)
    d1 = dir(fullfile(rootDir, '**', '*.tif'));
    d2 = dir(fullfile(rootDir, '**', '*.tiff'));
    D = [d1; d2];
    files = {};
    for i = 1:numel(D)
        nm = lower(D(i).name);
        if ~isempty(regexp(nm, lower(regexPattern), 'once'))
            files{end+1} = fullfile(D(i).folder, D(i).name); %#ok<AGROW>
        end
    end
    files = unique(files, 'stable');
end

function y = parseLastYearToken(filePath)
    [~, name, ~] = fileparts(filePath);
    tok = regexp(name, '(?<!\d)(19\d{2}|20\d{2})(?!\d)', 'match');
    if isempty(tok)
        y = NaN;
    else
        y = str2double(tok{end});
    end
end

function [y1, y2] = parseYearRange(filePath)
    [~, name, ~] = fileparts(filePath);
    tok = regexp(name, '(19\d{2}|20\d{2})', 'match');
    if numel(tok) >= 2
        yy = str2double(tok);
        y1 = yy(1);
        y2 = yy(2);
    else
        y1 = NaN;
        y2 = NaN;
    end
end

function [Aout, diag] = resampleToTargetGrid(A, Rsrc, infoSrc, Rtgt, infoTgt, targetSize, method, cfg, varName)
    A = double(A);
    [xSrc, ySrc] = refCenterVectors(Rsrc, size(A));
    [xTgtVec, yTgtVec] = refCenterVectors(Rtgt, targetSize);
    [XT, YT] = meshgrid(xTgtVec, yTgtVec);

    diag = rasterAlignmentDiag(Rsrc, Rtgt, xSrc, ySrc, xTgtVec, yTgtVec);
    [XQ, YQ, transformMode] = targetCoordsInSourceCRS(XT, YT, Rtgt, infoTgt, Rsrc, infoSrc, cfg);
    diag.TransformMode = transformMode;

    [A2, x2, y2] = orientRasterForInterp(A, xSrc, ySrc);
    if isGeographicRef(Rsrc)
        XQ = wrapLongitudeToSource(XQ, x2);
    end

    Aout = interp2(x2, y2, A2, XQ, YQ, method, NaN);

    if nnz(isfinite(Aout)) == 0 && cfg.retryNearestIfNoOverlap && ~strcmpi(method, 'nearest')
        warning('No finite values after %s resampling for %s; retrying nearest-neighbor.', method, varName);
        Aout = interp2(x2, y2, A2, XQ, YQ, 'nearest', NaN);
    end

    if nnz(isfinite(Aout)) == 0 && cfg.allowIndexResizeFallback
        warning(['No coordinate overlap for %s. Applying index-space resize fallback. ', ...
                 'Use this only if raster georeferencing metadata are known to be wrong but arrays are pre-aligned.'], varName);
        Aout = resizeRasterIndex(A, targetSize, method);
        diag.TransformMode = [diag.TransformMode '_INDEX_RESIZE_FALLBACK'];
    end
end

function diag = rasterAlignmentDiag(Rsrc, Rtgt, xSrc, ySrc, xTgt, yTgt)
    if isGeographicRef(Rsrc); srcType = "geographic"; else; srcType = "projected"; end
    if isGeographicRef(Rtgt); tgtType = "geographic"; else; tgtType = "projected"; end
    diag = struct();
    diag.SourceRefType = srcType;
    diag.TargetRefType = tgtType;
    diag.TransformMode = "not_set";
    diag.SourceXMin = min(xSrc); diag.SourceXMax = max(xSrc);
    diag.SourceYMin = min(ySrc); diag.SourceYMax = max(ySrc);
    diag.TargetXMin = min(xTgt); diag.TargetXMax = max(xTgt);
    diag.TargetYMin = min(yTgt); diag.TargetYMax = max(yTgt);
end

function [XQ, YQ, mode] = targetCoordsInSourceCRS(XT, YT, Rtgt, infoTgt, Rsrc, infoSrc, cfg)
    srcGeo = isGeographicRef(Rsrc);
    tgtGeo = isGeographicRef(Rtgt);
    mode = "direct_same_crs_assumed";

    if srcGeo && tgtGeo
        XQ = XT; YQ = YT; mode = "geographic_to_geographic"; return;
    end

    if ~cfg.allowProjectedGeographicTransform
        XQ = XT; YQ = YT; mode = "direct_no_crs_transform"; return;
    end

    try
        if srcGeo && ~tgtGeo
            [lat, lon] = projectedToGeographic(XT, YT, infoTgt);
            XQ = lon; YQ = lat; mode = "target_projected_to_source_geographic"; return;
        elseif ~srcGeo && tgtGeo
            [x, y] = geographicToProjected(YT, XT, infoSrc);
            XQ = x; YQ = y; mode = "target_geographic_to_source_projected"; return;
        else
            srcPCS = getCRSCode(infoSrc, 'PCS');
            tgtPCS = getCRSCode(infoTgt, 'PCS');
            if ~isnan(srcPCS) && ~isnan(tgtPCS) && srcPCS == tgtPCS
                XQ = XT; YQ = YT; mode = "projected_same_epsg"; return;
            end
            [lat, lon] = projectedToGeographic(XT, YT, infoTgt);
            [x, y] = geographicToProjected(lat, lon, infoSrc);
            XQ = x; YQ = y; mode = "projected_to_projected_via_geographic"; return;
        end
    catch ME
        warning('CRS transformation failed: %s. Falling back to direct coordinates.', ME.message);
        XQ = XT; YQ = YT; mode = "direct_after_crs_transform_failed";
    end
end

function [lat, lon] = projectedToGeographic(X, Y, info)
    if exist('projcrs', 'file') ~= 2 || exist('projinv', 'file') ~= 2
        error('projcrs/projinv not available. Mapping Toolbox or a newer MATLAB version is required for CRS transformation.');
    end
    pcs = getCRSCode(info, 'PCS');
    if isnan(pcs)
        error('Projected target raster has no readable EPSG PCS code.');
    end
    crs = projcrs(pcs);
    [lat, lon] = projinv(crs, X, Y);
end

function [x, y] = geographicToProjected(lat, lon, info)
    if exist('projcrs', 'file') ~= 2 || exist('projfwd', 'file') ~= 2
        error('projcrs/projfwd not available. Mapping Toolbox or a newer MATLAB version is required for CRS transformation.');
    end
    pcs = getCRSCode(info, 'PCS');
    if isnan(pcs)
        error('Projected source raster has no readable EPSG PCS code.');
    end
    crs = projcrs(pcs);
    [x, y] = projfwd(crs, lat, lon);
end

function code = getCRSCode(info, codeType)
    code = NaN;
    if isempty(info) || ~isstruct(info) || ~isfield(info, 'GeoTIFFCodes')
        return;
    end
    codes = info.GeoTIFFCodes;
    if isfield(codes, codeType)
        tmp = codes.(codeType);
        if isnumeric(tmp) && ~isempty(tmp) && tmp > 0
            code = double(tmp);
        end
    end
end

function tf = isGeographicRef(R)
    tf = isprop(R, 'LatitudeLimits') || isprop(R, 'LongitudeLimits');
end

function [A2, x2, y2] = orientRasterForInterp(A, x, y)
    A2 = A;
    x2 = x;
    y2 = y;
    if numel(x2) > 1 && x2(2) < x2(1)
        x2 = fliplr(x2);
        A2 = fliplr(A2);
    end
    if numel(y2) > 1 && y2(2) < y2(1)
        y2 = fliplr(y2);
        A2 = flipud(A2);
    end
end

function XQ = wrapLongitudeToSource(XQ, xSrc)
    srcMin = min(xSrc); srcMax = max(xSrc);
    if srcMax > 180 && any(XQ(:) < 0)
        XQ(XQ < 0) = XQ(XQ < 0) + 360;
    elseif srcMin < 0 && any(XQ(:) > 180)
        XQ(XQ > 180) = XQ(XQ > 180) - 360;
    end
end

function Aout = resizeRasterIndex(A, targetSize, method)
    [nRows, nCols] = size(A);
    [Cq, Rq] = meshgrid(linspace(1, nCols, targetSize(2)), linspace(1, nRows, targetSize(1)));
    Aout = interp2(1:nCols, 1:nRows, double(A), Cq, Rq, method, NaN);
end

function Afilled = fillRasterGapsNearest(A, domainMask, cfg, varName)
    Afilled = A;
    need = domainMask & ~isfinite(Afilled);
    if ~any(need(:)); return; end
    valid = isfinite(Afilled);
    if ~any(valid(:))
        warning('Cannot fill %s: no finite pixels exist in aligned raster.', varName);
        return;
    end
    if exist('knnsearch', 'file') ~= 2
        warning('knnsearch not available; missing climate cells for %s were not filled.', varName);
        return;
    end
    [rv, cv] = find(valid);
    [rq, cq] = find(need);
    % Limit donor pixels to finite pixels inside or near the domain when possible.
    validDomain = valid & imdilateSafe(domainMask);
    if any(validDomain(:))
        [rv, cv] = find(validDomain);
    end
    idx = knnsearch([rv, cv], [rq, cq], 'K', 1);
    linNeed = sub2ind(size(Afilled), rq, cq);
    linDonor = sub2ind(size(Afilled), rv(idx), cv(idx));
    Afilled(linNeed) = Afilled(linDonor);
    fprintf('    filled %d missing climate pixels inside domain for %s.\n', numel(linNeed), varName);
end

function M2 = imdilateSafe(M)
    % Avoid requiring Image Processing Toolbox. This creates a one-cell
    % dilation using convolution.
    K = ones(3,3);
    M2 = conv2(double(M), K, 'same') > 0;
end

function [xVec, yVec] = refCenterVectors(R, rasterSize)
    nRows = rasterSize(1);
    nCols = rasterSize(2);
    if isGeographicRef(R)
        dx = abs(R.CellExtentInLongitude);
        dy = abs(R.CellExtentInLatitude);
        if isprop(R, 'ColumnsStartFrom') && strcmpi(R.ColumnsStartFrom, 'east')
            xVec = R.LongitudeLimits(2) - dx*((1:nCols)-0.5);
        else
            xVec = R.LongitudeLimits(1) + dx*((1:nCols)-0.5);
        end
        if isprop(R, 'RowsStartFrom') && strcmpi(R.RowsStartFrom, 'south')
            yVec = R.LatitudeLimits(1) + dy*((1:nRows)-0.5);
        else
            yVec = R.LatitudeLimits(2) - dy*((1:nRows)-0.5);
        end
    else
        dx = abs(R.CellExtentInWorldX);
        dy = abs(R.CellExtentInWorldY);
        if isprop(R, 'ColumnsStartFrom') && strcmpi(R.ColumnsStartFrom, 'east')
            xVec = R.XWorldLimits(2) - dx*((1:nCols)-0.5);
        else
            xVec = R.XWorldLimits(1) + dx*((1:nCols)-0.5);
        end
        if isprop(R, 'RowsStartFrom') && strcmpi(R.RowsStartFrom, 'south')
            yVec = R.YWorldLimits(1) + dy*((1:nRows)-0.5);
        else
            yVec = R.YWorldLimits(2) - dy*((1:nRows)-0.5);
        end
    end
end

function [x, y, isGeo] = cellCentersFromSubscripts(R, rows, cols)
    if isGeographicRef(R)
        isGeo = true;
        dx = abs(R.CellExtentInLongitude);
        dy = abs(R.CellExtentInLatitude);
        if isprop(R, 'ColumnsStartFrom') && strcmpi(R.ColumnsStartFrom, 'east')
            x = R.LongitudeLimits(2) - dx*(cols - 0.5);
        else
            x = R.LongitudeLimits(1) + dx*(cols - 0.5);
        end
        if isprop(R, 'RowsStartFrom') && strcmpi(R.RowsStartFrom, 'south')
            y = R.LatitudeLimits(1) + dy*(rows - 0.5);
        else
            y = R.LatitudeLimits(2) - dy*(rows - 0.5);
        end
    else
        isGeo = false;
        dx = abs(R.CellExtentInWorldX);
        dy = abs(R.CellExtentInWorldY);
        if isprop(R, 'ColumnsStartFrom') && strcmpi(R.ColumnsStartFrom, 'east')
            x = R.XWorldLimits(2) - dx*(cols - 0.5);
        else
            x = R.XWorldLimits(1) + dx*(cols - 0.5);
        end
        if isprop(R, 'RowsStartFrom') && strcmpi(R.RowsStartFrom, 'south')
            y = R.YWorldLimits(1) + dy*(rows - 0.5);
        else
            y = R.YWorldLimits(2) - dy*(rows - 0.5);
        end
    end
    x = double(x(:));
    y = double(y(:));
end

function coords = convertCoordsForDistance(xWorld, yWorld, isGeo)
    if isGeo
        Rearth = 6371.0088;
        lat0 = median(yWorld, 'omitnan');
        xKm = Rearth .* cosd(lat0) .* deg2rad(xWorld);
        yKm = Rearth .* deg2rad(yWorld);
        coords = [xKm, yKm];
    else
        coords = [xWorld, yWorld];
    end
end

function [Z, mu, sdv] = standardizeMatrix(X)
    mu = mean(X, 1, 'omitnan');
    sdv = std(X, 0, 1, 'omitnan');
    sdv(sdv == 0 | ~isfinite(sdv)) = 1;
    Z = (X - mu) ./ sdv;
end

function vif = calcVIF(X)
    p = size(X,2);
    vif = nan(p,1);
    if p <= 1
        vif(:) = 1;
        return;
    end
    for j = 1:p
        y = X(:,j);
        others = X(:, setdiff(1:p,j));
        Xo = [ones(size(others,1),1), others];
        b = (Xo' * Xo + 1e-8 * eye(size(Xo,2))) \ (Xo' * y);
        yhat = Xo * b;
        sse = sum((y-yhat).^2, 'omitnan');
        sst = sum((y-mean(y,'omitnan')).^2, 'omitnan');
        R2 = max(0, min(0.999999, 1 - sse/max(sst,eps)));
        vif(j) = 1 / (1 - R2);
    end
end

function [Xkeep, namesKeep, keep] = applyVIFFilter(X, names, forceKeepVars, maxVIF)
    keep = true(1, numel(names));
    while true
        Xcur = X(:,keep);
        namesCur = names(keep);
        vif = calcVIF(Xcur);
        eligible = ~ismember(namesCur, forceKeepVars);
        if ~any(eligible); break; end
        vifEligible = vif;
        vifEligible(~eligible) = -Inf;
        [mx, idx] = max(vifEligible);
        if mx <= maxVIF || ~isfinite(mx); break; end
        dropName = namesCur{idx};
        fprintf('  VIF filtering dropped %s (VIF=%.2f)\n', dropName, mx);
        globalIdx = find(strcmp(names, dropName), 1);
        keep(globalIdx) = false;
    end
    Xkeep = X(:,keep);
    namesKeep = names(keep);
end

function idxGlobal = stratifiedSampleFromValidMask(validMask, maxN, seed)
    rng(seed);
    allIdx = find(validMask);
    N = numel(allIdx);
    if N <= maxN
        idxGlobal = allIdx;
        return;
    end
    [nRows, nCols] = size(validMask);
    nBlock = max(4, ceil(sqrt(maxN / 20)));
    rowEdges = round(linspace(1, nRows+1, nBlock+1));
    colEdges = round(linspace(1, nCols+1, nBlock+1));
    idxGlobal = [];
    for r = 1:nBlock
        rr = rowEdges(r):(rowEdges(r+1)-1);
        rr = rr(rr>=1 & rr<=nRows);
        for c = 1:nBlock
            cc = colEdges(c):(colEdges(c+1)-1);
            cc = cc(cc>=1 & cc<=nCols);
            block = false(nRows,nCols);
            block(rr,cc) = true;
            cand = find(validMask & block);
            if isempty(cand); continue; end
            nTake = max(1, round(maxN * numel(cand) / N));
            nTake = min(nTake, numel(cand));
            rp = randperm(numel(cand), nTake);
            idxGlobal = [idxGlobal; cand(rp)]; %#ok<AGROW>
        end
    end
    if numel(idxGlobal) > maxN
        idxGlobal = idxGlobal(randperm(numel(idxGlobal), maxN));
    elseif numel(idxGlobal) < maxN
        rest = setdiff(allIdx, idxGlobal);
        addN = min(maxN - numel(idxGlobal), numel(rest));
        if addN > 0
            idxGlobal = [idxGlobal; rest(randperm(numel(rest), addN))];
        end
    end
    idxGlobal = unique(idxGlobal, 'stable');
end

function ols = fitOLS(y, X, ridge)
    p = size(X,2);
    beta = (X' * X + ridge * eye(p)) \ (X' * y);
    yhat = X * beta;
    m = modelMetrics(y, yhat, p);
    ols.beta = beta;
    ols.yhat = yhat;
    ols.R2 = m.R2;
    ols.AdjR2 = m.AdjR2;
    ols.RMSE = m.RMSE;
    ols.MAE = m.MAE;
end

function m = modelMetrics(y, yhat, p)
    n = numel(y);
    res = y - yhat;
    sse = sum(res.^2, 'omitnan');
    sst = sum((y - mean(y,'omitnan')).^2, 'omitnan');
    R2 = 1 - sse / max(sst, eps);
    AdjR2 = 1 - (1-R2) * (n-1) / max(n-p, 1);
    RMSE = sqrt(mean(res.^2, 'omitnan'));
    MAE = mean(abs(res), 'omitnan');
    m = struct('R2',R2,'AdjR2',AdjR2,'RMSE',RMSE,'MAE',MAE,'SSE',sse,'SST',sst);
end

function mgwr = fitMGWRBackfitting(y, X, coords, names, cfg)
    if exist('knnsearch', 'file') ~= 2
        error(['knnsearch is required. Install Statistics and Machine Learning Toolbox, ', ...
               'or replace knnsearch calls with a KD-tree/pdist2 implementation.']);
    end
    n = size(X,1);
    p = size(X,2);

    candK = cfg.bandwidthCandidates;
    if isempty(candK)
        minK = max([30, p*4, round(0.025*n)]);
        maxK = min([n-1, cfg.maxBandwidthK, max(minK+5, round(0.60*n))]);
        frac = [0.035 0.05 0.075 0.10 0.15 0.22 0.32 0.45 0.60];
        candK = unique(round(frac .* n));
        candK = candK(candK >= minK & candK <= maxK);
        if isempty(candK)
            candK = unique(round(linspace(minK, maxK, min(6, maxK-minK+1))));
        end
    end
    candK = unique(candK(:)');
    candK = candK(candK >= 5 & candK <= n-1);
    if isempty(candK)
        error('No valid bandwidth candidates. Increase calibration sample size.');
    end
    maxK = max(candK);

    fprintf('  Precomputing KNN for calibration points, max K=%d...\n', maxK);
    [idxAll, distAll] = knnsearch(coords, coords, 'K', maxK+1);

    betaOLS = (X' * X + cfg.ridge * eye(p)) \ (X' * y);
    B = repmat(betaOLS(:)', n, 1);
    bwK = repmat(candK(max(1,round(numel(candK)/2))), 1, p);
    cvSSE = nan(1,p);

    iterHistory = struct('Iteration',{},'R2',{},'RMSE',{},'MaxAbsBetaChange',{},'RelFittedChange',{});
    yhatOld = X * betaOLS;

    for iter = 1:cfg.maxMGWRIter
        Bold = B;
        for j = 1:p
            yhatCurrent = sum(X .* B, 2);
            partial = y - yhatCurrent + X(:,j) .* B(:,j);

            if iter == 1 || cfg.reselectBandwidthEachIter
                [bestK, bestSSE] = selectBandwidthUnivarCV(partial, X(:,j), idxAll, distAll, candK, cfg);
                bwK(j) = bestK;
                cvSSE(j) = bestSSE;
            end

            B(:,j) = localUnivarCoeffPrecomputed(partial, X(:,j), idxAll, distAll, bwK(j), true, cfg);
        end

        yhat = sum(X .* B, 2);
        met = modelMetrics(y, yhat, p);
        maxAbsChange = max(abs(B(:)-Bold(:)));
        relFitChange = norm(yhat-yhatOld) / max(norm(yhatOld), eps);
        iterHistory(iter).Iteration = iter; %#ok<AGROW>
        iterHistory(iter).R2 = met.R2;
        iterHistory(iter).RMSE = met.RMSE;
        iterHistory(iter).MaxAbsBetaChange = maxAbsChange;
        iterHistory(iter).RelFittedChange = relFitChange;

        fprintf('  Iter %d: R2=%.4f, RMSE=%.4f, max|dBeta|=%.4g, relFitChange=%.4g\n', ...
            iter, met.R2, met.RMSE, maxAbsChange, relFitChange);
        fprintf('           Bandwidths: ');
        for jj = 1:p
            fprintf('%s=%d ', names{jj}, bwK(jj));
            if jj >= 6 && jj < p; fprintf('... '); break; end
        end
        fprintf('\n');

        if relFitChange < cfg.tolerance && maxAbsChange < cfg.tolerance
            break;
        end
        yhatOld = yhat;
    end

    partialResiduals = zeros(n,p);
    finalYhat = sum(X .* B, 2);
    for j = 1:p
        partialResiduals(:,j) = y - finalYhat + X(:,j) .* B(:,j);
    end

    mgwr = struct();
    mgwr.betaCal = B;
    mgwr.fittedCal = finalYhat;
    mgwr.partialResiduals = partialResiduals;
    mgwr.bandwidthK = bwK;
    mgwr.cvSSE = cvSSE;
    mgwr.iterHistory = iterHistory;
end

function [bestK, bestSSE] = selectBandwidthUnivarCV(partial, x, idxAll, distAll, candK, cfg)
    bestSSE = Inf;
    bestK = candK(1);
    for K = candK
        b = localUnivarCoeffPrecomputed(partial, x, idxAll, distAll, K, false, cfg);
        pred = x .* b;
        sse = sum((partial - pred).^2, 'omitnan');
        if sse < bestSSE
            bestSSE = sse;
            bestK = K;
        end
    end
end

function beta = localUnivarCoeffPrecomputed(partial, x, idxAll, distAll, K, includeSelf, cfg)
    if includeSelf
        idx = idxAll(:,1:K);
        dist = distAll(:,1:K);
    else
        idx = idxAll(:,2:(K+1));
        dist = distAll(:,2:(K+1));
    end
    beta = localUnivarCoeffFromNeighbors(partial, x, idx, dist, cfg);
end

function beta = predictUnivariateLocalCoeff(queryCoords, calCoords, xCal, partialCal, K, cfg)
    if exist('knnsearch', 'file') ~= 2
        error('knnsearch is required for full-grid coefficient prediction.');
    end
    nQ = size(queryCoords,1);
    K = min(K, size(calCoords,1));
    beta = nan(nQ,1);
    batchSize = cfg.queryBatchSize;
    for s = 1:batchSize:nQ
        e = min(nQ, s + batchSize - 1);
        [idx, dist] = knnsearch(calCoords, queryCoords(s:e,:), 'K', K);
        beta(s:e) = localUnivarCoeffFromNeighbors(partialCal, xCal, idx, dist, cfg);
    end
end

function beta = localUnivarCoeffFromNeighbors(partial, x, idx, dist, cfg)
    dmax = max(dist, [], 2);
    dmax(dmax <= 0 | ~isfinite(dmax)) = eps;
    u = dist ./ dmax;
    switch lower(cfg.kernel)
        case 'bisquare'
            w = (1 - u.^2).^2;
            w(u >= 1) = 0;
        case 'gaussian'
            w = exp(-0.5 .* u.^2);
        otherwise
            error('Unsupported kernel: %s', cfg.kernel);
    end
    xn = x(idx);
    rn = partial(idx);
    num = sum(w .* xn .* rn, 2, 'omitnan');
    den = sum(w .* xn .* xn, 2, 'omitnan') + cfg.ridge;
    beta = num ./ den;
end

function I = calcMoran8(A, mask)
    z = A;
    z(~mask) = NaN;
    mu = mean(z(mask), 'omitnan');
    z = z - mu;
    denom = sum(z(mask).^2, 'omitnan');
    if denom <= 0 || ~isfinite(denom)
        I = NaN;
        return;
    end
    shifts = [-1 -1; -1 0; -1 1; 0 -1; 0 1; 1 -1; 1 0; 1 1];
    num = 0;
    W = 0;
    [nr,nc] = size(A);
    for k = 1:size(shifts,1)
        dr = shifts(k,1); dc = shifts(k,2);
        r1 = max(1,1+dr):min(nr,nr+dr);
        c1 = max(1,1+dc):min(nc,nc+dc);
        r2 = r1 - dr;
        c2 = c1 - dc;
        m = mask(r1,c1) & mask(r2,c2) & isfinite(z(r1,c1)) & isfinite(z(r2,c2));
        z1 = z(r1,c1);
        z2 = z(r2,c2);
        num = num + sum(z1(m).*z2(m), 'omitnan');
        W = W + nnz(m);
    end
    N = nnz(mask);
    I = (N / max(W,1)) * (num / denom);
end

function writeRasterLike(outFile, A, R, info, cfg)
    Aout = double(A);
    Aout(~isfinite(Aout)) = cfg.noDataValue;
    try
        if ~isempty(info) && isfield(info, 'GeoTIFFCodes')
            codes = info.GeoTIFFCodes;
            if isfield(codes, 'PCS') && ~isempty(codes.PCS) && codes.PCS > 0
                geotiffwrite(outFile, single(Aout), R, 'CoordRefSysCode', codes.PCS);
            elseif isfield(codes, 'GCS') && ~isempty(codes.GCS) && codes.GCS > 0
                geotiffwrite(outFile, single(Aout), R, 'CoordRefSysCode', codes.GCS);
            else
                geotiffwrite(outFile, single(Aout), R);
            end
        else
            geotiffwrite(outFile, single(Aout), R);
        end
    catch ME
        warning('geotiffwrite with CRS failed for %s: %s. Retrying without CRS code.', outFile, ME.message);
        geotiffwrite(outFile, single(Aout), R);
    end
end

function s = sanitizeName(s)
    s = char(s);
    s = regexprep(s, '[^a-zA-Z0-9_]+', '_');
    s = regexprep(s, '_+', '_');
    s = regexprep(s, '^_|_$', '');
end
