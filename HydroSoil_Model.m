%% HydroSoil_DEM_GW_Freeze_SoilResistance_Model_v4_project_geo_dem.m
% 适配当前数据：DEM.tif, FreezeDepth.tif, Groundwater.tif, SoilResistance.tif,
%              矿区点位, 
%
% 需要工具箱：Mapping Toolbox, Image Processing Toolbox
%
% 建议输入文件放在同一个工作目录或 Input_Rasters_Hydro 文件夹中。
% 所有栅格建议完成同一投影；若范围、分辨率、行列数不一致，脚本会自动重采样到 DEM 网格。
% v4 额外支持：DEM 本身为 GeographicCellsReference 时，在 MATLAB 内自动投影到目标 EPSG 和指定米制分辨率。
%
% 输出目录：HydroSoil_Model_Output_v1


clc; clear; close all;

%% ====================== 1. 参数配置 ======================
cfg = struct();

% ---------- 输入文件 ----------
cfg.input_dir = 'Input';

% 如果你的 tif 与代码在同一目录，把 cfg.input_dir 改成 '.' 即可。
cfg.dem_file     = fullfile(cfg.input_dir, 'XX.tif');
cfg.freeze_file  = fullfile(cfg.input_dir, 'XX.tif');
cfg.gw_file      = fullfile(cfg.input_dir, 'XX.tif');
cfg.soil_file    = fullfile(cfg.input_dir, 'XX.tif');

% 矿区点位。默认先找 MinePoints.shp，找不到时尝试 yantian.shp。
cfg.mine_shp = 'MinePoints.shp';


% 源强参数表。
cfg.params_csv = 'params.xlsx';

% ---------- 投影与坐标 ----------
% 输出和计算所用的米制投影。若选择其他投影，请修改为对应 EPSG。
% v4 可将经纬度 DEM 自动投影到该 EPSG 下。
cfg.Target_EPSG = 32646;   % WGS 84 / UTM zone 46N

cfg.project_geo_dem = true;
cfg.projected_cell_size_m = 1000;


% ---------- 点源缓冲 ----------
% 矿区点位会被扩展为一个小源区掩膜。建议设置为 1 至 2 个像元大小。
cfg.source_buffer_m = 1000;

% ---------- 基准模型参数 ----------
baseCase = struct();
baseCase.name    = 'BASE';
baseCase.Rh_km   = 20;    % 最大水土有效传输距离，单位 km
baseCase.wSlope  = 1.0;   % 坡度阻力权重
baseCase.wFlow   = 1.2;   % 汇流累积连通权重
baseCase.wBasin  = 4.0;   % 跨流域阻隔权重
baseCase.wGW     = 1.0;   % 地下水敏感性连通权重
baseCase.wFreeze = 1.0;   % 冻结深度阻力权重
baseCase.wSoil   = 1.0;   % 土壤阻力权重

% ---------- 阻力面控制 ----------
cfg.epsilon = 0.05;
cfg.cost_min = 0.25;
cfg.cost_max = 8.0;
cfg.search_buffer_factor = 1.15;

% ---------- DEM 派生流域控制 ----------
% 小于该面积的 DEM 派生微小汇水单元不参与跨流域阻隔，避免 DEM 噪声形成过多伪边界。
cfg.min_basin_area_km2 = 50;

% ---------- 输出与敏感性分析 ----------
cfg.output_root = 'HydroSoil_Model_Output_v1';
cfg.merge_mode = 'sum';      % 当前脚本直接累积到全域，保留该参数用于说明
cfg.run_sensitivity = true;  % 首次调试可改为 false
cfg.write_intermediate = true;

cases = makeCases(baseCase, cfg.run_sensitivity);

%% ====================== 2. 读取并检查栅格 ======================
if ~exist(cfg.output_root, 'dir'); mkdir(cfg.output_root); end

[DEM, R] = readRasterRequired(cfg.dem_file);
DEM = double(DEM);

% v4：若 DEM 是经纬度栅格，直接在 MATLAB 内部投影到米制参考网格。
% 注意：投影后的 DEM 会作为所有计算的目标网格，FreezeDepth、Groundwater、SoilResistance 也会被重采样到该网格。
if isGeographicRef(R)
    if ~cfg.project_geo_dem
        error(['DEM.tif 当前是 GeographicCellsReference。若希望在 MATLAB 内自动投影，请设置 cfg.project_geo_dem = true。\n' ...
               '本模型的距离、坡度和 20 km 衰减计算必须基于米制投影网格。']);
    end

    fprintf('>>> DEM.tif 当前为经纬度栅格，正在自动投影到 EPSG:%d，目标分辨率 %.1f m...\n', ...
        cfg.Target_EPSG, cfg.projected_cell_size_m);

    [DEM, R] = projectGeographicRasterToMapGrid(DEM, R, cfg, 'DEM.tif');

    if cfg.write_intermediate
        safeGeotiffwrite(fullfile(cfg.output_root, sprintf('DEM_projected_EPSG%d_%dm.tif', ...
            cfg.Target_EPSG, round(cfg.projected_cell_size_m))), single(DEM), R, cfg.Target_EPSG);
    end
end

valid = isfinite(DEM);

if ~any(valid(:))
    error('DEM.tif 投影或读取后没有有效像元，请检查 NoData、坐标范围和 cfg.Target_EPSG。');
end

% 读取并自动对齐到 DEM 网格。
% 如果行列数、范围、分辨率不一致，将在 MATLAB 内部重采样到 DEM 的行列和空间参考。
% 注意：自动对齐要求这些栅格与 DEM 已处于同一坐标系。
FreezeDepth = readRasterSameGrid(cfg.freeze_file, R, valid, 'FreezeDepth.tif', cfg);
Groundwater = readRasterSameGrid(cfg.gw_file, R, valid, 'Groundwater.tif', cfg);
SoilResistance = readRasterSameGrid(cfg.soil_file, R, valid, 'SoilResistance.tif', cfg);

cellSizeX = getCellSizeX(R);
cellSizeY = getCellSizeY(R);
cellSize = mean([cellSizeX, cellSizeY]);

fprintf('>>> DEM 读取完成：Rows=%d, Cols=%d, CellSize=%.6f map units\n', size(DEM,1), size(DEM,2), cellSize);
if cellSize < 10
    warning(['当前像元大小小于 10。若你的栅格仍是经纬度坐标，例如 0.003 度，' ...
             '请先在 GIS 中重投影到米制坐标系后再运行。否则距离、坡度和 Rh_km 都会错误。']);
end

%% ====================== 3. 由 DEM 计算 D8、FlowAcc 和 BasinID ======================
fprintf('\n>>> 正在由 DEM 计算 D8 流向、汇流累积和地形派生汇水单元...\n');

[FlowDir, DownIdx] = computeD8FlowDirection(DEM, valid, cellSizeX, cellSizeY);
FlowAcc = computeFlowAccumulation(DEM, valid, DownIdx);
BasinID = computeBasinIDFromDownstream(DEM, valid, DownIdx, cellSize, cfg.min_basin_area_km2);

if cfg.write_intermediate
    safeGeotiffwrite(fullfile(cfg.output_root, 'FlowDir_D8.tif'), uint8(FlowDir), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'FlowAcc.tif'), single(FlowAcc), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'FlowAcc_log1p_check.tif'), single(log1p(double(FlowAcc))), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'BasinID.tif'), uint32(BasinID), R, cfg.Target_EPSG);
end

fprintf('>>> DEM 派生层计算完成。有效 Basin 数量：%d\n', numel(unique(BasinID(BasinID > 0))));

%% ====================== 4. 准备环境约束因子 ======================
fprintf('\n>>> 正在构建环境约束因子...\n');

env = struct();

% 坡度，作为地形阻力项。
env.SlopeN = computeSlopeN(DEM, valid, cellSizeX, cellSizeY);

% 汇流累积，作为水文连通增强项。取 log1p 减弱极端大值。
env.FlowAccN = normalize01(log1p(double(FlowAcc)), valid, false);

% 地下水敏感性。
GWN = normalize01(Groundwater, valid, false);
if strcmpi(cfg.groundwater_mode, 'level')
    env.GWSensN = GWN;
elseif strcmpi(cfg.groundwater_mode, 'depth')
    env.GWSensN = 1 - GWN;
else
    error('cfg.groundwater_mode 只能设置为 level 或 depth。');
end
env.GWSensN(~valid) = NaN;

% 冻结深度。冻结越深，作为弱透水边界或迁移阻力越强。
env.FreezeN = normalize01(FreezeDepth, valid, false);

% 土壤阻力。你们已经预先计算 SoilResistance.tif，这里只归一化。
env.SoilResN = normalize01(SoilResistance, valid, false);

env.BasinID = BasinID;

env.SlopeN(~valid) = NaN;
env.FlowAccN(~valid) = NaN;
env.FreezeN(~valid) = NaN;
env.SoilResN(~valid) = NaN;

if cfg.write_intermediate
    safeGeotiffwrite(fullfile(cfg.output_root, 'SlopeN.tif'), single(env.SlopeN), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'FlowAccN.tif'), single(env.FlowAccN), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'GWSensN.tif'), single(env.GWSensN), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'FreezeN.tif'), single(env.FreezeN), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(cfg.output_root, 'SoilResN.tif'), single(env.SoilResN), R, cfg.Target_EPSG);
end

%% ====================== 5. 读取矿区点位和源强 ======================
fprintf('\n>>> 正在读取矿区点位和 params.csv...\n');

if ~exist(cfg.mine_shp, 'file')
    error('未找到矿区点位文件：%s。请把 cfg.mine_shp 改成你的点位 shapefile 文件名。', cfg.mine_shp);
end

mineShapes = shaperead(cfg.mine_shp);
fprintf('>>> 读取矿区对象：%d 个\n', numel(mineShapes));

paramTable = readParamsCSV(cfg.params_csv);
try
    projObj = projcrs(cfg.Target_EPSG);
catch
    error('无法创建 EPSG:%d 投影对象。请确认 Mapping Toolbox 可用，或修改 cfg.Target_EPSG。', cfg.Target_EPSG);
end

%% ====================== 6. 主计算和敏感性分析 ======================
allStats = struct([]);

for cidx = 1:numel(cases)

    c = cases(cidx);
    fprintf('\n============================================================\n');
    fprintf('>>> 开始计算情景：%s\n', c.name);
    fprintf('Rh=%.1f km, wSlope=%.2f, wFlow=%.2f, wBasin=%.2f, wGW=%.2f, wFreeze=%.2f, wSoil=%.2f\n', ...
        c.Rh_km, c.wSlope, c.wFlow, c.wBasin, c.wGW, c.wFreeze, c.wSoil);

    caseDir = fullfile(cfg.output_root, c.name);
    if ~exist(caseDir, 'dir'); mkdir(caseDir); end

    BaseCost = buildBaseCost(env, valid, cfg, c);

    if cfg.write_intermediate
        safeGeotiffwrite(fullfile(caseDir, 'BaseCost.tif'), single(BaseCost), R, cfg.Target_EPSG);
    end

    HydroSum = zeros(size(DEM), 'single');
    EuclideanSum = zeros(size(DEM), 'single');
    MineStats = struct([]);

    for i = 1:numel(mineShapes)

        shp = mineShapes(i);
        mineID = getShapeID(shp, i);
        S0 = getS0FromParams(paramTable, mineID, i);

        [sourceMask, sourceRow, sourceCol, sourceX, sourceY] = makeSourceMaskFromShape(shp, R, projObj, cfg, cellSize);

        if ~any(sourceMask(:))
            warning('矿区对象 %d 未落入 DEM 范围，已跳过。', i);
            continue;
        end

        Rh_m = c.Rh_km * 1000;
        searchBuffer_m = cfg.search_buffer_factor * Rh_m / cfg.cost_min;
        [rowIdx, colIdx] = cropIndexByMask(sourceMask, searchBuffer_m, cellSize, size(DEM));

        sourceCrop = sourceMask(rowIdx, colIdx);
        validCrop = valid(rowIdx, colIdx);
        if ~any(sourceCrop(:)) || ~any(validCrop(:))
            warning('矿区对象 %d 的局部窗口为空，已跳过。', i);
            continue;
        end

        BasinCrop = BasinID(rowIdx, colIdx);
        BaseCostCrop = BaseCost(rowIdx, colIdx);

        sourceBasin = getSourceBasin(BasinID, sourceMask, valid);
        if sourceBasin > 0
            BasinBarrier = double(BasinCrop ~= sourceBasin & BasinCrop > 0);
        else
            BasinBarrier = zeros(size(BasinCrop), 'double');
        end

        CostMine = BaseCostCrop .* (1 + c.wBasin .* BasinBarrier);
        CostMine(~validCrop) = NaN;
        CostMine = clampAndFillCost(CostMine, validCrop, cfg.cost_min, cfg.cost_max);

        % 新模型：水文连通性约束有效距离。
        Dhydro = graydist(single(CostMine), sourceCrop, 'quasi-euclidean') .* cellSize;
        Dhydro(~validCrop) = Inf;

        Hhydro = S0 .* max(0, 1 - Dhydro ./ Rh_m);
        Hhydro(Dhydro > Rh_m) = 0;
        Hhydro(~validCrop) = 0;

        % 对照模型：旧欧氏距离衰减。
        Deu = bwdist(sourceCrop, 'quasi-euclidean') .* cellSize;
        Heu = S0 .* max(0, 1 - Deu ./ Rh_m);
        Heu(Deu > Rh_m) = 0;
        Heu(~validCrop) = 0;

        HydroSum(rowIdx, colIdx) = HydroSum(rowIdx, colIdx) + single(Hhydro);
        EuclideanSum(rowIdx, colIdx) = EuclideanSum(rowIdx, colIdx) + single(Heu);

        ms = struct();
        ms.CaseName = string(c.name);
        ms.ObjectIndex = i;
        ms.MineID = mineID;
        ms.S0 = S0;
        ms.SourceRow = sourceRow;
        ms.SourceCol = sourceCol;
        ms.SourceX = sourceX;
        ms.SourceY = sourceY;
        ms.SourceBasin = sourceBasin;
        ms.HydroArea_km2 = sum(Hhydro(:) > 0) * cellSize * cellSize / 1e6;
        ms.EuclideanArea_km2 = sum(Heu(:) > 0) * cellSize * cellSize / 1e6;
        ms.HydroMax = safeMax(Hhydro(Hhydro > 0));
        ms.EuclideanMax = safeMax(Heu(Heu > 0));
        ms.HydroMean = safeMean(Hhydro(Hhydro > 0));
        ms.EuclideanMean = safeMean(Heu(Heu > 0));
        MineStats = appendStruct(MineStats, ms);

        fprintf('  %3d/%3d | MineID=%g | S0=%.4f | Basin=%g | HydroArea=%.2f km2 | EuArea=%.2f km2\n', ...
            i, numel(mineShapes), mineID, S0, sourceBasin, ms.HydroArea_km2, ms.EuclideanArea_km2);
    end

    % 输出全域结果。
    HydroOut = HydroSum;
    EuOut = EuclideanSum;
    HydroOut(~valid | HydroOut == 0) = NaN;
    EuOut(~valid | EuOut == 0) = NaN;

    Diff = HydroSum - EuclideanSum;
    Diff(~valid | (HydroSum == 0 & EuclideanSum == 0)) = NaN;

    safeGeotiffwrite(fullfile(caseDir, 'Final_HydroConstrained_Sum.tif'), single(HydroOut), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(caseDir, 'Final_Euclidean_Sum.tif'), single(EuOut), R, cfg.Target_EPSG);
    safeGeotiffwrite(fullfile(caseDir, 'Final_Hydro_minus_Euclidean.tif'), single(Diff), R, cfg.Target_EPSG);

    if ~isempty(MineStats)
        writetable(struct2table(MineStats), fullfile(caseDir, 'Mine_level_statistics.csv'));
    end

    st = computeCaseStats(HydroSum, EuclideanSum, valid, cellSize, c);
    allStats = appendStruct(allStats, st);

    fprintf('>>> 情景 %s 完成。Hydro 总面积 %.2f km2，高值区面积 %.2f km2。\n', ...
        c.name, st.HydroTotalArea_km2, st.HydroTop20Area_km2);
end

%% ====================== 7. 输出统计表和高值区重叠率 ======================
if ~isempty(allStats)
    writetable(struct2table(allStats), fullfile(cfg.output_root, 'Sensitivity_summary.csv'));
end

try
    J = computeJaccardTop20(cfg, cases, valid);
    writetable(J, fullfile(cfg.output_root, 'Sensitivity_Jaccard_top20.csv'));
catch ME
    warning('高值区重叠率计算失败：%s', ME.message);
end

fprintf('\n============================================================\n');
fprintf('全部计算完成。输出目录：%s\n', cfg.output_root);
fprintf('主结果：BASE/Final_HydroConstrained_Sum.tif\n');
fprintf('对照结果：BASE/Final_Euclidean_Sum.tif\n');
fprintf('差异图：BASE/Final_Hydro_minus_Euclidean.tif\n');
fprintf('敏感性统计：Sensitivity_summary.csv 与 Sensitivity_Jaccard_top20.csv\n');

%% ========================================================================
%%                              局部函数
%% ========================================================================

function cases = makeCases(baseCase, runSensitivity)
    cases = baseCase;
    if ~runSensitivity
        return;
    end

    c = baseCase; c.name = 'Rh10km'; c.Rh_km = 10; cases(end+1) = c;
    c = baseCase; c.name = 'Rh30km'; c.Rh_km = 30; cases(end+1) = c;

    c = baseCase; c.name = 'SlopeLow'; c.wSlope = 0.5; cases(end+1) = c;
    c = baseCase; c.name = 'SlopeHigh'; c.wSlope = 2.0; cases(end+1) = c;

    c = baseCase; c.name = 'BasinLow'; c.wBasin = 2.0; cases(end+1) = c;
    c = baseCase; c.name = 'BasinHigh'; c.wBasin = 8.0; cases(end+1) = c;

    c = baseCase; c.name = 'SoilLow'; c.wSoil = 0.5; cases(end+1) = c;
    c = baseCase; c.name = 'SoilHigh'; c.wSoil = 2.0; cases(end+1) = c;
end

function [A, R] = readRasterRequired(filename)
    if ~exist(filename, 'file')
        error('未找到必须输入文件：%s', filename);
    end
    [A, R] = readgeoraster(filename);
    A = double(A);
    A(A <= -9990) = NaN;
end

function A = readRasterSameGrid(filename, Rref, valid, label, cfg)
    if ~exist(filename, 'file')
        error('未找到必须输入文件：%s', filename);
    end

    [Araw, Rsrc] = readgeoraster(filename);
    Araw = double(Araw);
    Araw(Araw <= -9990) = NaN;

    if isSameGrid(Rsrc, Rref)
        A = Araw;
        fprintf('>>> %s 已与 DEM 对齐，无需重采样。\n', label);
    else
        fprintf('>>> %s 与 DEM 网格不一致，正在自动重采样到 DEM 网格...\n', label);
        fprintf('    Source size = [%d, %d], Target size = [%d, %d]\n', ...
            size(Araw,1), size(Araw,2), Rref.RasterSize(1), Rref.RasterSize(2));
        [sx, sy] = getRefLimits(Rsrc);
        [tx, ty] = getRefLimits(Rref);
        fprintf('    Source X/Lon=[%.6f, %.6f], Y/Lat=[%.6f, %.6f]\n', sx(1), sx(2), sy(1), sy(2));
        fprintf('    Target X/Lon=[%.6f, %.6f], Y/Lat=[%.6f, %.6f]\n', tx(1), tx(2), ty(1), ty(2));
        fprintf('    Source ref = %s, Target ref = %s\n', class(Rsrc), class(Rref));

        % 连续变量采用 bilinear，并用 nearest 填补 bilinear 边缘空洞。
        % v3 支持 GeographicCellsReference 与 MapCellsReference 混合情况。
        % 若 Source 是经纬度而 DEM 是投影坐标，本函数会使用 cfg.Target_EPSG 做坐标转换。
        A = resampleRasterToReference(Araw, Rsrc, Rref, 'linear', cfg);

        coverage = sum(isfinite(A(:)) & valid(:)) / max(1, sum(valid(:)));
        fprintf('    %s 对 DEM 有效区覆盖率：%.2f%%\n', label, coverage * 100);

        if coverage < 0.05
            error(['%s 自动重采样后与 DEM 的有效重叠区域小于 5%%。\n' ...
                   '这通常说明该栅格与 DEM 不在同一坐标系，或空间范围完全不重叠。\n' ...
                   '若 Source 是 GeographicCellsReference 而 DEM 是投影栅格，请确认 cfg.Target_EPSG 与 DEM 投影一致。'], label);
        elseif coverage < 0.80
            warning(['%s 自动重采样后覆盖 DEM 有效区不足 80%%。\n' ...
                     '未覆盖区域将在阻力面中被视为高阻力或缺失。请确认该结果是否符合预期。'], label);
        end
    end

    A = double(A);
    A(~valid) = NaN;
end

function tf = isSameGrid(R, Rref)
    tf = false;
    if any(R.RasterSize ~= Rref.RasterSize)
        return;
    end
    tol = 1e-6;
    [x1, y1] = getRefLimits(R);
    [x2, y2] = getRefLimits(Rref);
    if max(abs(x1 - x2)) > tol
        return;
    end
    if max(abs(y1 - y2)) > tol
        return;
    end
    if isGeographicRef(R) ~= isGeographicRef(Rref)
        return;
    end
    tf = true;
end


function [Aproj, Rproj] = projectGeographicRasterToMapGrid(Araw, Rsrc, cfg, label)
    % 将经纬度栅格投影到 cfg.Target_EPSG 的米制 map raster 网格。
    % 用于 DEM 为 GeographicCellsReference 的情况。
    % 目标分辨率由 cfg.projected_cell_size_m 控制。

    if ~isGeographicRef(Rsrc)
        Aproj = Araw;
        Rproj = Rsrc;
        return;
    end

    try
        projObj = projcrs(cfg.Target_EPSG);
    catch
        error('无法创建 projcrs(%d)。请确认 Mapping Toolbox 可用，且 EPSG 代码正确。', cfg.Target_EPSG);
    end

    [lonLim, latLim] = getRefLimits(Rsrc);

    % 沿经纬度矩形边界密集取样再投影，避免只投影四个角导致范围偏小。
    n = 240;
    lon1 = linspace(lonLim(1), lonLim(2), n);
    lon2 = linspace(lonLim(2), lonLim(1), n);
    lat1 = linspace(latLim(1), latLim(2), n);
    lat2 = linspace(latLim(2), latLim(1), n);

    lonB = [lon1, lonLim(2) .* ones(1,n), lon2, lonLim(1) .* ones(1,n)];
    latB = [latLim(1) .* ones(1,n), lat1, latLim(2) .* ones(1,n), lat2];

    [xB, yB] = projfwd(projObj, latB, lonB);
    ok = isfinite(xB) & isfinite(yB);
    if sum(ok) < 10
        error('%s 投影边界失败。请检查经纬度范围或 cfg.Target_EPSG。', label);
    end

    cellSize = cfg.projected_cell_size_m;
    xMin = floor(min(xB(ok)) / cellSize) * cellSize;
    xMax = ceil(max(xB(ok)) / cellSize) * cellSize;
    yMin = floor(min(yB(ok)) / cellSize) * cellSize;
    yMax = ceil(max(yB(ok)) / cellSize) * cellSize;

    nCols = max(1, round((xMax - xMin) / cellSize));
    nRows = max(1, round((yMax - yMin) / cellSize));

    % 重新对齐上边界，保证像元大小严格一致。
    xMax = xMin + nCols * cellSize;
    yMax = yMin + nRows * cellSize;

    fprintf('    %s 经纬度范围 Lon=[%.6f, %.6f], Lat=[%.6f, %.6f]\n', label, lonLim(1), lonLim(2), latLim(1), latLim(2));
    fprintf('    投影后范围 X=[%.1f, %.1f], Y=[%.1f, %.1f]\n', xMin, xMax, yMin, yMax);
    fprintf('    自动投影目标网格：Rows=%d, Cols=%d, CellSize=%.1f m\n', nRows, nCols, cellSize);

    if nRows * nCols > 8e7
        warning(['投影后目标网格超过 8000 万像元，计算可能非常慢且占用大量内存。\n' ...
                 '建议将 cfg.projected_cell_size_m 调大到 1000 或 2000 后先调试。']);
    end

    Rproj = maprefcells();
    Rproj.XWorldLimits = [xMin, xMax];
    Rproj.YWorldLimits = [yMin, yMax];
    Rproj.RasterSize = [nRows, nCols];
    try
        Rproj.ColumnsStartFrom = 'north';
        Rproj.RowsStartFrom = 'west';
    catch
        % 某些 MATLAB 版本不允许直接设置，保留默认即可。
    end

    % DEM 为连续变量，用 linear 重采样，边缘空洞由 nearest 填补。
    Aproj = resampleRasterToReference(Araw, Rsrc, Rproj, 'linear', cfg);

    coverage = sum(isfinite(Aproj(:))) / max(1, numel(Aproj));
    fprintf('    %s 自动投影后有效覆盖率：%.2f%%\n', label, coverage * 100);

    if coverage < 0.05
        error('%s 自动投影后有效覆盖率低于 5%%。请检查 cfg.Target_EPSG 是否适合研究区。', label);
    end
end

function Aout = resampleRasterToReference(Ain, Rsrc, Rref, method, cfg)
    % 将任意同区域栅格重采样到 DEM 参考网格。
    % 支持三种情况：
    % 1) Source 和 Target 都是投影坐标
    % 2) Source 和 Target 都是经纬度
    % 3) Source 是经纬度，Target 是投影坐标，或反过来
    % 对于第 3 种情况，使用 cfg.Target_EPSG 对经纬度和投影坐标进行转换。

    targetSize = Rref.RasterSize;
    Aout = NaN(targetSize);

    srcRows = 1:size(Ain,1);
    srcCols = 1:size(Ain,2);

    srcIsGeo = isGeographicRef(Rsrc);
    refIsGeo = isGeographicRef(Rref);

    if refIsGeo
        error(['DEM.tif 当前是 GeographicCellsReference，经纬度栅格不能直接用于本模型的距离、坡度和 20 km 衰减计算。\n' ...
               '请先将 DEM.tif 重投影为米制坐标系，例如 EPSG:32646 或青藏高原 Albers，再运行本脚本。\n' ...
               '本 v3 版本可以把其他经纬度栅格自动重采样到已投影的 DEM 网格，但不建议以经纬度 DEM 作为目标网格。']);
    end

    if srcIsGeo ~= refIsGeo
        try
            projObj = projcrs(cfg.Target_EPSG);
        catch
            error('需要用 cfg.Target_EPSG 做地理坐标和投影坐标转换，但无法创建 projcrs(%d)。', cfg.Target_EPSG);
        end
    else
        projObj = [];
    end

    blockRows = 800;  % 大栅格分块处理，降低内存压力。
    for r1 = 1:blockRows:targetSize(1)
        r2 = min(targetSize(1), r1 + blockRows - 1);
        rows = r1:r2;
        cols = 1:targetSize(2);

        [C, Rr] = meshgrid(cols, rows);
        [Xq, Yq] = intrinsicToWorldSafe(Rref, C, Rr);

        if srcIsGeo && ~refIsGeo
            % Target 是投影坐标，Source 是经纬度。
            [latq, lonq] = projinv(projObj, Xq, Yq);
            [Xis, Yis] = worldToIntrinsicSafe(Rsrc, lonq, latq);
        elseif ~srcIsGeo && refIsGeo
            % Target 是经纬度，Source 是投影坐标。当前通常不会进入，因为上面已禁止经纬度 DEM。
            [xproj, yproj] = projfwd(projObj, Yq, Xq);
            [Xis, Yis] = worldToIntrinsicSafe(Rsrc, xproj, yproj);
        else
            % 两者都是同类坐标参考。
            [Xis, Yis] = worldToIntrinsicSafe(Rsrc, Xq, Yq);
        end

        Zlin = interp2(srcCols, srcRows, Ain, Xis, Yis, method, NaN);

        if strcmpi(method, 'linear')
            Znear = interp2(srcCols, srcRows, Ain, Xis, Yis, 'nearest', NaN);
            miss = isnan(Zlin) & isfinite(Znear);
            Zlin(miss) = Znear(miss);
        end

        Aout(rows, :) = Zlin;
    end
end

function assertSameRaster(~, ~, ~)
    % v3 已不再使用强制行列一致检查。保留空函数以兼容旧调用。
end

function tf = isGeographicRef(R)
    tf = isprop(R, 'LatitudeLimits') || contains(class(R), 'Geographic');
end

function [xlim, ylim] = getRefLimits(R)
    if isGeographicRef(R)
        xlim = double(R.LongitudeLimits);
        ylim = double(R.LatitudeLimits);
    else
        xlim = double(R.XWorldLimits);
        ylim = double(R.YWorldLimits);
    end
end

function dx = getCellSizeX(R)
    if isprop(R, 'CellExtentInWorldX')
        dx = R.CellExtentInWorldX;
    elseif isprop(R, 'CellExtentInLongitude')
        dx = R.CellExtentInLongitude;
    else
        [xlim, ~] = getRefLimits(R);
        dx = (xlim(2) - xlim(1)) / R.RasterSize(2);
    end
end

function dy = getCellSizeY(R)
    if isprop(R, 'CellExtentInWorldY')
        dy = R.CellExtentInWorldY;
    elseif isprop(R, 'CellExtentInLatitude')
        dy = R.CellExtentInLatitude;
    else
        [~, ylim] = getRefLimits(R);
        dy = (ylim(2) - ylim(1)) / R.RasterSize(1);
    end
end

function [X, Y] = intrinsicToWorldSafe(R, C, Rr)
    if isGeographicRef(R)
        % X 为经度，Y 为纬度。
        try
            [lat, lon] = intrinsicToGeographic(R, C, Rr);
            X = lon;
            Y = lat;
            return;
        catch
            [xlim, ylim] = getRefLimits(R);
            dx = getCellSizeX(R);
            dy = getCellSizeY(R);
            if hasPropValue(R, 'ColumnsStartFrom', 'west')
                X = xlim(1) + (C - 0.5) .* dx;
            else
                X = xlim(2) - (C - 0.5) .* dx;
            end
            if hasPropValue(R, 'RowsStartFrom', 'north')
                Y = ylim(2) - (Rr - 0.5) .* dy;
            else
                Y = ylim(1) + (Rr - 0.5) .* dy;
            end
            return;
        end
    else
        try
            [X, Y] = intrinsicToWorld(R, C, Rr);
            return;
        catch
            [xlim, ylim] = getRefLimits(R);
            dx = getCellSizeX(R);
            dy = getCellSizeY(R);
            if hasPropValue(R, 'ColumnsStartFrom', 'west')
                X = xlim(1) + (C - 0.5) .* dx;
            else
                X = xlim(2) - (C - 0.5) .* dx;
            end
            if hasPropValue(R, 'RowsStartFrom', 'north')
                Y = ylim(2) - (Rr - 0.5) .* dy;
            else
                Y = ylim(1) + (Rr - 0.5) .* dy;
            end
        end
    end
end

function [XI, YI] = worldToIntrinsicSafe(R, X, Y)
    if isGeographicRef(R)
        % 输入 X 为经度，Y 为纬度。
        try
            [XI, YI] = geographicToIntrinsic(R, Y, X);
            return;
        catch
            [xlim, ylim] = getRefLimits(R);
            dx = getCellSizeX(R);
            dy = getCellSizeY(R);
            if hasPropValue(R, 'ColumnsStartFrom', 'west')
                XI = (X - xlim(1)) ./ dx + 0.5;
            else
                XI = (xlim(2) - X) ./ dx + 0.5;
            end
            if hasPropValue(R, 'RowsStartFrom', 'north')
                YI = (ylim(2) - Y) ./ dy + 0.5;
            else
                YI = (Y - ylim(1)) ./ dy + 0.5;
            end
            return;
        end
    else
        try
            [XI, YI] = worldToIntrinsic(R, X, Y);
            return;
        catch
            [xlim, ylim] = getRefLimits(R);
            dx = getCellSizeX(R);
            dy = getCellSizeY(R);
            if hasPropValue(R, 'ColumnsStartFrom', 'west')
                XI = (X - xlim(1)) ./ dx + 0.5;
            else
                XI = (xlim(2) - X) ./ dx + 0.5;
            end
            if hasPropValue(R, 'RowsStartFrom', 'north')
                YI = (ylim(2) - Y) ./ dy + 0.5;
            else
                YI = (Y - ylim(1)) ./ dy + 0.5;
            end
        end
    end
end

function tf = hasPropValue(R, propName, targetValue)
    tf = false;
    if isprop(R, propName)
        try
            tf = strcmpi(string(R.(propName)), string(targetValue));
        catch
            tf = false;
        end
    end
end

function [FlowDir, DownIdx] = computeD8FlowDirection(DEM, valid, cellSizeX, cellSizeY)
    [m, n] = size(DEM);
    idxMat = reshape(uint32(1:m*n), m, n);

    DownIdx = zeros(m, n, 'uint32');
    FlowDir = zeros(m, n, 'uint8');
    maxSlope = -inf(m, n);

    % D8 编码：1 E, 2 SE, 3 S, 4 SW, 5 W, 6 NW, 7 N, 8 NE
    dirs = [ 0  1 cellSizeX;
             1  1 hypot(cellSizeX, cellSizeY);
             1  0 cellSizeY;
             1 -1 hypot(cellSizeX, cellSizeY);
             0 -1 cellSizeX;
            -1 -1 hypot(cellSizeX, cellSizeY);
            -1  0 cellSizeY;
            -1  1 hypot(cellSizeX, cellSizeY)];

    for k = 1:8
        dr = dirs(k,1);
        dc = dirs(k,2);
        dist = dirs(k,3);

        rSrc = max(1, 1-dr) : min(m, m-dr);
        cSrc = max(1, 1-dc) : min(n, n-dc);
        rNbr = rSrc + dr;
        cNbr = cSrc + dc;

        zSrc = DEM(rSrc, cSrc);
        zNbr = DEM(rNbr, cNbr);
        ok = valid(rSrc, cSrc) & valid(rNbr, cNbr);
        slope = (zSrc - zNbr) ./ dist;

        cond = ok & slope > 0 & slope > maxSlope(rSrc, cSrc);

        tmpMax = maxSlope(rSrc, cSrc);
        tmpDown = DownIdx(rSrc, cSrc);
        tmpDir = FlowDir(rSrc, cSrc);
        tmpNbrIdx = idxMat(rNbr, cNbr);

        tmpMax(cond) = slope(cond);
        tmpDown(cond) = tmpNbrIdx(cond);
        tmpDir(cond) = uint8(k);

        maxSlope(rSrc, cSrc) = tmpMax;
        DownIdx(rSrc, cSrc) = tmpDown;
        FlowDir(rSrc, cSrc) = tmpDir;
    end

    FlowDir(~valid) = 0;
    DownIdx(~valid) = 0;
end

function FlowAcc = computeFlowAccumulation(DEM, valid, DownIdx)
    totalN = numel(DEM);
    FlowAcc = zeros(totalN, 1, 'single');
    v = valid(:);
    FlowAcc(v) = 1;

    validIdx = find(v);
    [~, orderLocal] = sort(DEM(validIdx), 'descend');
    order = validIdx(orderLocal);
    downVec = double(DownIdx(:));

    fprintf('    Flow accumulation: processing %d valid cells...\n', numel(order));
    for ii = 1:numel(order)
        idx = order(ii);
        d = downVec(idx);
        if d > 0
            FlowAcc(d) = FlowAcc(d) + FlowAcc(idx);
        end
    end

    FlowAcc = reshape(FlowAcc, size(DEM));
    FlowAcc(~valid) = NaN;
end

function BasinID = computeBasinIDFromDownstream(DEM, valid, DownIdx, cellSize, minAreaKm2)
    totalN = numel(DEM);
    v = valid(:);
    downVec = double(DownIdx(:));
    terminal = zeros(totalN, 1, 'uint32');

    validIdx = find(v);
    [~, orderLocal] = sort(DEM(validIdx), 'ascend');
    order = validIdx(orderLocal);

    fprintf('    Basin tracing: processing %d valid cells...\n', numel(order));
    for ii = 1:numel(order)
        idx = order(ii);
        d = downVec(idx);
        if d == 0
            terminal(idx) = uint32(idx);
        else
            td = terminal(d);
            if td == 0
                terminal(idx) = uint32(d);
            else
                terminal(idx) = td;
            end
        end
    end

    validTerm = double(terminal(terminal > 0));
    [u, ~, ic] = unique(validTerm);
    counts = accumarray(ic, 1);

    minPixels = max(1, round(minAreaKm2 * 1e6 / (cellSize * cellSize)));
    keep = counts >= minPixels;
    uKeep = u(keep);

    terminalToBasin = zeros(totalN, 1, 'uint32');
    terminalToBasin(uKeep) = uint32(1:numel(uKeep));

    BasinVec = zeros(totalN, 1, 'uint32');
    t = double(terminal);
    mask = t > 0;
    BasinVec(mask) = terminalToBasin(t(mask));
    BasinID = reshape(BasinVec, size(DEM));
    BasinID(~valid) = 0;
end

function SlopeN = computeSlopeN(DEM, valid, cellSizeX, cellSizeY)
    DEM2 = DEM;
    medv = median(DEM2(valid), 'omitnan');
    DEM2(~valid) = medv;
    [dzdy, dzdx] = gradient(DEM2, cellSizeY, cellSizeX);
    SlopeDeg = atan(sqrt(dzdx.^2 + dzdy.^2)) .* 180 ./ pi;
    SlopeDeg(~valid) = NaN;
    SlopeN = normalize01(SlopeDeg, valid, false);
end

function Y = normalize01(X, valid, invertFlag)
    X = double(X);
    X(~valid) = NaN;
    vals = X(valid & isfinite(X));
    if isempty(vals) || max(vals) == min(vals)
        Y = zeros(size(X));
        Y(~valid) = NaN;
        return;
    end

    p2 = prctile(vals, 2);
    p98 = prctile(vals, 98);
    if p98 <= p2
        p2 = min(vals);
        p98 = max(vals);
    end

    X(X < p2) = p2;
    X(X > p98) = p98;
    Y = (X - p2) ./ (p98 - p2);

    if invertFlag
        Y = 1 - Y;
    end
    Y(~valid) = NaN;
end

function BaseCost = buildBaseCost(env, valid, cfg, c)
    numerator = 1 ...
        + c.wSlope  .* env.SlopeN ...
        + c.wFreeze .* env.FreezeN ...
        + c.wSoil   .* env.SoilResN;

    denominator = cfg.epsilon ...
        + c.wFlow .* env.FlowAccN ...
        + c.wGW   .* env.GWSensN;

    BaseCost = numerator ./ denominator;
    BaseCost(~valid) = NaN;

    vals = BaseCost(valid & isfinite(BaseCost));
    medv = median(vals, 'omitnan');
    if ~isfinite(medv) || medv <= 0
        medv = 1;
    end

    % 中位数归一，使有效距离数量级仍接近真实距离。
    BaseCost = BaseCost ./ medv;
    BaseCost = clampAndFillCost(BaseCost, valid, cfg.cost_min, cfg.cost_max);
end

function Cost = clampAndFillCost(Cost, valid, cmin, cmax)
    Cost(~valid) = NaN;
    Cost(Cost < cmin) = cmin;
    Cost(Cost > cmax) = cmax;
    Cost(~isfinite(Cost)) = cmax;
end

function T = readParamsCSV(filename)
    if ~exist(filename, 'file')
        error('未找到 params.csv：%s', filename);
    end

    opts = detectImportOptions(filename);
    opts.VariableNamingRule = 'preserve';
    T = readtable(filename, opts);

    if isempty(T)
        error('params.csv 为空。');
    end
end

function S0 = getS0FromParams(T, mineID, rowIndex)
    names = string(T.Properties.VariableNames);
    lowerNames = lower(names);

    s0Candidates = ["params.S0", "params_S0", "S0", "s0", "SourceStrength", "source_strength", "Intensity", "intensity"];
    s0Col = [];
    for k = 1:numel(s0Candidates)
        hit = find(lowerNames == lower(s0Candidates(k)), 1);
        if ~isempty(hit)
            s0Col = hit;
            break;
        end
    end

    if isempty(s0Col)
        error('params.csv 中未找到 params.S0 或 S0 列。');
    end

    idCandidates = ["FID", "FID_Key", "Id", "ID", "id", "MineID", "mine_id", "ObjectID", "OBJECTID"];
    idCol = [];
    for k = 1:numel(idCandidates)
        hit = find(lowerNames == lower(idCandidates(k)), 1);
        if ~isempty(hit)
            idCol = hit;
            break;
        end
    end

    useRow = rowIndex;
    if ~isempty(idCol)
        ids = T{:, idCol};
        if iscell(ids) || isstring(ids)
            ids = double(str2double(string(ids)));
        end
        hit = find(ids == mineID, 1);
        if ~isempty(hit)
            useRow = hit;
        end
    end

    if useRow > height(T)
        error('params.csv 行数少于矿区点数量，且无法按 ID 匹配。');
    end

    val = T{useRow, s0Col};
    if iscell(val); val = val{1}; end
    if isstring(val) || ischar(val); val = str2double(val); end

    if ~isnumeric(val) || ~isfinite(val)
        error('第 %d 个矿区的 params.S0 不是有效数值。', rowIndex);
    end
    S0 = double(val);
end

function id = getShapeID(s, i)
    id = [];
    fields = {'FID','FID_Key','Id','ID','id','MineID','OBJECTID','ObjectID'};
    for k = 1:numel(fields)
        if isfield(s, fields{k})
            id = s.(fields{k});
            break;
        end
    end
    if isempty(id)
        id = i;
    end
    if ischar(id) || isstring(id)
        id = str2double(string(id));
    end
    if ~isfinite(id)
        id = i;
    end
end

function [sourceMask, row0, col0, xp0, yp0] = makeSourceMaskFromShape(s, R, projObj, cfg, cellSize)
    sourceMask = false(R.RasterSize);
    row0 = NaN; col0 = NaN; xp0 = NaN; yp0 = NaN;

    if ~isfield(s, 'X') || ~isfield(s, 'Y')
        return;
    end

    x = s.X(:);
    y = s.Y(:);
    keep = isfinite(x) & isfinite(y);
    x = x(keep);
    y = y(keep);
    if isempty(x)
        return;
    end

    % 判断是否为经纬度坐标。
    isGeo = max(abs(x)) <= 180 && max(abs(y)) <= 90;
    if isGeo
        [xp, yp] = projfwd(projObj, y, x);
    else
        xp = x;
        yp = y;
    end

    % 当前需求为点位。若传入的是面，则取几何中心作为源点。
    xp0 = mean(xp, 'omitnan');
    yp0 = mean(yp, 'omitnan');

    try
        [colF, rowF] = worldToIntrinsic(R, xp0, yp0);
    catch
        [colF, rowF] = worldToIntrinsicSafe(R, xp0, yp0);
    end

    row0 = round(rowF);
    col0 = round(colF);

    if row0 < 1 || row0 > R.RasterSize(1) || col0 < 1 || col0 > R.RasterSize(2)
        return;
    end

    bufPix = max(1, ceil(cfg.source_buffer_m / cellSize));
    r1 = max(1, row0 - bufPix);
    r2 = min(R.RasterSize(1), row0 + bufPix);
    c1 = max(1, col0 - bufPix);
    c2 = min(R.RasterSize(2), col0 + bufPix);

    [rr, cc] = ndgrid(r1:r2, c1:c2);
    dist = sqrt(((rr - rowF) .* getCellSizeY(R)).^2 + ((cc - colF) .* getCellSizeX(R)).^2);
    localMask = dist <= cfg.source_buffer_m;

    if ~any(localMask(:))
        localMask(round(numel(localMask)/2)) = true;
    end

    sourceMask(r1:r2, c1:c2) = localMask;
end

function [rowIdx, colIdx] = cropIndexByMask(mask, buffer_m, cellSize, rasterSize)
    [rr, cc] = find(mask);
    if isempty(rr)
        rowIdx = [];
        colIdx = [];
        return;
    end

    bufPix = ceil(buffer_m / cellSize);
    r1 = max(1, min(rr) - bufPix);
    r2 = min(rasterSize(1), max(rr) + bufPix);
    c1 = max(1, min(cc) - bufPix);
    c2 = min(rasterSize(2), max(cc) + bufPix);

    rowIdx = r1:r2;
    colIdx = c1:c2;
end

function sourceBasin = getSourceBasin(BasinID, sourceMask, valid)
    vals = BasinID(sourceMask & valid);
    vals = vals(vals > 0);
    if isempty(vals)
        sourceBasin = 0;
    else
        sourceBasin = double(mode(vals));
    end
end

function st = computeCaseStats(HydroSum, EuclideanSum, valid, cellSize, c)
    H = double(HydroSum);
    E = double(EuclideanSum);
    H(~valid) = NaN;
    E(~valid) = NaN;

    hvals = H(isfinite(H) & H > 0);
    evals = E(isfinite(E) & E > 0);

    st = struct();
    st.CaseName = string(c.name);
    st.Rh_km = c.Rh_km;
    st.wSlope = c.wSlope;
    st.wFlow = c.wFlow;
    st.wBasin = c.wBasin;
    st.wGW = c.wGW;
    st.wFreeze = c.wFreeze;
    st.wSoil = c.wSoil;

    st.HydroTotalArea_km2 = numel(hvals) * cellSize * cellSize / 1e6;
    st.EuclideanTotalArea_km2 = numel(evals) * cellSize * cellSize / 1e6;
    st.HydroMean = safeMean(hvals);
    st.EuclideanMean = safeMean(evals);
    st.HydroMax = safeMax(hvals);
    st.EuclideanMax = safeMax(evals);

    if isempty(hvals)
        st.HydroTop20Threshold = NaN;
        st.HydroTop20Area_km2 = NaN;
    else
        thr = prctile(hvals, 80);
        st.HydroTop20Threshold = thr;
        st.HydroTop20Area_km2 = sum(H(:) >= thr) * cellSize * cellSize / 1e6;
    end

    if isempty(evals)
        st.EuclideanTop20Threshold = NaN;
        st.EuclideanTop20Area_km2 = NaN;
    else
        thr = prctile(evals, 80);
        st.EuclideanTop20Threshold = thr;
        st.EuclideanTop20Area_km2 = sum(E(:) >= thr) * cellSize * cellSize / 1e6;
    end
end

function J = computeJaccardTop20(cfg, cases, valid)
    baseFile = fullfile(cfg.output_root, 'BASE', 'Final_HydroConstrained_Sum.tif');
    if ~exist(baseFile, 'file')
        error('未找到基准结果：%s', baseFile);
    end

    [Base, ~] = readgeoraster(baseFile);
    Base = double(Base);
    Base(~valid) = NaN;
    baseVals = Base(isfinite(Base) & Base > 0);
    if isempty(baseVals)
        error('BASE 结果无有效值。');
    end
    baseThr = prctile(baseVals, 80);
    baseHigh = Base >= baseThr;

    out = struct([]);
    for i = 1:numel(cases)
        c = cases(i);
        f = fullfile(cfg.output_root, c.name, 'Final_HydroConstrained_Sum.tif');
        if ~exist(f, 'file')
            continue;
        end
        [Z, ~] = readgeoraster(f);
        Z = double(Z);
        Z(~valid) = NaN;
        vals = Z(isfinite(Z) & Z > 0);

        row = struct();
        row.CaseName = string(c.name);
        if isempty(vals)
            row.Top20Threshold = NaN;
            row.JaccardTop20 = NaN;
            row.OverlapRatioToBase = NaN;
        else
            thr = prctile(vals, 80);
            high = Z >= thr;
            inter = sum(baseHigh(:) & high(:));
            uni = sum(baseHigh(:) | high(:));
            baseN = sum(baseHigh(:));
            row.Top20Threshold = thr;
            row.JaccardTop20 = inter / max(uni, 1);
            row.OverlapRatioToBase = inter / max(baseN, 1);
        end
        out = appendStruct(out, row);
    end

    J = struct2table(out);
end

function safeGeotiffwrite(filename, Z, R, epsgCode)
    try
        geotiffwrite(filename, Z, R, 'CoordRefSysCode', epsgCode);
    catch ME
        warning('带 EPSG 写出失败，改为不带 EPSG 写出：%s', ME.message);
        geotiffwrite(filename, Z, R);
    end
end

function y = safeMean(x)
    if isempty(x)
        y = NaN;
    else
        y = mean(double(x), 'omitnan');
    end
end

function y = safeMax(x)
    if isempty(x)
        y = NaN;
    else
        y = max(double(x), [], 'omitnan');
    end
end

function S = appendStruct(S, x)
    if isempty(S)
        S = x;
    else
        S(end+1) = x;
    end
end
