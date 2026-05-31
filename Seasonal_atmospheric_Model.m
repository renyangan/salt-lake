%% Seasonal_Atmospheric_Advection_AtmosOnly_v6_GlobalOverlay.m
% 季节风场加权大气平流扰动场计算，大气传输-only 版本
%


clc; clear; close all;

%% ================== 1. 参数与配置 ==================
shp_filename  = 'Mining.shp';
xlsx_filename = 'params.xlsx';
output_dir    = 'Result_Rasters_AtmosOnly_SeasonalWindy';

Target_EPSG = 32646;     % WGS 84 / UTM zone 46N
pixel_size  = 250;       % 栅格分辨率，单位：m

% ---------- 默认矿区参数 ----------
default_params.S0         = 0.8;    % 初始扰动源强
default_params.R_max      = 20;     % 保留用于兼容 params.xlsx，不参与大气场计算
default_params.Lambda_min = 0.1;    % 大气顺风向最小衰减系数
default_params.V_main     = 5.0;    % 用于保持原模型椭圆偏心率
default_params.V_side     = 2.0;

% 如果 params.xlsx 中没有 EPW 文件列，则默认使用该文件
default_epw_file = 'CHN_XJ_Lumaringbo.552480_TMYx.epw';

% EPW 文件搜索目录。按需增加，例如 'weather_data' 或绝对路径。
cfg.epw_search_dirs = {'.', 'EPW', 'epw', 'Weather', 'weather', 'Met', 'met'};

% ---------- 季节风场参数 ----------
cfg.season_names = {'Spring','Summer','Autumn','Winter'};
cfg.season_months = { [3 4 5], [6 7 8], [9 10 11], [12 1 2] };

cfg.sector_names = {'N','NNE','NE','ENE','E','ESE','SE','SSE', ...
                    'S','SSW','SW','WSW','W','WNW','NW','NNW'};
cfg.sector_centers = 0:22.5:337.5;  % 气象风向角，0=N，90=E

cfg.calm_threshold = 0.0;     % 静风阈值，m/s
cfg.dust_threshold = 5.0;     % 起尘或强风阈值，m/s，可做敏感性分析
cfg.weight_power   = 2.0;     % 超阈值风速权重指数，建议 2；也可测试 3
cfg.wind_dir_is_from = true;  % EPW 风向为“风从哪里来”，扩散羽需加 180°

% ---------- 物理场控制 ----------
cut_off_val = 0.002;          % 小于该值的扰动强度置零
advection_strength = 4.0;     % 背风向衰减增强系数，保留原模型逻辑

% ---------- 输出控制 ----------
save_individual_final            = true;   % 输出每个矿区的最终季节加权大气传输场
save_individual_season_contrib   = false;  % 一般不建议输出，会生成 64 个季节单矿区文件
save_global_season_contribution  = true;   % 输出叠加后的四季贡献场
save_global_final                = true;   % 输出叠加后的综合大气传输场
write_summary_csv                = true;

% 写出 GeoTIFF 时，将 0 转为 NaN，作为无大气传输影响区
output_zero_as_nan = true;

if ~exist(output_dir, 'dir'); mkdir(output_dir); end

%% ================== 2. 数据加载 ==================
try
    mining_shapes = shaperead(shp_filename);
    fprintf('Shapefile 加载成功: %d 个图斑\n', length(mining_shapes));
catch ME
    error(['读取 Shapefile 失败: ' ME.message]);
end

try
    proj_obj = projcrs(Target_EPSG);
catch
    error('请安装 Mapping Toolbox，或确认 projcrs/projfwd 可用。');
end

has_excel = false;
param_table = table();

try
    param_table = read_params_table_flexible(xlsx_filename);

    % 兼容表头：FID, params.S0, params.R_max, params.Lambda_min,
    % params.Theta_dom, V_main, V_side, EPW_File。
    if width(param_table) >= 1
        fid_col = find_column_by_alias(param_table.Properties.VariableNames, {'FID','FID_Key','Id','ID'});
        if isempty(fid_col)
            fid_col = 1;
        end
        param_table.Properties.VariableNames{fid_col} = 'FID_Key';
    end

    has_excel = true;
    fprintf('参数表读取成功: %s\n', xlsx_filename);
catch ME
    warning('未读取到 params.xlsx，将使用默认参数和默认 EPW 文件。错误信息: %s', ME.message);
end

%% ================== 3. 第一遍循环：准备站点信息并确定整体输出范围 ==================
site_list = {};
summary_rows = {};
sector_rows  = {};
raster_rows  = {};

global_min_x = inf; global_max_x = -inf;
global_min_y = inf; global_max_y = -inf;

fprintf('----------------------------------------------------\n');
fprintf('第一阶段：读取参数、风场和图斑范围，确定整体叠加网格...\n');

total_shapes = length(mining_shapes);

for i = 1:total_shapes

    s = mining_shapes(i);
    fid = get_shape_fid(s, i);
    file_prefix = sprintf('FID%d_Idx%03d', fid, i);

    fprintf('预处理 (%d/%d): %s\n', i, total_shapes, file_prefix);

    %% ---------- 3.1 参数读取 ----------
    p = default_params;
    epw_file = default_epw_file;

    if has_excel
        idx = find(param_table.FID_Key == fid, 1);
        if ~isempty(idx)
            [p, epw_file] = update_params_from_table(param_table(idx,:), p, epw_file);
        else
            warning('FID=%d 在参数表中未找到，使用默认参数。', fid);
        end
    end

    epw_file_raw = epw_file;
    epw_file = resolve_epw_file(epw_file_raw, cfg.epw_search_dirs);
    if isempty(epw_file)
        warning('未找到 EPW 文件: %s。该图斑跳过。', epw_file_raw);
        continue;
    end

    %% ---------- 3.2 读取并统计季节风场 ----------
    try
        wind = read_epw_wind(epw_file);
    catch ME
        warning('EPW 读取失败: %s。错误信息: %s。该图斑跳过。', epw_file, ME.message);
        continue;
    end

    windStats = calc_seasonal_wind_weights(wind.month, wind.wd, wind.ws, cfg);
    if sum(windStats.W_global(:)) <= 0
        warning('FID=%d 无有效季节风权重，跳过。', fid);
        continue;
    end

    %% ---------- 3.3 坐标转换 ----------
    raw_x = s.X(~isnan(s.X));
    raw_y = s.Y(~isnan(s.Y));
    if isempty(raw_x)
        warning('图斑坐标为空，跳过。');
        continue;
    end

    is_geo = max(abs(raw_x)) < 180;
    if is_geo
        try
            [x_proj, y_proj] = projfwd(proj_obj, raw_y, raw_x);
        catch ME
            warning('经纬度转投影失败: %s，跳过。', ME.message);
            continue;
        end
    else
        x_proj = raw_x;
        y_proj = raw_y;
    end

    warn_state = warning('off', 'all');
    try
        ps = polyshape(x_proj, y_proj, 'KeepCollinearPoints', false);
        if ps.NumHoles > 0
            ps = rmholes(ps);
        end
        if ps.NumRegions > 1
            regs = regions(ps);
            [~, mx] = max(area(regs));
            ps = regs(mx);
        end

        [cx, cy] = centroid(ps);
        [xlim_shp, ylim_shp] = boundingbox(ps);
        min_x_shp = min(xlim_shp(:)); max_x_shp = max(xlim_shp(:));
        min_y_shp = min(ylim_shp(:)); max_y_shp = max(ylim_shp(:));
    catch ME
        warning('polyshape 处理失败: %s，跳过。', ME.message);
        warning(warn_state);
        continue;
    end
    warning(warn_state);

    %% ---------- 3.4 动态画幅，按统一 250 m 网格对齐 ----------
    p.Eccentricity = calc_eccentricity(p.V_main, p.V_side);

    active_v = windStats.sector_mean_ws;
    active_v = active_v(windStats.W_global > 0 & ~isnan(active_v) & active_v > 0);
    if isempty(active_v)
        min_speed_scale = 1.0;
    else
        mean_active_speed = windStats.global_active_mean_ws;
        speed_scale_all = mean_active_speed ./ active_v;
        speed_scale_all = min(max(speed_scale_all, 0.35), 3.0);
        min_speed_scale = min(speed_scale_all);
    end

    min_term = sqrt(1 - p.Eccentricity^2);
    min_lambda_possible = p.Lambda_min * min_speed_scale * min_term;
    if min_lambda_possible <= 0
        min_lambda_possible = p.Lambda_min;
    end

    dist_air_km = -log(cut_off_val / p.S0) / min_lambda_possible;
    buffer_km   = dist_air_km * 1.2;
    buffer_m    = max(buffer_km * 1000, 3000);

    % 对齐到统一网格，保证后续整体叠加不发生像元错位。
    min_x_grid = floor((min_x_shp - buffer_m) / pixel_size) * pixel_size;
    max_x_grid = ceil( (max_x_shp + buffer_m) / pixel_size) * pixel_size;
    min_y_grid = floor((min_y_shp - buffer_m) / pixel_size) * pixel_size;
    max_y_grid = ceil( (max_y_shp + buffer_m) / pixel_size) * pixel_size;

    x_vec = min_x_grid : pixel_size : max_x_grid;
    y_vec = min_y_grid : pixel_size : max_y_grid;

    if isempty(x_vec) || isempty(y_vec)
        warning('动态画幅为空，跳过。');
        continue;
    end

    site = struct();
    site.fid = fid;
    site.shape_index = i;
    site.file_prefix = file_prefix;
    site.epw_file = epw_file;
    site.params = p;
    site.windStats = windStats;
    site.ps = ps;
    site.cx = cx;
    site.cy = cy;
    site.x_vec = x_vec;
    site.y_vec = y_vec;

    site_list{end+1} = site; %#ok<SAGROW>

    global_min_x = min(global_min_x, x_vec(1));
    global_max_x = max(global_max_x, x_vec(end));
    global_min_y = min(global_min_y, y_vec(1));
    global_max_y = max(global_max_y, y_vec(end));

    %% ---------- 3.5 风场统计行 ----------
    if write_summary_csv
        for ss = 1:4
            summary_rows(end+1,:) = { ...
                fid, i, epw_file, cfg.season_names{ss}, ...
                windStats.calm_ratio(ss), ...
                windStats.mean_ws_all(ss), ...
                windStats.mean_ws_active(ss), ...
                windStats.strong_wind_freq(ss), ...
                cfg.sector_names{windStats.dominant_sector_idx(ss)}, ...
                windStats.dominant_from_deg(ss), ...
                mod(windStats.dominant_from_deg(ss) + 180, 360), ...
                windStats.season_weight(ss)}; %#ok<SAGROW>

            for kk = 1:16
                sector_rows(end+1,:) = { ...
                    fid, i, epw_file, cfg.season_names{ss}, ...
                    cfg.sector_names{kk}, cfg.sector_centers(kk), ...
                    windStats.sector_freq(ss,kk), ...
                    windStats.sector_mean_ws(ss,kk), ...
                    windStats.W_global(ss,kk)}; %#ok<SAGROW>
            end
        end
    end
end

if isempty(site_list)
    error('没有任何有效矿区完成预处理，请检查 Shapefile、params.xlsx 和 EPW 文件。');
end

%% ================== 4. 创建整体叠加网格 ==================
x_global = global_min_x : pixel_size : global_max_x;
y_global = global_min_y : pixel_size : global_max_y;

n_rows = numel(y_global);
n_cols = numel(x_global);
cell_count = n_rows * n_cols;

fprintf('----------------------------------------------------\n');
fprintf('整体叠加网格：%d 行 × %d 列，共 %.2f 百万个像元。\n', n_rows, n_cols, cell_count/1e6);

approx_gb = cell_count * 4 * 5 / 1024^3;  % single，1 个综合 + 4 个季节
fprintf('整体叠加数组预计占用约 %.2f GB 内存。\n', approx_gb);
if approx_gb > 6
    warning('整体叠加数组较大。如内存不足，请提高 pixel_size 或改用分块叠加。');
end

F_global_final  = zeros(n_rows, n_cols, 'single');
F_global_season = zeros(n_rows, n_cols, 4, 'single');

%% ================== 5. 第二遍循环：计算单矿区结果并叠加到整体场 ==================
fprintf('----------------------------------------------------\n');
fprintf('第二阶段：计算单矿区大气场，并叠加生成整体大气场...\n');

for n = 1:numel(site_list)

    site = site_list{n};
    fprintf('计算 (%d/%d): %s\n', n, numel(site_list), site.file_prefix);

    x_vec = site.x_vec;
    y_vec = site.y_vec;
    [Xg, Yg] = meshgrid(x_vec, y_vec);
    grid_size = size(Xg);

    %% ---------- 5.1 栅格内外掩膜和距离 ----------
    X_flat = Xg(:);
    Y_flat = Yg(:);

    in_poly_vec = isinterior(site.ps, X_flat, Y_flat);
    in_poly_mask = reshape(in_poly_vec, grid_size);

    dist_px = bwdist(in_poly_mask);
    d_km = (dist_px * pixel_size) ./ 1000;
    mask_outside = ~in_poly_mask;

    %% ---------- 5.2 季节风场加权大气场 ----------
    [F_a_final, F_a_season_contrib, ~] = ...
        build_seasonal_atmospheric_field( ...
            Xg, Yg, d_km, in_poly_mask, mask_outside, site.cx, site.cy, ...
            site.params, site.windStats, cfg, cut_off_val, advection_strength);

    %% ---------- 5.3 输出单矿区最终大气传输场，0 写出前转为 NaN ----------
    R_local = make_raster_ref(x_vec, y_vec, pixel_size);

    if save_individual_final
        name_a = fullfile(output_dir, [site.file_prefix '_A_seasonal_composite.tif']);
        write_tif_safe(name_a, F_a_final, R_local, Target_EPSG, output_zero_as_nan);
        raster_rows(end+1,:) = {site.fid, site.shape_index, site.epw_file, name_a, 'individual final seasonal composite'}; %#ok<SAGROW>
    end

    if save_individual_season_contrib
        for ss = 1:4
            name_s = fullfile(output_dir, sprintf('%s_A_%s_contribution.tif', ...
                site.file_prefix, cfg.season_names{ss}));
            write_tif_safe(name_s, F_a_season_contrib(:,:,ss), R_local, Target_EPSG, output_zero_as_nan);
            raster_rows(end+1,:) = {site.fid, site.shape_index, site.epw_file, name_s, ...
                ['individual ' cfg.season_names{ss} ' contribution']}; %#ok<SAGROW>
        end
    end

    %% ---------- 5.4 叠加到整体大气场。注意这里仍用 0 参与计算，不使用 NaN ----------
    col1 = round((x_vec(1) - x_global(1)) / pixel_size) + 1;
    col2 = col1 + numel(x_vec) - 1;
    row1 = round((y_vec(1) - y_global(1)) / pixel_size) + 1;
    row2 = row1 + numel(y_vec) - 1;

    if row1 < 1 || col1 < 1 || row2 > n_rows || col2 > n_cols
        error('整体叠加索引越界，请检查网格对齐逻辑。FID=%d', site.fid);
    end

    F_global_final(row1:row2, col1:col2) = ...
        F_global_final(row1:row2, col1:col2) + single(F_a_final);

    for ss = 1:4
        F_global_season(row1:row2, col1:col2, ss) = ...
            F_global_season(row1:row2, col1:col2, ss) + single(F_a_season_contrib(:,:,ss));
    end
end

%% ================== 6. 输出整体叠加结果，叠加后 0 转 NaN ==================
fprintf('----------------------------------------------------\n');
fprintf('第三阶段：输出整体叠加大气传输场...\n');

R_global = make_raster_ref(x_global, y_global, pixel_size);

if save_global_final
    name_global = fullfile(output_dir, 'GLOBAL_A_seasonal_composite.tif');
    write_tif_safe(name_global, F_global_final, R_global, Target_EPSG, output_zero_as_nan);
    raster_rows(end+1,:) = {NaN, NaN, 'All matched EPW files', name_global, 'global final seasonal composite'}; %#ok<SAGROW>
    fprintf('整体综合大气场输出完成: %s\n', name_global);
end

if save_global_season_contribution
    for ss = 1:4
        name_global_s = fullfile(output_dir, sprintf('GLOBAL_A_%s_contribution.tif', cfg.season_names{ss}));
        write_tif_safe(name_global_s, F_global_season(:,:,ss), R_global, Target_EPSG, output_zero_as_nan);
        raster_rows(end+1,:) = {NaN, NaN, 'All matched EPW files', name_global_s, ...
            ['global ' cfg.season_names{ss} ' contribution']}; %#ok<SAGROW>
        fprintf('整体%s季节贡献场输出完成: %s\n', cfg.season_names{ss}, name_global_s);
    end
end

%% ================== 7. CSV 输出 ==================
if write_summary_csv && ~isempty(summary_rows)
    Tsum = cell2table(summary_rows, 'VariableNames', { ...
        'FID','ShapeIndex','EPW_File','Season','CalmRatio','MeanWindSpeed_AllHours', ...
        'MeanWindSpeed_ActiveHours','StrongWindFrequency','DominantWindFromSector', ...
        'DominantWindFromDegree','DominantPlumeToDegree','SeasonWeight'});
    writetable(Tsum, fullfile(output_dir, 'Seasonal_Wind_Summary.csv'));

    Tsec = cell2table(sector_rows, 'VariableNames', { ...
        'FID','ShapeIndex','EPW_File','Season','Sector','WindFromDegree', ...
        'SectorFrequency','SectorMeanWindSpeed','GlobalWeight'});
    writetable(Tsec, fullfile(output_dir, 'Seasonal_Sector_Weights.csv'));
end

if ~isempty(raster_rows)
    Tr = cell2table(raster_rows, 'VariableNames', { ...
        'FID','ShapeIndex','EPW_File','RasterPath','RasterType'});
    writetable(Tr, fullfile(output_dir, 'Raster_Output_List.csv'));
end

disp('----------------------------------------------------');
disp('季节风场加权大气平流计算完成。');
disp(['结果目录: ' output_dir]);

%% ========================================================================
%% ============================ 本地函数区 ================================
%% ========================================================================

function fid = get_shape_fid(s, i)
    fid = [];
    if isfield(s, 'FID')
        fid = s.FID;
    elseif isfield(s, 'Id')
        fid = s.Id;
    elseif isfield(s, 'ID')
        fid = s.ID;
    end
    if isempty(fid)
        fid = i - 1;
    end
    if ischar(fid) || isstring(fid)
        fid = str2double(fid);
    end
end

function T = read_params_table_flexible(xlsx_filename)
    % 优先保留原始列名，避免 params.S0 被强制改名造成识别问题。
    % 若旧版 MATLAB 不支持 VariableNamingRule，则自动回退。

    if contains(xlsx_filename, '.csv') || exist([xlsx_filename ' - Sheet1.csv'], 'file')
        real_file = xlsx_filename;
        if ~exist(real_file, 'file')
            real_file = [xlsx_filename ' - Sheet1.csv'];
        end
    else
        real_file = xlsx_filename;
    end

    try
        opts = detectImportOptions(real_file, 'VariableNamingRule', 'preserve');
        T = readtable(real_file, opts);
    catch
        opts = detectImportOptions(real_file);
        T = readtable(real_file, opts);
    end
end

function idx = find_column_by_alias(vars, aliases)
    vars_norm = cellfun(@normalize_colname, vars, 'UniformOutput', false);
    aliases_norm = cellfun(@normalize_colname, aliases, 'UniformOutput', false);
    idx = [];
    for j = 1:numel(aliases_norm)
        tmp = find(strcmp(vars_norm, aliases_norm{j}), 1);
        if ~isempty(tmp)
            idx = tmp;
            return;
        end
    end
end

function s = normalize_colname(x)
    % 将列名归一化。例：params.S0、params_S0、params S0 均变为 paramss0。
    s = lower(char(string(x)));
    s = regexprep(s, '[^a-z0-9]', '');
end

function [p, epw_file] = update_params_from_table(row, p, epw_file)

    vars = row.Properties.VariableNames;

    % 优先按列名读取。兼容原表头和 MATLAB 自动修改后的表头。
    p.S0         = read_named_value(row, vars, {'params.S0','params_S0','paramss0','S0','source','source_strength'}, p.S0);
    p.R_max      = read_named_value(row, vars, {'params.R_max','params_R_max','paramsrmax','R_max','Rmax','radius','R'}, p.R_max);
    p.Lambda_min = read_named_value(row, vars, {'params.Lambda_min','params_Lambda_min','paramslambdamin','Lambda_min','Lambdamin','Lambda'}, p.Lambda_min);
    p.V_main     = read_named_value(row, vars, {'V_main','Vmain','mainwind','main_ws'}, p.V_main);
    p.V_side     = read_named_value(row, vars, {'V_side','Vside','sidewind','side_ws'}, p.V_side);

    % Theta_dom 在季节风场模型中不再作为唯一控制风向，保留读取只为记录和兼容旧表。
    p.Theta_dom  = read_named_value(row, vars, {'params.Theta_dom','params_Theta_dom','paramsthetadom','Theta_dom','Thetadom'}, NaN);

    % 兼容原代码的第 2 到第 7 列格式：S0, R_max, Lambda_min, Theta_dom, V_main, V_side。
    try
        if width(row) >= 7
            vals = table2array(row(1, 2:7));
            vals = double(vals);
            if numel(vals) >= 6
                if ~isnan(vals(1)); p.S0 = vals(1); end
                if ~isnan(vals(2)); p.R_max = vals(2); end
                if ~isnan(vals(3)); p.Lambda_min = vals(3); end
                if ~isnan(vals(4)); p.Theta_dom = vals(4); end
                if ~isnan(vals(5)); p.V_main = vals(5); end
                if ~isnan(vals(6)); p.V_side = vals(6); end
            end
        end
    catch
        % 如果列中包含文本，则跳过位置读取。
    end

    % EPW 文件列。你现在的列名是 EPW_File。
    epw_candidates = {'EPW_File','epw_file','EPW','epw','weatherfile','weather_file','met_file','wind_file'};
    idx = find_column_by_alias(vars, epw_candidates);
    if ~isempty(idx)
        val = row{1, idx};
        if iscell(val); val = val{1}; end
        if isstring(val) || ischar(val)
            val = strtrim(char(string(val)));
            if ~isempty(val)
                epw_file = val;
            end
        end
    end
end

function val = read_named_value(row, vars, aliases, default_val)
    val = default_val;
    idx = find_column_by_alias(vars, aliases);
    if ~isempty(idx)
        try
            tmp = row{1, idx};
            if iscell(tmp); tmp = tmp{1}; end
            if isstring(tmp) || ischar(tmp)
                tmp = str2double(strtrim(char(string(tmp))));
            else
                tmp = double(tmp);
            end
            if ~isnan(tmp)
                val = tmp;
            end
        catch
        end
    end
end

function epw_path = resolve_epw_file(epw_raw, search_dirs)
    % 允许 params.xlsx 中 EPW_File 不写 .epw 后缀。
    % 允许文件名前后存在空格。
    % 搜索顺序：原始路径、补 .epw、补 .EPW、若干常见子文件夹。

    epw_path = '';
    if ismissing(string(epw_raw))
        return;
    end

    raw = strtrim(char(string(epw_raw)));
    if isempty(raw)
        return;
    end

    candidates = {};
    candidates{end+1} = raw;

    [pname, fname, ext] = fileparts(raw);
    if isempty(ext)
        candidates{end+1} = [raw '.epw'];
        candidates{end+1} = [raw '.EPW'];
    end

    for dd = 1:numel(search_dirs)
        base_dir = search_dirs{dd};
        if isempty(pname)
            if isempty(ext)
                candidates{end+1} = fullfile(base_dir, [fname '.epw']); %#ok<AGROW>
                candidates{end+1} = fullfile(base_dir, [fname '.EPW']); %#ok<AGROW>
            else
                candidates{end+1} = fullfile(base_dir, [fname ext]); %#ok<AGROW>
            end
        end
    end

    candidates = unique(candidates, 'stable');
    for j = 1:numel(candidates)
        c = strtrim(candidates{j});
        if isfile(c)
            epw_path = c;
            return;
        end
    end

    % 最后尝试模糊匹配。只适用于没有路径的文件名。
    if isempty(pname)
        for dd = 1:numel(search_dirs)
            base_dir = search_dirs{dd};
            pat = fullfile(base_dir, [fname '*.epw']);
            D = dir(pat);
            if ~isempty(D)
                epw_path = fullfile(D(1).folder, D(1).name);
                return;
            end
            pat = fullfile(base_dir, [fname '*.EPW']);
            D = dir(pat);
            if ~isempty(D)
                epw_path = fullfile(D(1).folder, D(1).name);
                return;
            end
        end
    end
end

function e = calc_eccentricity(v_main, v_side)
    real_v_max = max(v_main, v_side);
    real_v_min = min(v_main, v_side);

    if real_v_max <= 0
        e = 0;
    else
        e = sqrt(1 - (real_v_min / real_v_max)^2);
    end

    if e > 0.99
        e = 0.99;
    end
    if e < 0
        e = 0;
    end
end

function wind = read_epw_wind(filename)
    % EPW 标准数据列：第 2 列为月份，第 21 列为风向，第 22 列为风速。
    % 逐行解析，避免不同 MATLAB 版本中 textscan + TreatAsEmpty 的兼容性问题。

    if ~isfile(filename)
        error('未找到文件: %s', filename);
    end

    fid = fopen(filename, 'r');
    if fid < 0
        error('无法打开文件: %s', filename);
    end

    found_data_periods = false;
    while ~feof(fid)
        tline = fgetl(fid);
        if ischar(tline) && contains(tline, 'DATA PERIODS')
            fgetl(fid);
            found_data_periods = true;
            break;
        end
    end

    if ~found_data_periods
        fclose(fid);
        error('未在 EPW 文件中找到 DATA PERIODS 标记: %s', filename);
    end

    month = [];
    wd    = [];
    ws    = [];

    while ~feof(fid)
        tline = fgetl(fid);
        if ~ischar(tline) || isempty(strtrim(tline))
            continue;
        end

        parts = strsplit(tline, ',');
        if numel(parts) < 22
            continue;
        end

        m_val  = str2double(strtrim(parts{2}));
        wd_val = str2double(strtrim(parts{21}));
        ws_val = str2double(strtrim(parts{22}));

        month(end+1,1) = m_val; %#ok<AGROW>
        wd(end+1,1)    = wd_val; %#ok<AGROW>
        ws(end+1,1)    = ws_val; %#ok<AGROW>
    end

    fclose(fid);

    valid = ~isnan(month) & ~isnan(wd) & ~isnan(ws) & month >= 1 & month <= 12;
    month = month(valid);
    wd    = wd(valid);
    ws    = ws(valid);

    if isempty(month)
        error('EPW 文件中没有读到有效的月份、风向和风速数据: %s', filename);
    end

    valid2 = wd >= 0 & wd <= 360 & ws >= 0;
    wind.month = month(valid2);
    wind.wd    = wd(valid2);
    wind.ws    = ws(valid2);

    if isempty(wind.month)
        error('EPW 风场数据全部无效: %s', filename);
    end
end

function stats = calc_seasonal_wind_weights(month, wd, ws, cfg)

    valid_idx = ~isnan(month) & ~isnan(wd) & ~isnan(ws) & month >= 1 & month <= 12;
    month = month(valid_idx);
    wd    = wd(valid_idx);
    ws    = ws(valid_idx);

    nS = 4;
    nK = 16;

    sector_freq       = zeros(nS, nK);
    sector_mean_ws    = nan(nS, nK);
    raw_weight        = zeros(nS, nK);
    calm_ratio        = zeros(nS, 1);
    mean_ws_all       = nan(nS, 1);
    mean_ws_active    = nan(nS, 1);
    strong_freq       = zeros(nS, 1);
    dominant_idx      = ones(nS, 1);
    dominant_from_deg = nan(nS, 1);

    for ss = 1:nS
        smask = ismember(month, cfg.season_months{ss});
        total_hours = sum(smask);

        if total_hours == 0
            continue;
        end

        ws_s = ws(smask);
        wd_s = mod(wd(smask), 360);

        calm_mask = ws_s <= cfg.calm_threshold;
        active_mask = ws_s > cfg.calm_threshold;

        calm_ratio(ss) = sum(calm_mask) / total_hours;
        mean_ws_all(ss) = mean(ws_s, 'omitnan');
        strong_freq(ss) = sum(ws_s >= cfg.dust_threshold) / total_hours;

        if any(active_mask)
            wd_active = wd_s(active_mask);
            ws_active = ws_s(active_mask);
            mean_ws_active(ss) = mean(ws_active, 'omitnan');

            sector_indices = floor(mod(wd_active + 11.25, 360) / 22.5) + 1;

            for kk = 1:nK
                kmask = sector_indices == kk;
                sector_freq(ss, kk) = sum(kmask) / total_hours;

                if any(kmask)
                    sector_mean_ws(ss, kk) = mean(ws_active(kmask), 'omitnan');
                    excess = max(ws_active(kmask) - cfg.dust_threshold, 0);
                    raw_weight(ss, kk) = sum(excess .^ cfg.weight_power);
                end
            end

            counts = histcounts(sector_indices, 1:17);
            [~, dom] = max(counts);
            dominant_idx(ss) = dom;
            dom_angles = wd_active(sector_indices == dom);
            dominant_from_deg(ss) = circular_mean_degree(dom_angles);
        end
    end

    % 如果超阈值强风权重全为 0，则回退为 频率 × 平均风速。
    if sum(raw_weight(:)) <= 0
        fallback = sector_freq .* sector_mean_ws;
        fallback(isnan(fallback)) = 0;

        if sum(fallback(:)) <= 0
            fallback = sector_freq;
        end

        raw_weight = fallback;
    end

    W_global = raw_weight ./ sum(raw_weight(:));
    W_global(isnan(W_global)) = 0;
    season_weight = sum(W_global, 2);

    all_active = ws > cfg.calm_threshold;
    if any(all_active)
        global_active_mean_ws = mean(ws(all_active), 'omitnan');
    else
        global_active_mean_ws = mean(ws, 'omitnan');
    end

    stats.W_global              = W_global;
    stats.season_weight         = season_weight;
    stats.sector_freq           = sector_freq;
    stats.sector_mean_ws        = sector_mean_ws;
    stats.calm_ratio            = calm_ratio;
    stats.mean_ws_all           = mean_ws_all;
    stats.mean_ws_active        = mean_ws_active;
    stats.strong_wind_freq      = strong_freq;
    stats.dominant_sector_idx   = dominant_idx;
    stats.dominant_from_deg     = dominant_from_deg;
    stats.global_active_mean_ws = global_active_mean_ws;
end

function deg = circular_mean_degree(angles)
    if isempty(angles)
        deg = NaN;
        return;
    end

    sin_sum = sum(sind(angles), 'omitnan');
    cos_sum = sum(cosd(angles), 'omitnan');
    deg = atan2d(sin_sum, cos_sum);

    if deg < 0
        deg = deg + 360;
    end
end

function [F_final, F_season_contrib, F_season_shape] = build_seasonal_atmospheric_field( ...
    Xg, Yg, d_km, in_poly_mask, mask_outside, cx, cy, ...
    p, windStats, cfg, cut_off_val, advection_strength)

    grid_size = size(Xg);

    F_final = zeros(grid_size);
    F_season_contrib = zeros([grid_size 4]);
    F_season_shape   = zeros([grid_size 4]);

    theta_grid = atan2(Yg - cy, Xg - cx);  % 数学角，0=East，逆时针为正

    avg_active_speed = windStats.global_active_mean_ws;
    if isnan(avg_active_speed) || avg_active_speed <= 0
        avg_active_speed = 1.0;
    end

    for ss = 1:4

        season_shape_tmp = zeros(grid_size);
        season_weight_sum = sum(windStats.W_global(ss,:));

        for kk = 1:16
            w = windStats.W_global(ss, kk);

            if w <= 0
                continue;
            end

            % EPW 风向通常是“风从哪里来”。扩散羽方向为“风吹向哪里”。
            wind_from_met = cfg.sector_centers(kk);
            if cfg.wind_dir_is_from
                plume_to_met = mod(wind_from_met + 180, 360);
            else
                plume_to_met = wind_from_met;
            end

            plume_rad = deg2rad(90 - plume_to_met);  % 气象角转数学角
            angle_diff = atan2(sin(theta_grid - plume_rad), cos(theta_grid - plume_rad));

            v_sk = windStats.sector_mean_ws(ss, kk);
            if isnan(v_sk) || v_sk <= 0
                v_sk = avg_active_speed;
            end

            % 风速越大，衰减越慢；限制缩放范围，避免极端值导致场域过大或过小。
            speed_scale = avg_active_speed / (v_sk + eps);
            speed_scale = min(max(speed_scale, 0.35), 3.0);

            term_shape = sqrt(1 - p.Eccentricity^2 .* cos(angle_diff).^2);
            wind_factor = 1 + advection_strength .* (1 - cos(angle_diff)) ./ 2;
            k_final = p.Lambda_min .* speed_scale .* term_shape .* wind_factor;

            sector_field = zeros(grid_size);
            sector_field(in_poly_mask) = p.S0;

            val = p.S0 .* exp(-k_final(mask_outside) .* d_km(mask_outside));
            sector_field(mask_outside) = val;
            sector_field(sector_field < cut_off_val) = 0;

            % 年度最终复合场：全球季节-方向权重
            F_final = F_final + w .* sector_field;

            % 四季贡献场：四个季节相加等于最终场
            F_season_contrib(:,:,ss) = F_season_contrib(:,:,ss) + w .* sector_field;

            % 四季形态场：单季权重归一，仅用于展示季节扩散形态。
            if season_weight_sum > 0
                season_shape_tmp = season_shape_tmp + (w / season_weight_sum) .* sector_field;
            end
        end

        F_season_shape(:,:,ss) = season_shape_tmp;
    end

    % 保持源区强度与原模型一致。
    F_final(in_poly_mask) = p.S0;
    F_final(F_final < cut_off_val) = 0;

    % 为保证四个季节贡献场相加后与综合场一致，
    % 综合场已经被截断为 0 的位置，四季贡献场也同步置 0。
    zero_final_mask = F_final == 0;

    for ss = 1:4
        tmp = F_season_contrib(:,:,ss);
        tmp(tmp < 0) = 0;
        tmp(zero_final_mask) = 0;
        F_season_contrib(:,:,ss) = tmp;

        tmp2 = F_season_shape(:,:,ss);
        tmp2(in_poly_mask) = p.S0;
        tmp2(tmp2 < cut_off_val) = 0;
        F_season_shape(:,:,ss) = tmp2;
    end
end

function R = make_raster_ref(x_vec, y_vec, pixel_size)
    R = maprefcells();
    R.XWorldLimits = [x_vec(1) - pixel_size/2, x_vec(end) + pixel_size/2];
    R.YWorldLimits = [y_vec(1) - pixel_size/2, y_vec(end) + pixel_size/2];
    R.RasterSize   = [numel(y_vec), numel(x_vec)];

    % 本脚本生成的矩阵第一行对应最小 y，因此设置为 south。
    try
        R.ColumnsStartFrom = 'west';
        R.RowsStartFrom = 'south';
    catch
        % 旧版 MATLAB 如果不支持该属性，则使用默认设置。
    end
end

function write_tif_safe(filename, data, R, epsg_code, zero_as_nan)
    data_out = single(data);

    if zero_as_nan
        data_out(data_out == 0) = NaN;
    end

    try
        geotiffwrite(filename, data_out, R, 'CoordRefSysCode', epsg_code);
    catch
        geotiffwrite(filename, data_out, R);
    end
end
