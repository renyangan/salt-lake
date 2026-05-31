%% 盐湖开发生态环境敏感性模拟
% 功能：


clear; clc; close all;

%% === 1. 参数设置 ===

disp('=== Step 1: 参数设置与数据读取 ===');

% 输入文件名：请修改为你的实际 Excel 文件名
input_file = '.xlsx';

% 输出文件名
train_output_file = '.xlsx';
sim_output_file   = '.xlsx';
delete_output_file = '.xlsx';

% 目标变量 Y
target_name = 'F1_Band_1';

% 自变量 X
feature_names = { ...
    'GPP', ...
    'NDVI', ...
    'NPP', ...
    '产水量', ...
    '地下水水位', ...
    '干旱指数', ...
    '距盐湖距离', ...
    '生境质量', ...
    '土地利用', ...
    '土壤含水量', ...
    '土壤可侵蚀性' ...
};

% 异常值标记
nodata_value = -9999;

%% === 2. 读取 Excel 数据 ===

fprintf('正在读取数据文件: %s ...\n', input_file);

% 保留原始字段名，避免中文字段或下划线字段被 MATLAB 自动修改
try
    T = readtable(input_file, 'VariableNamingRule', 'preserve');
catch
    warning('当前 MATLAB 版本可能不支持 VariableNamingRule=preserve，尝试普通方式读取。');
    T = readtable(input_file);
end

% 去除字段名前后的空格
T.Properties.VariableNames = strtrim(T.Properties.VariableNames);

fprintf('数据读取完成，总行数: %d，总列数: %d\n', height(T), width(T));

%% === 3. 检查字段是否存在 ===

required_names = [{target_name}, feature_names];

missing_cols = setdiff(required_names, T.Properties.VariableNames);

if ~isempty(missing_cols)
    disp('当前表格中的字段名如下：');
    disp(T.Properties.VariableNames');
    error('错误：表格中缺少以下必要字段：%s', strjoin(missing_cols, ', '));
end

disp('字段检查通过。');

%% === 4. 将 Y 和 X 字段统一转换为数值型 ===

disp('正在将目标变量和自变量转换为数值型，并处理 -9999 异常值...');

% 目标变量 Y
Y_all = toNumericVector(T.(target_name));
Y_all(Y_all == nodata_value) = NaN;
T.(target_name) = Y_all;

% 自变量 X
n_features = numel(feature_names);
X_all = nan(height(T), n_features);

for i = 1:n_features
    this_name = feature_names{i};
    
    temp_col = toNumericVector(T.(this_name));
    temp_col(temp_col == nodata_value) = NaN;
    
    X_all(:, i) = temp_col;
    T.(this_name) = temp_col;
end

disp('数值转换与异常值处理完成。');

%% === 5. 根据 F1_Band_1 自动划分训练集和模拟集 ===

disp('------------------------------------------');
disp('=== Step 2: 自动划分训练集和模拟集 ===');

% F1_Band_1 有有效数值的行作为训练集
train_raw_idx = isfinite(Y_all);

% F1_Band_1 没有有效数值的行作为模拟集
sim_raw_idx = ~isfinite(Y_all);

fprintf('F1_Band_1 有数值的原始训练样本数: %d\n', sum(train_raw_idx));
fprintf('F1_Band_1 无数值的原始模拟样本数: %d\n', sum(sim_raw_idx));

%% === 6. 划分后删除 X 字段中存在空值的整行 ===

disp('正在删除 X 字段中存在空值、NaN、Inf 或 -9999 的行...');

% X 全部有效的行
x_complete_idx = all(isfinite(X_all), 2);

% 训练集中保留 X 完整的行
train_idx = train_raw_idx & x_complete_idx;

% 模拟集中保留 X 完整的行
sim_idx = sim_raw_idx & x_complete_idx;

% 被删除的行
deleted_idx = ~x_complete_idx;

fprintf('训练集中因 X 字段缺失被删除的行数: %d\n', sum(train_raw_idx & ~x_complete_idx));
fprintf('模拟集中因 X 字段缺失被删除的行数: %d\n', sum(sim_raw_idx & ~x_complete_idx));

fprintf('最终有效训练样本数: %d\n', sum(train_idx));
fprintf('最终有效模拟样本数: %d\n', sum(sim_idx));

% 构建最终训练集和模拟集
T_train = T(train_idx, :);
T_sim   = T(sim_idx, :);
T_deleted = T(deleted_idx, :);

X_train = X_all(train_idx, :);
Y_train = Y_all(train_idx);

X_sim = X_all(sim_idx, :);

% 输出清洗后的训练集
writetable(T_train, train_output_file);
fprintf('清洗后的训练集已保存: %s\n', train_output_file);

% 输出被删除的行，方便检查
if ~isempty(T_deleted)
    writetable(T_deleted, delete_output_file);
    fprintf('因 X 字段空值被删除的行已保存: %s\n', delete_output_file);
end

%% === 7. 检查训练集和模拟集是否满足建模要求 ===

if isempty(X_train) || isempty(Y_train)
    error('错误：清洗后训练集为空，无法训练模型。请检查 F1_Band_1 和 X 字段是否存在有效数值。');
end

if size(X_train, 1) < 10
    warning('有效训练样本少于 10 个，模型结果可能不稳定。');
end

if isempty(X_sim)
    warning('清洗后模拟集为空。模型仍会训练，但不会生成模拟结果。');
end

%% === 8. 训练随机森林回归模型 ===

disp('------------------------------------------');
disp('=== Step 3: 训练随机森林回归模型 ===');

num_trees = 500;

fprintf('正在训练随机森林模型，树数量: %d ...\n', num_trees);

RF_Model = TreeBagger(num_trees, X_train, Y_train, ...
    'Method', 'regression', ...
    'OOBPrediction', 'on', ...
    'OOBPredictorImportance', 'on', ...
    'MinLeafSize', 3);

disp('随机森林模型训练完成。');

%% === 9. OOB 精度验证 ===

disp('------------------------------------------');
disp('=== Step 4: OOB 精度验证 ===');

oob_preds = oobPredict(RF_Model);

valid_oob_idx = isfinite(oob_preds) & isfinite(Y_train);

if sum(valid_oob_idx) > 1
    y_true = Y_train(valid_oob_idx);
    y_pred = oob_preds(valid_oob_idx);
    
    ss_res = sum((y_true - y_pred).^2);
    ss_tot = sum((y_true - mean(y_true)).^2);
    
    if ss_tot > 0
        r2 = 1 - ss_res / ss_tot;
    else
        r2 = NaN;
        warning('训练集 Y 值没有变化，无法计算有效 R²。');
    end
    
    rmse = sqrt(mean((y_true - y_pred).^2));
    
    fprintf('OOB R²   : %.4f\n', r2);
    fprintf('OOB RMSE : %.4f\n', rmse);
else
    r2 = NaN;
    rmse = NaN;
    warning('有效 OOB 预测样本不足，无法计算 R² 和 RMSE。');
end

%% === 10. 绘制变量重要性图 ===

disp('------------------------------------------');
disp('=== Step 5: 绘制 X 变量重要性图 ===');

imp = RF_Model.OOBPermutedPredictorDeltaError;

[sorted_imp, sorted_idx] = sort(imp, 'descend');

figure('Name', '环境因子重要性', 'Color', 'w');
bar(sorted_imp);

xticks(1:numel(feature_names));
xticklabels(feature_names(sorted_idx));
xtickangle(45);

ylabel('Importance / OOB Delta Error', 'Interpreter', 'none');
title('各环境因子对 F1\_Band\_1 的影响权重', 'Interpreter', 'tex');

grid on;

%% === 11. 对模拟集进行预测 ===

disp('------------------------------------------');
disp('=== Step 6: 对 F1_Band_1 为空的样本进行模拟 ===');

if ~isempty(X_sim)
    disp('正在进行模拟预测...');
    
    Y_pred_raw = predict(RF_Model, X_sim);
    
    % 确保预测值为列向量
    Y_pred_raw = Y_pred_raw(:);
    
    fprintf('模拟完成，有效模拟点位数: %d\n', numel(Y_pred_raw));
else
    Y_pred_raw = [];
    fprintf('没有有效模拟点位，跳过预测。\n');
end

%% === 12. 生成 0-1 敏感性指数 ===

disp('------------------------------------------');
disp('=== Step 7: 生成 0-1 敏感性指数 ===');

if ~isempty(Y_pred_raw)
    
    v_min = min(Y_pred_raw);
    v_max = prctile(Y_pred_raw, 99);
    
    if v_max > v_min
        Sensitivity_Index = (Y_pred_raw - v_min) ./ (v_max - v_min);
        
        % 限制到 0-1 范围
        Sensitivity_Index(Sensitivity_Index > 1) = 1;
        Sensitivity_Index(Sensitivity_Index < 0) = 0;
    else
        warning('所有预测值几乎相同，无法正常归一化，敏感性指数统一设为 0.5。');
        Sensitivity_Index = 0.5 * ones(size(Y_pred_raw));
    end
    
else
    Sensitivity_Index = [];
end

%% === 13. 保存模拟结果 ===

disp('------------------------------------------');
disp('=== Step 8: 保存模拟结果 ===');

if ~isempty(T_sim)
    
    % 添加原始预测值
    T_sim.Predicted_F1_Band_1 = Y_pred_raw;
    
    % 添加 0-1 敏感性指数
    T_sim.Sensitivity_Index = Sensitivity_Index;
    
    % 保存模拟结果
    writetable(T_sim, sim_output_file);
    
    fprintf('模拟结果已保存: %s\n', sim_output_file);
    
else
    warning('模拟集为空，未生成模拟结果文件。');
end

%% === 14. 保存模型 ===

model_output_file = 'RF_Model_F1_Band_1.mat';

save(model_output_file, ...
    'RF_Model', ...
    'feature_names', ...
    'target_name', ...
    'r2', ...
    'rmse');

fprintf('随机森林模型已保存: %s\n', model_output_file);

disp('------------------------------------------');
disp('全部完成。');

%% === 本脚本使用的局部函数 ===
% 作用：将 table 中可能为数值、字符串、cell、categorical 的字段统一转为 double。
% 空值、无法转换的文本会变成 NaN。

function y = toNumericVector(x)

    if isnumeric(x)
        y = double(x);
        y = y(:);
        return;
    end
    
    if islogical(x)
        y = double(x);
        y = y(:);
        return;
    end
    
    if iscell(x)
        y = nan(numel(x), 1);
        
        for k = 1:numel(x)
            v = x{k};
            
            if isempty(v)
                y(k) = NaN;
                
            elseif isnumeric(v)
                if isscalar(v)
                    y(k) = double(v);
                else
                    y(k) = NaN;
                end
                
            elseif islogical(v)
                if isscalar(v)
                    y(k) = double(v);
                else
                    y(k) = NaN;
                end
                
            else
                try
                    s = strtrim(string(v));
                    
                    if numel(s) ~= 1 || s == "" || ismissing(s)
                        y(k) = NaN;
                    else
                        y(k) = str2double(s);
                    end
                    
                catch
                    y(k) = NaN;
                end
            end
        end
        
        y = y(:);
        return;
    end
    
    if isstring(x) || ischar(x) || iscategorical(x)
        y = str2double(strtrim(string(x)));
        y = y(:);
        return;
    end
    
    try
        y = str2double(strtrim(string(x)));
        y = y(:);
    catch
        error('存在无法转换为数值型的字段，请检查输入数据。');
    end
end