%% C-SSS 主函数
% 作者: Wang Xueting
% 功能: 基于卷积的单次散射模拟 (Convolution-based Single Scatter Simulation, C-SSS)
% 输入文件: wzy.mat (包含 sinogram 变量)
% 输出文件: Iout_corrected.mat (校正后的正弦图)

clear; clc;

%% Step 1. 加载输入数据
load('wzy26.mat');  % 假定变量名为 sinogram (92x92)
fprintf('Loaded sinogram, size = %d x %d\n', size(sinogram1));

%% Step 2. 调用 C-SSS 散射估计函数
out = SSScorrect1_CSSS(sinogram1);   % C-SSS核心函数（基于卷积加速）
save('out_CSSS.mat', 'out');
fprintf('Scatter estimation complete. Saved as out_CSSS.mat\n');