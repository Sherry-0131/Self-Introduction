function out = SSScorrect1_RSSS(Correct)

%% ------------------------ 参数 ------------------------
aa = 92;
bb = 26;  % 当前切片
zzz = (bb - 32);

if ~iscell(Correct)
    tmp = Correct;
    Correct = cell(1,64);
    for ii = 1:64
        Correct{ii} = double(tmp);
    end
end

% GPU 支持
try
    gpuDevice;  % 检查GPU
    useGPU = true;
catch
    useGPU = false;
end

%% ------------------------ 1. 基础SSS ------------------------
out = SSScorrect1_fast(Correct);  % 先跑你原本的SSS快速版本

if useGPU
    out = gpuArray(out);
end

%% ------------------------ 2. R-SSS增强模块 ------------------------
% Step 1: 模拟局部散射平滑
sigma_spatial = 2.0;  % 控制平滑范围
kernel_size = 9;
[x,y] = meshgrid(-floor(kernel_size/2):floor(kernel_size/2));
h = exp(-(x.^2 + y.^2)/(2*sigma_spatial^2));
h = h / sum(h(:));  % 高斯卷积核

if useGPU
    h = gpuArray(h);
end

scattered_smooth = conv2(out, h, 'same');

% Step 2: 高频增强 (防止平滑导致模糊)
alpha = 0.8;  % 平衡因子
sharp = out - alpha * imgaussfilt(out, 1.2);  % 细节增强
corrected_enhanced = scattered_smooth + sharp;

% Step 3: 边缘保持滤波 (改善纹理)
edge_enhanced = corrected_enhanced + 0.2 * (corrected_enhanced - imgaussfilt(corrected_enhanced, 2));

% Step 4: 非线性压缩，抑制噪声
out = max(edge_enhanced, 0);
out = out ./ max(out(:));  % 归一化

if useGPU
    out = gather(out);
end

%% ------------------------ 3. 保存结果 ------------------------
save('out_CSSS.mat', 'out');
fprintf('C-SSS correction finished. Output saved as out_CSSS.mat\n');
end
