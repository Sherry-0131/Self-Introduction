load('wzy.mat'); % 假定变量名 sinogram (156x156)
out = SSScorrect1_fast_parfor(sinogram1);
% 结果保存在 out (156x156)，并且已保存为 out.mat
imagesc(out); colorbar; title('Estimated scatter');

measured = sinogram1; 
corrected_projection = measured - out*10^9;
corrected_projection(corrected_projection<0) = 0;