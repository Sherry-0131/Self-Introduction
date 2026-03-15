clc;
clear;

addpath('.\\Input')      %载入路径
addpath('.\\Recombin')
addpath('.\\Reconstruction')
% addpath('.\\10_14_yeyajian_SSS')
ParametersSet    %PET系统的参数

%------------读取Gate仿真数据-----------%
if ~exist('sinogram','var')
    load alumicube_scatter_2_1.doc %%加载存储了正弦图的doc文件
    load alumicube_scatter_2_2.doc 
    
    fove=  alumicube_scatter_2_1 + alumicube_scatter_2_2;   %因为是分为两个文件所以要进行加法运算

    sinogram = FORE(fove,Parameters);

end


%加载系统矩阵
if ~exist('sys_mat','var')
    %load('sys_mat.mat');
%     %计算系统矩阵
     sys_mat = sys_matix_2D_Dot_Line(Parameters);
%     sys_mat = sys_matix_2D_Surface_Integrals(Parameters);
%     sys_mat = sys_matix_2D_Solid_Angle(Parameters);
end    


%断层重建
tic;
Re_Pic = SecRecon(sys_mat,sinogram,Parameters);
toc;

%保存断层重建图像
%save('.\\Output\\Gong.mat','Re_Pic')