function [output] = OSEM_improve(sys_mat,sinogram,I_init,Parameters)
% OSEM_IMPROVE is an Iterative Method for Reconstructing Image，加入并行计算
% 输入参数： 
%   sys_mat: 系统矩阵
%   sinogram: 正弦图，行为距离r，列为角度θ
%   I_init: 迭代初始值
%   Parameter：探测器参数
% 输出参数：
%   [output]：二维图像
% 调用说明：
%   REC_line(x,Parameters): 将一维列向量还原成二维图像
%   ML_iters(A,ML): 对子集使用MLEM算法实现
%   Init_OS(sys_mat,I_init,sinogram)： 初始化OSEM算法，将所需要用到的变量进行初始化

% 版本号V1.0，编写于2019年2月28号，修改于2019年2月28号，作者：孙通

%初始化OSEM算法
OS = Init_OS(sys_mat,sinogram,I_init,Parameters);

for k = 1:Parameters.Iter_max
        fprintf('\n Iteration %d is running',k);
        fprintf('\n Algorithm in running:0%%'); 
    for ik = 1:Parameters.OS_num
        %确定当前子集
        sub_sysmat = sys_mat((1+(ik-1)*OS.OS_size):ik*OS.OS_size,:);
        sub_P = OS.sino((1+(ik-1)*OS.OS_size):ik*OS.OS_size);
        %对当前子集执行MLEM算法
        OS = ML_iters(OS,sub_sysmat,sub_P,ik,Parameters);
    end
    OS.pres = 0;
    %将输出的向量重新排布为图像矩阵
    pic_re = REC_line(OS.out_pic,Parameters);
    %serial=['OSEM',num2str(k)];
    %subplot(ceil(sqrt(Parameters.Iter_max)),ceil(sqrt(Parameters.Iter_max)+1),k+1),imshow(pic_re,[]), title(serial)
    pic_re_1 = Gau_filter(pic_re,0.7);
    pic_re_1 = pic_re_1';
    OS.out_pic = pic_re_1(:);
end

fprintf('\n Algorithm has compeleted \n');

output = pic_re;
end

%MLEM迭代
function OS = ML_iters(OS,sub_sysmat,sub_P,sub_OS_num,Parameters)
    %MLEM算法参数设置
    [maxi,maxj] = size(sub_sysmat);%maxi=2116,maxj=128*128
    y = sub_P;%y=正弦图子向量
    pres = OS.pres;

    %执行MLEM迭代
    Sj = sum(sub_sysmat,1)+1e-15; 
    Saj = sub_sysmat*OS.out_pic;
    C = y./(Saj+1e-15);
    D = C'*sub_sysmat;
    OS.out_pic = D'.*OS.out_pic./Sj';
    
    %显示执行进度
%     prex = pres;
%     pres = ceil(sub_OS_num*100/Parameters.OS_num);
%     presub = abs(pres-prex);
%     if presub~=0
%         if prex<10
%             fprintf('\b\b');
%         else
%             fprintf('\b\b\b');
%         end
%         
%         fprintf('%d%%',pres);
%     end
%     OS.pres = pres;
end

%初始化算法
function OS = Init_OS(sys_mat,sinogram,I_init,Parameters)
[OS.maxi,OS.maxj] = size(sys_mat);
I_init=I_init';
OS.out_pic = I_init(:);
%OS.out_pic = ones(OS.maxj,1);
OS.sino = sinogram(:);
OS.OS_size = OS.maxi/Parameters.OS_num;%92*92/Parameters.OS_num
OS.pres = 0;
end

%高斯滤波器
function out = Gau_filter(fig,mse)
gausFilter = fspecial('gaussian',[3 3],mse);   %高斯滤波
GA = imfilter(fig,gausFilter,'replicate');        %对任意类型数组或多维图像进行滤波 
GA = GA';
out = GA(:);
end

%重新排布向量
function pic_re = REC_line(x,Parameters)
for rr=1:Parameters.out_pix
   u(rr,:)=x((rr-1)*Parameters.out_pix+1:rr*Parameters.out_pix);
end
pic_re = u;
end

