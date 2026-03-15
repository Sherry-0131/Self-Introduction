function [output] = MLEM_improve(sys_mat,sinogram,I_init,Parameters)
% MLEM_IMPROVE is an Iterative Method for Reconstructing Image 
% 输入参数： 
%   sys_mat: 系统矩阵
%   sinogram: 正弦图，行为距离r，列为角度θ
%   I_init: 迭代初始值
%   Parameter：探测器参数
% 输出参数：
%   [output]：二维图像
% 调用说明：
%   REC_line(x,Parameters): 将一维列向量还原成二维图像
%   ML_iters(A,ML): MLEM算法实现
%   Init_ML(sys_mat,I_init,sinogram)： 初始化MLEM算法，将所需要用到的变量进行初始化

% 版本号V1.0，编写于2019年2月28号，修改于2019年2月28号，作者：孙通

%初始化MLEM算法
ML = Init_ML(sys_mat,I_init,sinogram);

for k = 1:Parameters.Iter_max
    fprintf('\n Iteration %d is running',k);
    fprintf('\n Algorithm in running:0%%'); 

    %执行MLEM迭代  ML_iters（A,ML)为执行迭代的函数
    ML = ML_iters(sys_mat,ML);
    pic_re = REC_line(ML.out_pic,Parameters);
    serial=['MLEM',num2str(k)];
    subplot(ceil(sqrt(Parameters.Iter_max)),ceil(sqrt(Parameters.Iter_max)),k+1),imshow(pic_re,[]), title(serial)
end
fprintf('\n Algorithm has compeleted \n');

output = pic_re;
end

%MLEM迭代
function ML = ML_iters(A,ML)  %A为系统矩阵
    %MLEM算法参数设置
    [maxi,maxj] = size(A);
    y = ML.sino;
    pres = 0;  %显示进度的变量初始化
    %执行MLEM迭代公式
    Sj = sum(A,1)+1e-15; %1e-15防止分母为0；sum（A，1）按列求和
    Saj =A*ML.out_pic;%系统矩阵与图像向量相乘
    for j = 1:maxj
        C=A(:,j).*y;
        D=C./(Saj+1e-15);
        E=sum(D);
        ML.out_pic(j) = E*ML.out_pic(j)/Sj(j);
 
    %显示执行进度
    prex = pres;
    pres = ceil((j/maxj)*100);
    prex_flag= pres-1;
    presub = abs(pres-prex);
    if presub~=0
        if prex_flag<10
            fprintf('\b\b');
        else 
            fprintf('\b\b\b');
        end

       fprintf('%d%%',pres);
    end
    end
end

%初始化MLEM算法，将所需要用到的变量进行初始化
function ML = Init_ML(sys_mat,I_init,sinogram)
[ML.maxi,ML.maxj] = size(sys_mat);  %读取系统矩阵的行总数和列总数
I_init=I_init';
ML.out_pic = I_init(:);
%ML.out_pic = ones(ML.maxj,1);  %ML.out_pic为切片分配的存储空间;迭代的初始值
ML.sino = sinogram(:); %正旋图向量（正旋图是以图片的形式输入到算法中的，执行算法的时候是针对向量执行的，所以要把正旋图拉成一个向量）
end

%重新排布向量（切片图是以一个向量的方式表达的，再将向量转换为图片的形式，重新排布成一个二维矩阵）
function pic_re = REC_line(x,Parameters)
for rr=1:Parameters.out_pix
   u(rr,:)=x((rr-1)*Parameters.out_pix+1:rr*Parameters.out_pix);
end
pic_re = u;
end
 