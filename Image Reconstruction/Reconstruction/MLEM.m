%MLEM Reconstruction
%Author: Liu. J

function [output] = MLEM(sys_mat,sinogram,Parameters)

%初始化MLEM算法
ML = Init_ML(sys_mat,sinogram);

for k = 1:Parameters.Iter_max
    fprintf('\n Iteration %d is running',k);
    fprintf('\n Algorithm in running:0%%'); 

    %执行MLEM迭代  ML_iters（A,ML)为执行迭代的函数
    ML = ML_iters(sys_mat,ML);

end

fprintf('\n Algorithm has compeleted \n');

pic_re = REC_line(ML.out_pic,Parameters);

figure,imshow(pic_re,[])
output = pic_re;
end

%MLEM迭代
function ML = ML_iters(A,ML)  %A为系统矩阵
    %MLEM算法参数设置
    [maxi,maxj] = size(A);%maxi=92*92,maxj=128*128
    y = ML.sino;
    pres = 0;  %显示进度的变量初始化

    %执行MLEM迭代公式
    Sj = sum(A,1)+1e-15; %1e-15防止分母为0；sum（A，1）按列求和
    out_pic_spa = diag(ML.out_pic);%对角矩阵存储的活度分布；稀疏矩阵为了防溢出，可以不要 
    Saj = sum(A*out_pic_spa,2)+1e-15; %sum（A，2）按行求和
    for j = 1:maxj%1-128*128
    S2 = 0;
        for i = 1:maxi%1:92*92
            AY = A(i,j)*y(i);
            S2 = S2 + AY/Saj(i);
        end
        ML.out_pic(j) = S2*ML.out_pic(j)/Sj(j);
      
    %显示执行进度
    prex = pres;
    pres = ceil((j/maxj)*100);%对(j/128*128)*100向无穷大取整
    prex_flag= pres-1;
    presub = abs(pres-prex);
    if presub~=0%判断presub不等于0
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
function ML = Init_ML(sys_mat,sinogram)
[ML.maxi,ML.maxj] = size(sys_mat);  %读取系统矩阵的行总数和列总数
ML.out_pic = ones(ML.maxj,1);  %ML.out_pic为切片分配的存储空间;迭代的初始值，（128*128,1）的列向量
ML.sino = sinogram(:); %正弦图向量（正弦图是以图片的形式输入到算法中的，执行算法的时候是针对向量执行的，所以要把正弦图拉成一个列向量）
end

%重新排布向量（切片图是以一个向量的方式表达的，再将向量转换为图片的形式，重新排布成一个二维矩阵）
function pic_re = REC_line(x,Parameters)
for rr=1:Parameters.out_pix
   u(rr,:)=x((rr-1)*Parameters.out_pix+1:rr*Parameters.out_pix);
end
pic_re = u;
end