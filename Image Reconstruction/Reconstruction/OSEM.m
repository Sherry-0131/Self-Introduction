   %OSEM Reconstruction
%Author: Liu. J

function [output] = OSEM(sys_mat,sinogram,Parameters)

%初始化OSEM算法
OS = Init_OS(sys_mat,sinogram,Parameters);

for k = 1:Parameters.Iter_max
        fprintf('\n Iteration %d is running',k);
        fprintf('\n Algorithm in running:0%%'); 
    for ik = 1:Parameters.OS_num
        %确定当前子集
        OS.sub_P = OS.Proj{ik};
        OS.sub_sysmat = OS.OS_sysmat{ik};
        %对当前子集执行MLEM算法
        OS = ML_iters(OS,ik,Parameters);
    end
end

fprintf('\n Algorithm has compeleted \n');

%将输出的向量重新排布为图像矩阵
OS.out_pic = full(OS.out_pic);%将稀疏化的输出矩阵还原
pic_re = REC_line(OS.out_pic,Parameters);

figure,imshow(pic_re,[])
output = pic_re;
end

%MLEM迭代
function OS = ML_iters(OS,sub_OS_num,Parameters)
    %MLEM算法参数设置
    [maxi,maxj] = size(OS.sub_sysmat);%maxi=2116,maxj=128*128
    y = OS.sub_P;%y=正弦图子向量
    pres = 0;

    %执行MLEM迭代
    Sj = sum(OS.sub_sysmat,1)+1e-15; 
    out_pic_spa = sparse(diag(OS.out_pic));
    Saj = sum(OS.sub_sysmat*out_pic_spa,2)+1e-15;
    for j = 1:maxj%1-128*128
    S2 = 0;
        for i = 1:maxi%1-92*92/4
            sys_Y = OS.sub_sysmat(i,j)*y(i);
            S2 = S2 + sys_Y/Saj(i);
        end
        OS.out_pic(j) = S2*OS.out_pic(j)/Sj(j);
      
    %显示执行进度
    prex = pres;
    pres = ceil((j/maxj)*100/Parameters.OS_num+(sub_OS_num-1)*100/Parameters.OS_num);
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
%初始化算法
function OS = Init_OS(sys_mat,sinogram,Parameters)
[OS.maxi,OS.maxj] = size(sys_mat);
OS.out_pic = ones(OS.maxj,1);
OS.sino = sinogram(:);
OS.OS_size = OS.maxi/Parameters.OS_num;%92*92/Parameters.OS_num
for i = 1:Parameters.OS_num
    OS.OS_sysmat{i}=sys_mat((1+(i-1)*OS.OS_size):i*OS.OS_size,:);
    OS.Proj{i}=OS.sino((1+(i-1)*OS.OS_size):i*OS.OS_size);
end
end
%重新排布向量
function pic_re = REC_line(x,Parameters)
for rr=1:Parameters.out_pix
   u(rr,:)=x((rr-1)*Parameters.out_pix+1:rr*Parameters.out_pix);
end
pic_re = u;
end

