%Fourier Rebinning
%Author: Liu. J

function out = FORE156(input,Parameters)

%读取存储的FORE形式的doc文件
FOVE = FOVEsino(input);
A = zeros(Parameters.detector_pair,Parameters.detector_pair);

b=52;

for i = 1:b
    P2D{i} = A;
end

%设置FORE重建参数，此版本为每5层数据组成一组截面，共分为25个截面
R = 106;
L = 108;
sigma = L/Parameters.layers;
ddelta = sigma/(2*R);

for i = 1:25
    %设置计算需要变量
    F     = FOVE{i};
    d     = (i-13)*4;
    delta   = d*ddelta;
    
    %执行FORE重组算法
    for j = 1:b
        z     = -(L-sigma)/2 + sigma*j;
        zdn   = -L/2 + abs(delta)*R;
        zup   = L/2 - abs(delta)*R;
        if (z>zdn)&&(z<zup)
            sino  = F{j};
            fsino = fft(sino);  %%频域变换
            
            %依照算法逐一组成截面，在频域内将不同截面数据相加
            for x = 1:Parameters.detector_pair
                for y = 1:Parameters.detector_pair
                    %执行重组算法
                    prop = x/y;
                    if (prop<R)
                        z1  = z - delta*(x/y);
                        z10 = (z1*2 + L-sigma)/(2*sigma);
                        z11 = floor(z10);
                        z12 = ceil(z10);
                        if z11==z12
                            z11 = z12-1;
                        end
                        
                        if z11<=b&&z11>0
                            P2D{z11}(x,y) = P2D{z11}(x,y) + (z12 - z10)*fsino(x,y);
                        end
                        if z12<=b&&z12>0
                            P2D{z12}(x,y) = P2D{z12}(x,y) + (z10 - z11)*fsino(x,y);
                        end
                    end
                end
            end
        end
    end
end    
    %将切片从频域反变换至空间域内
    for i = 1:Parameters.layers
        out{i} = abs(ifft(P2D{i}));
    end
return

%读取存储的FORE形式的doc文件
function out=FOVEsino(model2)
[m,n]= size(model2);   
maxj = m/25;
a=156;
maxi = maxj/a;   %maxi = 52;

for j = 1:25
    model = model2(1+maxj*(j-1):maxj*j,:);
    for i = 1:maxi   %1-52
      FIG{i} = model(1+a*(i-1):a*i,:);
    end
    FOVE{j}=FIG;
end
out = FOVE;

