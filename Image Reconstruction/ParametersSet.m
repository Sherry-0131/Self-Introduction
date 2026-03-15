Parameters.detector_pair = 156;%根据gate仿真探测器的设置确定对数/正弦图的大小为156*156像素
Parameters.out_pix = 200;%切片图大小为128*128像素
Parameters.layers = 52;%共有52张切片图（PET系统轴向具有52层晶体）
Parameters.OS_num = 4;%OSEM算法中，把系统矩阵及投影矩阵裁剪为4份（4个子集）
Parameters.Iter_max = 3;%迭代次数13
% Parameters.Section_choose = 20:22;%选择重建哪一张切片图；1:52表示重建52张
Parameters.Section_choose = 1:52;%选择重建哪一张切片图；1:52表示重建52张
