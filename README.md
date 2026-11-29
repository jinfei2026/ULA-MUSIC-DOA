## 🏗️ 代码工程架构
本项目采用模块化设计，便于维护与算法替换：
* `main.m`：主控脚本，串联整个算法流水线。
* `generate_array_data.m`：模块 1 - 阵列接收信号数据生成。
* `calc_covariance.m`：模块 2 - 计算数据的空间协方差矩阵。
* `eig_decomposition.m`：模块 3 - 特征值分解并提取噪声子空间。
* `music_spectrum.m`：模块 4 - 遍历角度范围，进行谱峰搜索。


# MUSIC DOA Estimation on 8-Element ULA

8 阵元均匀线阵（ULA）上的 MUSIC 高分辨率测向算法，包含 MATLAB 仿真与C++ 实现。

## 算法
MUSIC（Multiple Signal Classification）利用信号子空间与噪声子空间的正交性构造空间谱：

P(θ) = 1 / (aᴴ(θ) En Enᴴ a(θ))

其中 a(θ) 为 ULA 导向矢量，En 为噪声子空间特征向量矩阵。

## 目录
- `MATLAB 仿真脚本
- `cpp/main.cpp` — C++ 实现
  
## 参数
- 阵元数 M = 8
- 阵元间距 d = λ/2
- 快拍数 N = 500
- SNR = 10 dB
- 真实来波方向：-20°, 15°, 40°

