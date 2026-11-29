// Main.cpp —— 8阵元 ULA MUSIC，无第三方依赖
#include <iostream>
#include <complex>
#include <vector>
#include <random>
#include <cmath>
#include <algorithm>
#include <iomanip>

using namespace std;
using cd = complex<double>;

static constexpr double PI = 3.14159265358979323846;

// ---------- 复向量 / 矩阵基础 ----------
using VecC = vector<cd>;
using MatC = vector<VecC>;   // MatC[r][c]

// ---------- 导向矢量 (M 元 ULA) ----------
VecC steering(int M, double dL, double thetaDeg) {
    VecC a(M);
    double s = sin(thetaDeg * PI / 180.0);
    for (int m = 0; m < M; ++m)
        a[m] = polar(1.0, -2.0 * PI * dL * m * s);
    return a;
}

// ---------- 实对称 Jacobi 特征分解 (n×n) ----------
// 输入 A (对称)，输出特征值 d (升序)，特征向量按列存于 V
void jacobiEigen(vector<vector<double>> A,
                 vector<double>& d,
                 vector<vector<double>>& V)
{
    int n = (int)A.size();
    V.assign(n, vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;

    const int    MAXIT = 100;
    const double EPS   = 1e-14;

    for (int it = 0; it < MAXIT; ++it) {
        // 找最大非对角元素
        double off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (fabs(A[i][j]) > off) { off = fabs(A[i][j]); p = i; q = j; }
        if (off < EPS) break;

        double app = A[p][p], aqq = A[q][q], apq = A[p][q];
        double tau = (aqq - app) / (2.0 * apq);
        double t   = (tau >= 0 ? 1.0 : -1.0) / (fabs(tau) + sqrt(1.0 + tau * tau));
        double c   = 1.0 / sqrt(1.0 + t * t);
        double s   = t * c;

        // 旋转更新 A
        for (int k = 0; k < n; ++k) {
            if (k == p || k == q) continue;
            double akp = A[k][p], akq = A[k][q];
            A[k][p] = A[p][k] = c * akp - s * akq;
            A[k][q] = A[q][k] = s * akp + c * akq;
        }
        A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        A[p][q] = A[q][p] = 0.0;

        // 累积特征向量
        for (int k = 0; k < n; ++k) {
            double vkp = V[k][p], vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
        }
    }

    d.resize(n);
    for (int i = 0; i < n; ++i) d[i] = A[i][i];

    // 按特征值升序排序
    vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    sort(idx.begin(), idx.end(), [&](int a, int b){ return d[a] < d[b]; });

    vector<double> ds(n);
    vector<vector<double>> Vs(n, vector<double>(n));
    for (int i = 0; i < n; ++i) {
        ds[i] = d[idx[i]];
        for (int k = 0; k < n; ++k) Vs[k][i] = V[k][idx[i]];
    }
    d = ds;
    V = Vs;
}

// ---------- 复 Hermitian 特征分解（转 2n×2n 实对称）----------
// R = A + jB,  M2 = [A -B; B A]，特征值成对出现，各重复一次
void hermitianEigen(const MatC& R,
                    vector<double>& d,         // 升序，去重后 n 个
                    vector<VecC>&  V)          // 对应复特征向量
{
    int n = (int)R.size();

    // 构造 2n×2n 实对称
    vector<vector<double>> M2(2*n, vector<double>(2*n, 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double re = R[i][j].real();
            double im = R[i][j].imag();
            M2[i][j]       =  re;   // A
            M2[i][j+n]     = -im;   // -B
            M2[i+n][j]     =  im;   // B
            M2[i+n][j+n]   =  re;   // A
        }

    vector<double> d2;
    vector<vector<double>> V2;
    jacobiEigen(M2, d2, V2);

    // 取 n 个（每对重复一次，取前 n 个不同值即可）
    d.resize(n);
    V.assign(n, VecC(n));
    // d2 升序成对出现：d2[0]=d2[1], d2[2]=d2[3], ...
    for (int k = 0; k < n; ++k) {
        int src = 2 * k;               // 每对取第一个
        d[k] = d2[src];
        for (int i = 0; i < n; ++i)
            V[k][i] = cd(V2[i][src], V2[i + n][src]);
    }
    // V[k] 是第 k 个（升序）特征向量；与 d 一一对应
    // 为了后面方便，转成按列：V[k][i] 表示第 k 个特征向量的第 i 个分量
    // 这样 En 列 = V[k], k=0..M-K-1
}

int main() {
    // ----------------- 参数 -----------------
    const int    M     = 8;
    const double dL    = 0.5;
    const int    N     = 500;
    const double SNRdB = 10.0;
    vector<double> thetaTrue = {-20.0, 15.0, 40.0};
    const int K = (int)thetaTrue.size();
    const double nAmp = pow(10.0, -SNRdB / 20.0);

    // ----------------- 随机数 -----------------
    mt19937 gen(2024);
    normal_distribution<double> gauss(0.0, 1.0);
    auto rndC = [&]() { return cd(gauss(gen), gauss(gen)) / sqrt(2.0); };

    // ----------------- 生成数据 X (M×N) -----------------
    MatC X(M, VecC(N, cd(0,0)));
    for (int n = 0; n < N; ++n) {
        VecC s(K);
        for (int k = 0; k < K; ++k) s[k] = rndC();
        VecC nz(M);
        for (int m = 0; m < M; ++m) nz[m] = nAmp * rndC();
        // x = A*s + n
        for (int m = 0; m < M; ++m) {
            cd acc = nz[m];
            for (int k = 0; k < K; ++k) {
                double sθ = sin(thetaTrue[k] * PI / 180.0);
                cd amk = polar(1.0, -2.0 * PI * dL * m * sθ);
                acc += amk * s[k];
            }
            X[m][n] = acc;
        }
    }

    // ----------------- 协方差 Rx = X*X^H / N -----------------
    MatC Rx(M, VecC(M, cd(0,0)));
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) {
            cd acc = 0;
            for (int n = 0; n < N; ++n) acc += X[i][n] * conj(X[j][n]);
            Rx[i][j] = acc / double(N);
        }

    // ----------------- 特征分解 -----------------
    vector<double> d;
    vector<VecC>  V;   // V[k][i]: 第 k 个（升序）特征向量的第 i 分量
    hermitianEigen(Rx, d, V);

    // ----------------- 噪声子空间 En = V[0..M-K-1] -----------------
    // En 矩阵 (M × (M-K)) 的列是 V[k], k=0..M-K-1
    int nNoise = M - K;

    // ----------------- MUSIC 谱搜索 -----------------
    vector<double> scan, spec;
    for (double t = -90.0; t <= 90.0 + 1e-9; t += 0.1) {
        VecC a = steering(M, dL, t);
        // P = a^H En En^H a = sum_{k=0}^{nNoise-1} |a^H v_k|^2
        cd proj = 0;
        for (int k = 0; k < nNoise; ++k) {
            cd av = 0;
            for (int i = 0; i < M; ++i) av += conj(a[i]) * V[k][i];
            proj += norm(av);   // 累加实部
        }
        spec.push_back(1.0 / max(proj.real(), 1e-30));
        scan.push_back(t);
    }

    // ----------------- 找 K 个谱峰 -----------------
    vector<pair<double,double>> peaks;
    for (size_t i = 1; i + 1 < spec.size(); ++i)
        if (spec[i] > spec[i-1] && spec[i] > spec[i+1])
            peaks.push_back({scan[i], spec[i]});
    sort(peaks.begin(), peaks.end(),
         [](const auto& a, const auto& b){ return a.second > b.second; });
    if ((int)peaks.size() > K) peaks.resize(K);
    sort(peaks.begin(), peaks.end(),
         [](const auto& a, const auto& b){ return a.first < b.first; });

    // ----------------- 输出 -----------------
    cout << fixed << setprecision(2);
    cout << "真实角度 : ";
    for (double t : thetaTrue) cout << t << "  ";
    cout << "\nMUSIC 估计: ";
    for (auto& p : peaks) cout << p.first << "  ";
    cout << endl;
    return 0;
}
