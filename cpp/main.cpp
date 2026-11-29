// Main.cpp —— 8阵元 ULA MUSIC 工程化
#include <iostream>
#include <complex>
#include <vector>
#include <random>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <utility>

using namespace std;
using cd  = complex<double>;
using VecC = vector<cd>;
using MatC = vector<VecC>;

static constexpr double PI = 3.14159265358979323846;

// =========================================================
//  1. 实对称 Jacobi 特征分解（升序）
// =========================================================
static void jacobiEigen(vector<vector<double>> A,
                        vector<double>& d,
                        vector<vector<double>>& V)
{
    int n = (int)A.size();
    V.assign(n, vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;

    const int    MAXIT = 100;
    const double EPS   = 1e-14;

    for (int it = 0; it < MAXIT; ++it) {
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

        for (int k = 0; k < n; ++k) {
            if (k == p || k == q) continue;
            double akp = A[k][p], akq = A[k][q];
            A[k][p] = A[p][k] = c * akp - s * akq;
            A[k][q] = A[q][k] = s * akp + c * akq;
        }
        A[p][p] = c*c*app - 2.0*s*c*apq + s*s*aqq;
        A[q][q] = s*s*app + 2.0*s*c*apq + c*c*aqq;
        A[p][q] = A[q][p] = 0.0;

        for (int k = 0; k < n; ++k) {
            double vkp = V[k][p], vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
        }
    }
    d.resize(n);
    for (int i = 0; i < n; ++i) d[i] = A[i][i];

    vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    sort(idx.begin(), idx.end(), [&](int a, int b){ return d[a] < d[b]; });

    vector<double> ds(n);
    vector<vector<double>> Vs(n, vector<double>(n));
    for (int i = 0; i < n; ++i) {
        ds[i] = d[idx[i]];
        for (int k = 0; k < n; ++k) Vs[k][i] = V[k][idx[i]];
    }
    d = ds; V = Vs;
}

// =========================================================
//  2. 复 Hermitian 特征分解（2n×2n 实对称）
// =========================================================
static void hermitianEigen(const MatC& R, vector<double>& d, vector<VecC>& V)
{
    int n = (int)R.size();
    vector<vector<double>> M2(2*n, vector<double>(2*n, 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double re = R[i][j].real(), im = R[i][j].imag();
            M2[i][j]     =  re;
            M2[i][j+n]   = -im;
            M2[i+n][j]   =  im;
            M2[i+n][j+n] =  re;
        }

    vector<double> d2;
    vector<vector<double>> V2;
    jacobiEigen(M2, d2, V2);

    d.resize(n);
    V.assign(n, VecC(n));
    for (int k = 0; k < n; ++k) {
        int src = 2 * k;
        d[k] = d2[src];
        for (int i = 0; i < n; ++i)
            V[k][i] = cd(V2[i][src], V2[i + n][src]);
    }
}

// =========================================================
//  3. MUSIC 引擎类
// =========================================================
struct MusicConfig {
    int    M           = 8;
    double dOverLambda = 0.5;
    double scanStep    = 0.1;
    double fineStep    = 0.01;
    bool   fbss        = true;
    int    maxSources  = 6;
};

class MusicEngine {
public:
    explicit MusicEngine(const MusicConfig& cfg)
        : cfg_(cfg), calib_(cfg.M, cd(1,0)) {}

    void setCalibration(const VecC& c) { calib_ = c; }

    void pushFrame(const MatC& X) {
        computeCovariance(X);
        if (cfg_.fbss) applyFBSS();
        eigenDecompose();
    }

    int estimateNumSources(int N) const {
        vector<double> lam = eigVals_;
        sort(lam.rbegin(), lam.rend());
        int M = cfg_.M;
        int bestK = 0; double bestMDL = 1e300;
        for (int K = 0; K < M - 1; ++K) {
            double gm = 1.0, am = 0.0;
            for (int i = K; i < M; ++i) { gm *= max(lam[i],1e-30); am += lam[i]; }
            gm = pow(gm, 1.0/(M-K));
            am /= (M-K);
            double ll  = N * (M-K) * log(am / gm);
            double mdl = ll + 0.5 * K*(2*M-K) * log((double)N);
            if (mdl < bestMDL) { bestMDL = mdl; bestK = K; }
        }
        return bestK;
    }

    vector<pair<double,double>> spectrum() const {
        int M = cfg_.M;
        int nNoise = M - numSources_;
        vector<pair<double,double>> out;
        for (double t = -90.0; t <= 90.0 + 1e-9; t += cfg_.scanStep) {
            out.push_back({t, musicValue(t, nNoise)});
        }
        return out;
    }

    vector<double> findPeaks(int K) const {
        auto spec = spectrum();
        vector<pair<double,double>> pk;
        for (size_t i = 1; i + 1 < spec.size(); ++i)
            if (spec[i].second > spec[i-1].second &&
                spec[i].second > spec[i+1].second)
                pk.push_back(spec[i]);
        sort(pk.begin(), pk.end(),
             [](const auto& a, const auto& b){ return a.second > b.second; });
        if ((int)pk.size() > K) pk.resize(K);

        vector<double> out;
        for (auto& p : pk) {
            double best = p.first, bestV = -1e300;
            for (double t = p.first - 0.2; t <= p.first + 0.2; t += cfg_.fineStep) {
                double v = musicValue(t, cfg_.M - numSources_);
                if (v > bestV) { bestV = v; best = t; }
            }
            out.push_back(best);
        }
        return out;
    }

    void setNumSources(int k) { numSources_ = k; }

private:
    MusicConfig cfg_;
    VecC calib_;
    MatC Rx_;
    vector<double> eigVals_;
    vector<VecC>   eigVecs_;   // eigVecs_[k] 是第 k 个（升序）特征向量
    int numSources_ = 3;

    static VecC steering(int M, double dL, double deg) {
        VecC a(M);
        double s = sin(deg * PI / 180.0);
        for (int m = 0; m < M; ++m)
            a[m] = polar(1.0, -2.0 * PI * dL * m * s);
        return a;
    }

    void computeCovariance(const MatC& X) {
        int M = cfg_.M, N = (int)X[0].size();
        Rx_.assign(M, VecC(M, cd(0,0)));
        for (int n = 0; n < N; ++n) {
            VecC x(M);
            for (int m = 0; m < M; ++m) x[m] = calib_[m] * X[m][n];
            for (int i = 0; i < M; ++i)
                for (int j = 0; j < M; ++j)
                    Rx_[i][j] += x[i] * conj(x[j]);
        }
        for (auto& row : Rx_) for (auto& v : row) v /= double(N);
    }

    void applyFBSS() {
        int M = cfg_.M;
        MatC Rfb(M, VecC(M, cd(0,0)));
        for (int i = 0; i < M; ++i)
            for (int j = 0; j < M; ++j) {
                cd fb = conj(Rx_[M-1-i][M-1-j]);
                Rfb[i][j] = 0.5 * (Rx_[i][j] + fb);
            }
        Rx_ = Rfb;
    }

    void eigenDecompose() {
        hermitianEigen(Rx_, eigVals_, eigVecs_);
    }

    double musicValue(double thetaDeg, int nNoise) const {
        VecC a = steering(cfg_.M, cfg_.dOverLambda, thetaDeg);
        double proj = 0.0;
        for (int k = 0; k < nNoise; ++k) {
            cd av = 0;
            for (int i = 0; i < cfg_.M; ++i) av += conj(a[i]) * eigVecs_[k][i];
            proj += norm(av);
        }
        return 1.0 / max(proj, 1e-30);
    }
};

// =========================================================
//  4. main
// =========================================================
int main() {
    MusicConfig cfg;
    cfg.M = 8;
    cfg.dOverLambda = 0.5;
    cfg.scanStep = 0.1;
    cfg.fineStep = 0.01;
    cfg.fbss = true;

    const int    N     = 500;
    const double SNRdB = 10.0;
    vector<double> thetaTrue = {-20.0, 15.0, 40.0};
    const int K = (int)thetaTrue.size();
    const double nAmp = pow(10.0, -SNRdB / 20.0);

    // ---- 生成合成数据 ----
    mt19937 gen(2024);
    normal_distribution<double> gauss(0.0, 1.0);
    auto rndC = [&]() { return cd(gauss(gen), gauss(gen)) / sqrt(2.0); };

    MatC X(cfg.M, VecC(N, cd(0,0)));
    for (int n = 0; n < N; ++n) {
        VecC s(K);
        for (int k = 0; k < K; ++k) s[k] = rndC();
        VecC nz(cfg.M);
        for (int m = 0; m < cfg.M; ++m) nz[m] = nAmp * rndC();
        for (int m = 0; m < cfg.M; ++m) {
            cd acc = nz[m];
            for (int k = 0; k < K; ++k) {
                double sθ = sin(thetaTrue[k] * PI / 180.0);
                cd amk = polar(1.0, -2.0 * PI * cfg.dOverLambda * m * sθ);
                acc += amk * s[k];
            }
            X[m][n] = acc;
        }
    }

    // ---- MUSIC 处理 ----
    MusicEngine eng(cfg);
    eng.pushFrame(X);

    int Kest = eng.estimateNumSources(N);
    cout << "MDL 估计信源数: " << Kest << "\n";
    eng.setNumSources(Kest > 0 ? Kest : K);

    auto peaks = eng.findPeaks(K);

    // ---- 输出 ----
    cout << fixed << setprecision(2);
    cout << "真实角度 : ";
    for (double t : thetaTrue) cout << t << "  ";
    cout << "\nMUSIC 估计: ";
    for (double t : peaks) cout << t << "  ";
    cout << endl;
    return 0;
}
