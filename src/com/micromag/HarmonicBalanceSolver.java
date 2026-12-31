package com.micromag;

public final class HarmonicBalanceSolver {

    private HarmonicBalanceSolver() {
    }

    public static final class HarmonicBalanceResult {
        public final boolean converged;
        public final int iterations;
        public final double residualNorm;
        public final double freqHz;
        public final int harmonics;
        public final double[] coeffs;

        HarmonicBalanceResult(boolean converged, int iterations, double residualNorm,
                              double freqHz, int harmonics, double[] coeffs) {
            this.converged = converged;
            this.iterations = iterations;
            this.residualNorm = residualNorm;
            this.freqHz = freqHz;
            this.harmonics = harmonics;
            this.coeffs = coeffs.clone();
        }

        public double[] evaluate(double t) {
            int K = harmonics;
            int stride = 2 * K + 1;
            double omega = 2.0 * Math.PI * freqHz;
            double[] m = new double[3];
            for (int c = 0; c < 3; c++) {
                int base = c * stride;
                double s = coeffs[base];
                for (int k = 1; k <= K; k++) {
                    double ph = k * omega * t;
                    s += coeffs[base + k] * Math.cos(ph) + coeffs[base + K + k] * Math.sin(ph);
                }
                m[c] = s;
            }
            return LlgNonlinear.unit(m);
        }

        public double[] fundamentalPhasor6() {
            int K = harmonics;
            int stride = 2 * K + 1;
            double[] p = new double[6];
            for (int c = 0; c < 3; c++) {
                p[c] = coeffs[c * stride + 1];
                p[c + 3] = -coeffs[c * stride + K + 1];
            }
            return p;
        }
    }

    public static HarmonicBalanceResult solveLlgPeriodic(double freqHz, double msAperM, double gamma, double alpha,
                                                         double[] eK, double kFieldAperM, double[] hBias,
                                                         double[] drivePhasor6, double[][] nDemag,
                                                         int harmonics, int maxIter, double tol) {
        if (freqHz <= 0.0) throw new IllegalArgumentException("freqHz must be > 0");
        final int K = harmonics;
        if (K < 1 || K > 40) throw new IllegalArgumentException("harmonics must be in 1..40");
        final double omega = 2.0 * Math.PI * freqHz;
        final double period = 1.0 / freqHz;
        final int N = Math.max(2 * K + 3, 4 * K);
        final int stride = 2 * K + 1;
        final int nv = 3 * stride;

        double[] ts = new double[N];
        double[][] cTab = new double[K + 1][N];
        double[][] sTab = new double[K + 1][N];
        for (int n = 0; n < N; n++) {
            ts[n] = n * period / N;
            for (int k = 0; k <= K; k++) {
                cTab[k][n] = Math.cos(k * omega * ts[n]);
                sTab[k][n] = Math.sin(k * omega * ts[n]);
            }
        }
        double[][] waveTab = new double[N][3];
        double driveAmp = 0.0;
        for (int i = 0; i < 3; i++) {
            driveAmp += drivePhasor6[i] * drivePhasor6[i] + drivePhasor6[i + 3] * drivePhasor6[i + 3];
        }
        driveAmp = Math.sqrt(driveAmp);
        for (int n = 0; n < N; n++) {
            double c = Math.cos(omega * ts[n]);
            double s = Math.sin(omega * ts[n]);
            for (int i = 0; i < 3; i++) waveTab[n][i] = drivePhasor6[i] * c - drivePhasor6[i + 3] * s;
        }
        double hNorm = Math.sqrt(hBias[0] * hBias[0] + hBias[1] * hBias[1] + hBias[2] * hBias[2]);
        final double scaleRate = Math.max(1.0, gamma * (hNorm + driveAmp + 1.0) / (1.0 + alpha * alpha));

        double[] c = new double[nv];
        double[] mEq = hBias.clone();
        mEq[0] += 1e-3 * (eK != null ? eK[0] : 0.0);
        if (hNorm < 1e-6) mEq = new double[]{0.0, 0.0, 1.0};
        double[] uEq = LlgNonlinear.unit(mEq);
        for (int i = 0; i < 3; i++) c[i * stride] = uEq[i];

        double[] r0 = residual(c, K, N, omega, cTab, sTab, waveTab, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha, scaleRate);
        double normR = norm(r0);
        int it = 0;
        boolean conv = normR < tol;
        while (!conv && it < maxIter) {
            it++;
            double[][] J = new double[nv][nv];
            double[] cp = c.clone();
            for (int j = 0; j < nv; j++) {
                double eps = 1e-6 * Math.max(1.0, Math.abs(c[j]));
                cp[j] += eps;
                double[] rp = residual(cp, K, N, omega, cTab, sTab, waveTab, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha, scaleRate);
                for (int i = 0; i < nv; i++) J[i][j] = (rp[i] - r0[i]) / eps;
                cp[j] = c[j];
            }
            double[] negR = new double[nv];
            for (int i = 0; i < nv; i++) negR[i] = -r0[i];
            double[] delta = ComplexSparseSolver.solveDenseReal(J, negR);
            double step = 1.0;
            boolean accepted = false;
            double[] cBest = c.clone();
            double[] rBest = r0;
            double normBest = normR;
            for (int ls = 0; ls < 10; ls++) {
                double[] ct = c.clone();
                for (int i = 0; i < nv; i++) ct[i] = c[i] + step * delta[i];
                double[] rt = residual(ct, K, N, omega, cTab, sTab, waveTab, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha, scaleRate);
                double nrt = norm(rt);
                if (nrt < normBest) {
                    cBest = ct;
                    rBest = rt;
                    normBest = nrt;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            c = cBest;
            r0 = rBest;
            normR = normBest;
            conv = normR < tol;
            if (!accepted && deltaNorm(delta) < 1e-12) break;
        }
        return new HarmonicBalanceResult(conv, it, normR, freqHz, K, c);
    }

    private static double[] residual(double[] c, int K, int N, double omega,
                                     double[][] cTab, double[][] sTab, double[][] waveTab,
                                     double[] hBias, double[] eK, double kFieldAperM, double msAperM,
                                     double[][] nDemag, double gamma, double alpha, double scaleRate) {
        int stride = 2 * K + 1;
        double[][] mT = new double[3][N];
        double[][] dT = new double[3][N];
        for (int comp = 0; comp < 3; comp++) {
            int base = comp * stride;
            double a0 = c[base];
            for (int n = 0; n < N; n++) mT[comp][n] = a0;
            for (int k = 1; k <= K; k++) {
                double ak = c[base + k];
                double bk = c[base + K + k];
                double kw = k * omega;
                for (int n = 0; n < N; n++) {
                    mT[comp][n] += ak * cTab[k][n] + bk * sTab[k][n];
                    dT[comp][n] += kw * bk * cTab[k][n] - kw * ak * sTab[k][n];
                }
            }
        }
        double[][] rT = new double[3][N];
        double[] mCol = new double[3];
        for (int n = 0; n < N; n++) {
            for (int comp = 0; comp < 3; comp++) mCol[comp] = mT[comp][n];
            double[] rhs = LlgNonlinear.dmDt(mCol, hBias, waveTab[n], eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
            double mNorm2 = mCol[0] * mCol[0] + mCol[1] * mCol[1] + mCol[2] * mCol[2];
            double pen = scaleRate * (mNorm2 - 1.0);
            for (int comp = 0; comp < 3; comp++) rT[comp][n] = (dT[comp][n] - rhs[comp] + pen * mCol[comp]) / scaleRate;
        }
        double[] out = new double[3 * stride];
        for (int comp = 0; comp < 3; comp++) {
            int base = comp * stride;
            double s0 = 0.0;
            for (int n = 0; n < N; n++) s0 += rT[comp][n];
            out[base] = s0 / N;
            for (int k = 1; k <= K; k++) {
                double sc = 0.0, ss = 0.0;
                for (int n = 0; n < N; n++) {
                    sc += rT[comp][n] * cTab[k][n];
                    ss += rT[comp][n] * sTab[k][n];
                }
                out[base + k] = 2.0 * sc / N;
                out[base + K + k] = 2.0 * ss / N;
            }
        }
        return out;
    }

    private static double norm(double[] v) {
        double s = 0.0;
        for (double x : v) s += x * x;
        return Math.sqrt(s);
    }

    private static double deltaNorm(double[] v) {
        return norm(v);
    }
}
