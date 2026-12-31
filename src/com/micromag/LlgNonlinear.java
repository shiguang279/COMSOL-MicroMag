package com.micromag;

/**
 * Nonlinear and linearized LLG magnetization dynamics for unit magnetization direction m (|m|=1).
 * Units: H fields in A/m, Ms in A/m, K uniaxial anisotropy field in A/m, gamma in m/(A*s) (default 2.21e5).
 * Equation: dm/dt = -gamma/(1+alpha^2) * [ m x H_eff + alpha * m x (m x H_eff) ].
 * H_eff = H_bias + H_wave + H_anis(m) - Ms*(N_demag*m) + H_extra, H_anis = K*(m.eK)*eK.
 * Complex phasor convention: m_ac(t) = Re(C * exp(i*omega*t)), so C = 2 * mean_t(m_ac(t) * exp(-i*omega*t)).
 */
public class LlgNonlinear {

    public static final double GAMMA_DEFAULT = 2.21e5;
    public static final double MU0 = 4.0e-7 * Math.PI;

    public interface FieldSampler {
        double[] value(double t);
    }

    public static class SteadyState {
        public double freqHz;
        public double dtS;
        public double[] mMean;
        public double[] c1Re;
        public double[] c1Im;
        public double[] c2Re;
        public double[] c2Im;
        public double periodicResidual;
        public int methodUsed; // 0 = RK4, 1 = trapezoidal fixed-point
    }

    private static double dot(double[] a, double[] b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

    private static double[] cross(double[] a, double[] b) {
        return new double[]{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    public static double[] unit(double[] v) {
        double n = Math.sqrt(dot(v, v));
        if (n <= 0.0) throw new IllegalArgumentException("zero magnetization vector");
        return new double[]{v[0] / n, v[1] / n, v[2] / n};
    }

    public static double[] heff(double[] m, double[] hBias, double[] hWave, double[] eK, double kFieldAperM,
                                double msAperM, double[][] nDemag, double[] hExtra) {
        double[] out = new double[3];
        for (int i = 0; i < 3; i++) {
            double v = (hBias != null ? hBias[i] : 0.0) + (hWave != null ? hWave[i] : 0.0) + (hExtra != null ? hExtra[i] : 0.0);
            if (nDemag != null && msAperM != 0.0) {
                double nm = 0.0;
                for (int j = 0; j < 3; j++) nm += nDemag[i][j] * m[j];
                v -= msAperM * nm;
            }
            out[i] = v;
        }
        if (eK != null && kFieldAperM != 0.0) {
            double me = dot(m, eK);
            for (int i = 0; i < 3; i++) out[i] += kFieldAperM * me * eK[i];
        }
        return out;
    }

    public static double[] dmDt(double[] mIn, double[] hBias, double[] hWave, double[] eK, double kFieldAperM,
                                double msAperM, double[][] nDemag, double[] hExtra, double gamma, double alpha) {
        double[] m = unit(mIn);
        double[] h = heff(m, hBias, hWave, eK, kFieldAperM, msAperM, nDemag, hExtra);
        double[] c1 = cross(m, h);
        double[] c2 = cross(m, c1);
        double s = -gamma / (1.0 + alpha * alpha);
        return new double[]{s * (c1[0] + alpha * c2[0]), s * (c1[1] + alpha * c2[1]), s * (c1[2] + alpha * c2[2])};
    }

    public static double energyDensityJperM3(double[] m, double[] hBias, double msAperM, double[] eK, double kFieldAperM,
                                        double[][] nDemag) {
        double e = -MU0 * msAperM * dot(m, hBias);
        if (eK != null && kFieldAperM != 0.0) {
            double me = dot(m, eK);
            e -= 0.5 * MU0 * msAperM * kFieldAperM * me * me;
        }
        if (nDemag != null) {
            double q = 0.0;
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) q += m[i] * nDemag[i][j] * m[j];
            e += 0.5 * MU0 * msAperM * msAperM * q;
        }
        return e;
    }

    public static double equilibriumEnergyCheck(double[] mStart, double[] hBias, double[] eK, double kFieldAperM,
                                                double msAperM, double[][] nDemag, double gamma, double alpha,
                                                double dt, int nSteps) {
        double[] m = unit(mStart);
        double ePrev = energyDensityJperM3(m, hBias, msAperM, eK, kFieldAperM, nDemag);
        for (int i = 0; i < nSteps; i++) {
            m = rk4Step(m, i * dt, dt, null, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha);
            double eNow = energyDensityJperM3(m, hBias, msAperM, eK, kFieldAperM, nDemag);
            if (eNow > ePrev + 1e-6) return -1.0;
            ePrev = eNow;
        }
        return ePrev;
    }

    public static double[] rk4Step(double[] mIn, double t, double dt, FieldSampler waveSampler,
                                   double[] hBias, double[] eK, double kFieldAperM, double msAperM, double[][] nDemag,
                                   double gamma, double alpha) {
        double[] m = unit(mIn);
        double[] k1 = dmDt(m, hBias, eval3(waveSampler, t), eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
        double[] k2 = dmDt(unit(addScaled(m, k1, 0.5 * dt)), hBias, eval3(waveSampler, t + 0.5 * dt), eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
        double[] k3 = dmDt(unit(addScaled(m, k2, 0.5 * dt)), hBias, eval3(waveSampler, t + 0.5 * dt), eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
        double[] k4 = dmDt(unit(addScaled(m, k3, dt)), hBias, eval3(waveSampler, t + dt), eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
        double[] out = new double[3];
        for (int i = 0; i < 3; i++) out[i] = m[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        return unit(out);
    }

    /** Trapezoidal implicit step with fixed-point iteration (same implicit trapezoidal structure as ARTEMIS mag_time_scheme_order=2). */
    public static double[] trapezoidalStep(double[] mIn, double t, double dt, FieldSampler waveSampler,
                                           double[] hBias, double[] eK, double kFieldAperM, double msAperM, double[][] nDemag,
                                           double gamma, double alpha, int maxIter, double tol, int[] iterOut) {
        double[] m0 = unit(mIn);
        double[] f0 = dmDt(m0, hBias, eval3(waveSampler, t), eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
        double[] mTry = unit(addScaled(m0, f0, dt));
        int used = 0;
        for (int it = 1; it <= maxIter; it++) {
            used = it;
            double[] f1 = dmDt(mTry, hBias, eval3(waveSampler, t + dt), eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
            double[] next = new double[3];
            double maxDiff = 0.0;
            for (int i = 0; i < 3; i++) {
                next[i] = m0[i] + 0.5 * dt * (f0[i] + f1[i]);
                maxDiff = Math.max(maxDiff, Math.abs(next[i] - mTry[i]));
            }
            mTry = unit(next);
            if (maxDiff < tol) break;
        }
        if (iterOut != null && iterOut.length > 0) iterOut[0] = used;
        return mTry;
    }

    private static double[] eval3(FieldSampler s, double t) { return s == null ? null : s.value(t); }

    private static double[] addScaled(double[] a, double[] b, double s) {
        return new double[]{a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]};
    }

    /** Periodic steady-state solution with drive H_wave(t) = Re(C_h exp(i*omega*t)), C_h given as [rx,ry,rz,ix,iy,iz]. */
    public static SteadyState simulatePeriodic(double freqHz, double msAperM, double gamma, double alpha, double[] eK,
                                               double kFieldAperM, double[] hBias, double[] drivePhasor6, double[][] nDemag,
                                               int warmupPeriods, int measurePeriods, int ptsPerPeriod,
                                               boolean useTrapezoidal) {
        double omega = 2.0 * Math.PI * freqHz;
        double period = 1.0 / freqHz;
        int nWarm = warmupPeriods * ptsPerPeriod;
        int nMeas = measurePeriods * ptsPerPeriod;
        double dt = period / ptsPerPeriod;
        double[] m = unit(new double[]{hBias[0] + 1e-3 * eK[0], hBias[1] + 1e-3 * eK[1], hBias[2] + 1e-3 * eK[2]});
        FieldSampler sampler = null;
        if (drivePhasor6 != null) {
            sampler = new FieldSampler() {
                public double[] value(double t) {
                    double c = Math.cos(omega * t), s = Math.sin(omega * t);
                    double[] h = new double[3];
                    for (int i = 0; i < 3; i++) h[i] = drivePhasor6[i] * c - drivePhasor6[i + 3] * s;
                    return h;
                }
            };
        }
        double t = 0.0;
        for (int i = 0; i < nWarm; i++) {
            m = useTrapezoidal
                ? trapezoidalStep(m, t, dt, sampler, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha, 80, 1e-12, null)
                : rk4Step(m, t, dt, sampler, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha);
            t += dt;
        }
        double[] startPeriodM = m.clone();
        double[] mAvg = new double[3];
        double[] c1r = new double[3], c1i = new double[3], c2r = new double[3], c2i = new double[3];
        for (int i = 0; i < nMeas; i++) {
            m = useTrapezoidal
                ? trapezoidalStep(m, t, dt, sampler, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha, 80, 1e-12, null)
                : rk4Step(m, t, dt, sampler, hBias, eK, kFieldAperM, msAperM, nDemag, gamma, alpha);
            t += dt;
            double ph1 = omega * t, ph2 = 2.0 * ph1;
            double cos1 = Math.cos(ph1), sin1 = Math.sin(ph1);
            double cos2 = Math.cos(ph2), sin2 = Math.sin(ph2);
            for (int k = 0; k < 3; k++) {
                mAvg[k] += m[k];
                c1r[k] += m[k] * cos1;
                c1i[k] += -m[k] * sin1;
                c2r[k] += m[k] * cos2;
                c2i[k] += -m[k] * sin2;
            }
        }
        double nSamples = (double) nMeas;
        for (int k = 0; k < 3; k++) {
            mAvg[k] /= nSamples;
            c1r[k] *= (2.0 / nSamples);
            c1i[k] *= (2.0 / nSamples);
            c2r[k] *= (2.0 / nSamples);
            c2i[k] *= (2.0 / nSamples);
        }
        double res = 0.0;
        for (int k = 0; k < 3; k++) res = Math.max(res, Math.abs(m[k] - startPeriodM[k]));
        SteadyState st = new SteadyState();
        st.freqHz = freqHz; st.dtS = dt;
        st.mMean = mAvg;
        st.c1Re = c1r; st.c1Im = c1i; st.c2Re = c2r; st.c2Im = c2i;
        st.periodicResidual = res;
        st.methodUsed = useTrapezoidal ? 1 : 0;
        return st;
    }

    /** Complex fundamental response dm per unit scalar real drive amplitude along unit field vector uH. */
    public static double[][] fundamentalDm(double freqHz, double msAperM, double gamma, double alpha, double[] eK,
                                           double kFieldAperM, double[] hBias, double[] driveUnitDir, double driveAmpAperM,
                                           double[][] nDemag, int warmP, int measP, int ptsP, boolean trapezoidal) {
        double[][] out = new double[3][2];
        double[] d6 = new double[]{driveAmpAperM * driveUnitDir[0], driveAmpAperM * driveUnitDir[1],
                                   driveAmpAperM * driveUnitDir[2], 0.0, 0.0, 0.0};
        SteadyState st = simulatePeriodic(freqHz, msAperM, gamma, alpha, eK, kFieldAperM, hBias, d6, nDemag,
                                           warmP, measP, ptsP, trapezoidal);
        for (int k = 0; k < 3; k++) {
            out[k][0] = st.c1Re[k];
            out[k][1] = st.c1Im[k];
        }
        return out;
    }
}
