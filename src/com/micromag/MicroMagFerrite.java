package com.micromag;

/**
 * Multiport ferrite-coupled microwave circuit models and time-domain RLC + nonlinear LLG coupled integration.
 * Frequency-domain multiport model: loop currents generate H inside ferrite via geometric field matrix G[j][p]
 * (H component p per unit current in loop j, in A/m per A); loop i flux linkage comes from B = mu0*murTensor*H over
 * effective flux area areaM2 with loop normal n_i. Mutual inductance matrix L_ij = mu0*areaM2*sum_{p,q} n_i[p]*mur_{p,q}*G[j][q].
 * Time-domain coupled model: states are loop charges q_i, loop currents i_i and unit magnetization direction m;
 * loop currents drive H in ferrite and magnetization emf feeds back into KVL, forming bidirectional circuit-LLG coupling.
 */
public class MicroMagFerrite {

    public static final double MU0 = 4.0e-7 * Math.PI;

    public static class NetworkResult {
        public int nPorts;
        public double[] zRe, zIm;
        public double[] sRe, sIm;
        public double maxSingularValue;
        public double maxNonreciprocityAbs;
    }

    public interface VoltageDrive {
        double value(int port, double t);
    }

    private static double dot(double[] a, double[] b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

    public static double[] unit(double[] v) {
        double n = Math.sqrt(dot(v, v));
        return n > 0 ? new double[]{v[0] / n, v[1] / n, v[2] / n} : new double[]{1.0, 0.0, 0.0};
    }

    /** Solve complex linear system A x = b via Gaussian elimination with partial pivoting. */
    public static double[][] solveComplex(double[][] ar, double[][] ai, double[] br, double[] bi) {
        int n = br.length;
        double[][] mre = new double[n][n + 1], mim = new double[n][n + 1];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) { mre[i][j] = ar[i][j]; mim[i][j] = ai[i][j]; }
            mre[i][n] = br[i]; mim[i][n] = bi[i];
        }
        for (int k = 0; k < n; k++) {
            int piv = k;
            double best = mre[k][k] * mre[k][k] + mim[k][k] * mim[k][k];
            for (int i = k + 1; i < n; i++) {
                double v = mre[i][k] * mre[i][k] + mim[i][k] * mim[i][k];
                if (v > best) { best = v; piv = i; }
            }
            double[] tr = mre[k]; mre[k] = mre[piv]; mre[piv] = tr;
            double[] ti = mim[k]; mim[k] = mim[piv]; mim[piv] = ti;
            double dr = mre[k][k], di = mim[k][k], dd = dr * dr + di * di;
            if (dd < 1e-300) throw new RuntimeException("singular complex matrix at column " + k);
            for (int i = k + 1; i < n; i++) {
                double ar0 = mre[i][k], ai0 = mim[i][k];
                double fr = (ar0 * dr + ai0 * di) / dd;
                double fi = (ai0 * dr - ar0 * di) / dd;
                for (int j = k; j <= n; j++) {
                    mre[i][j] -= fr * mre[k][j] - fi * mim[k][j];
                    mim[i][j] -= fr * mim[k][j] + fi * mre[k][j];
                }
            }
        }
        double[] xr = new double[n], xi = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double sr = mre[i][n], si = mim[i][n];
            for (int j = i + 1; j < n; j++) {
                sr -= mre[i][j] * xr[j] - mim[i][j] * xi[j];
                si -= mre[i][j] * xi[j] + mim[i][j] * xr[j];
            }
            double dr = mre[i][i], di = mim[i][i], dd = dr * dr + di * di;
            xr[i] = (sr * dr + si * di) / dd;
            xi[i] = (si * dr - sr * di) / dd;
        }
        return new double[][]{xr, xi};
    }

    public static double[][][] inverseComplex(double[][] ar, double[][] ai) {
        int n = ar.length;
        double[][] ir = new double[n][n], ii = new double[n][n];
        for (int col = 0; col < n; col++) {
            double[] br = new double[n], bi = new double[n];
            br[col] = 1.0;
            double[][] x = solveComplex(ar, ai, br, bi);
            for (int r = 0; r < n; r++) { ir[r][col] = x[0][r]; ii[r][col] = x[1][r]; }
        }
        return new double[][][]{ir, ii};
    }

    /** S = (Z - z0 I) (Z + z0 I)^{-1} for reference resistance z0 (in Ohms, equal on all ports). */
    public static double[][][] zToS(double[][] zr, double[][] zi, double z0) {
        int n = zr.length;
        double[][] ar = new double[n][n], ai = new double[n][n];
        double[][] br = new double[n][n], bi = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            ar[i][j] = zr[i][j] + (i == j ? z0 : 0.0);
            ai[i][j] = zi[i][j];
            br[i][j] = zr[i][j] - (i == j ? z0 : 0.0);
            bi[i][j] = zi[i][j];
        }
        double[][][] inv = inverseComplex(ar, ai);
        // S = B * A^{-1}
        double[][] sr = new double[n][n], si = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            double srSum = 0.0, siSum = 0.0;
            for (int k = 0; k < n; k++) {
                srSum += br[i][k] * inv[0][k][j] - bi[i][k] * inv[1][k][j];
                siSum += br[i][k] * inv[1][k][j] + bi[i][k] * inv[0][k][j];
            }
            sr[i][j] = srSum; si[i][j] = siSum;
        }
        return new double[][][]{sr, si};
    }

    /** Spectral norm estimate of complex S via power iteration on Hermitian S^H*S. */
    public static double spectralNormEstimate(double[][] sr, double[][] si, int iters) {
        int n = sr.length;
        double[] vr = new double[n], vi = new double[n];
        for (int i = 0; i < n; i++) { vr[i] = 1.0 + 0.13 * i; vi[i] = 0.07 * (i - 2); }
        for (int it = 0; it < iters; it++) {
            // u = S * v (complex)
            double[] ur = new double[n], ui = new double[n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
                ur[i] += sr[i][j] * vr[j] - si[i][j] * vi[j];
                ui[i] += sr[i][j] * vi[j] + si[i][j] * vr[j];
            }
            // w = S^H * u (conj transpose)
            double[] wr = new double[n], wi = new double[n];
            for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
                wr[j] += sr[i][j] * ur[i] + si[i][j] * ui[i];
                wi[j] += sr[i][j] * ui[i] - si[i][j] * ur[i];
            }
            double wn = 0.0; for (int q = 0; q < n; q++) wn += wr[q] * wr[q] + wi[q] * wi[q]; double nrm = Math.sqrt(wn);
            for (int j = 0; j < n; j++) { vr[j] = wr[j] / nrm; vi[j] = wi[j] / nrm; }
        }
        // Compute ||S*v||^2 for eigenvector v
        double[] ur = new double[n], ui = new double[n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            ur[i] += sr[i][j] * vr[j] - si[i][j] * vi[j];
            ui[i] += sr[i][j] * vi[j] + si[i][j] * vr[j];
        }
        double un = 0.0; for (int q = 0; q < n; q++) un += ur[q] * ur[q] + ui[q] * ui[q]; return Math.sqrt(un);
    }

    public static NetworkResult ferriteMultiportNetwork(
            double freqHz, double[][] gFieldAperMperA, double fluxAreaM2,
            double[] m0, double[] hBias, double msAperM, double gamma, double alpha, double[] eK, double kFieldAperM,
            double rCoil, double lCoilBare, double cTune, double z0Ohm) {
        int n = gFieldAperMperA.length;
        double omega = 2.0 * Math.PI * freqHz;
        double[][] mur = FerritePolder.murTensorAtFreq(freqHz, msAperM, gamma, alpha, unit(m0), hBias, eK, kFieldAperM);
        double[][] zr = new double[n][n], zi = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                // Complex flux factor sum_{p,q} G[i][p] * mur_{p,q} * G[j][q] (reciprocal coupling vector G)
                double sR = 0.0, sI = 0.0;
                for (int p = 0; p < 3; p++) for (int q = 0; q < 3; q++) {
                    int idx = p * 3 + q;
                    double w = gFieldAperMperA[i][p] * gFieldAperMperA[j][q];
                    sR += w * mur[0][idx];
                    sI += w * mur[1][idx];
                }
                double lR = MU0 * fluxAreaM2 * sR;
                double lI = MU0 * fluxAreaM2 * sI;
                // Z_mag = j*omega*(lR + i*lI) = -omega*lI + j*omega*lR
                double zR = -omega * lI;
                double zI = omega * lR;
                if (i == j) {
                    zR += rCoil;
                    zI += omega * lCoilBare + (cTune > 0.0 ? -1.0 / (omega * cTune) : 0.0);
                }
                zr[i][j] = zR; zi[i][j] = zI;
            }
        }
        double[][][] s = zToS(zr, zi, z0Ohm);
        double[] srF = new double[n * n], siF = new double[n * n], zrF = new double[n * n], ziF = new double[n * n];
        double maxNonrec = 0.0;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            zrF[i * n + j] = zr[i][j]; ziF[i * n + j] = zi[i][j];
            srF[i * n + j] = s[0][i][j]; siF[i * n + j] = s[1][i][j];
            double dr = s[0][i][j] - s[0][j][i], di = s[1][i][j] - s[1][j][i];
            maxNonrec = Math.max(maxNonrec, Math.sqrt(dr * dr + di * di));
        }
        NetworkResult out = new NetworkResult();
        out.nPorts = n; out.zRe = zrF; out.zIm = ziF; out.sRe = srF; out.sIm = siF;
        out.maxNonreciprocityAbs = maxNonrec;
        out.maxSingularValue = spectralNormEstimate(s[0], s[1], 40);
        return out;
    }

    /** State derivative for coupled loop RLC charges/currents and nonlinear unit magnetization m. */
    public static double[] coupledRhs(double[] y, double t, int n, double[] rCoil, double[] lLoop, double[] cTune,
                                       double[][] gField, double areaM2, double msAperM,
                                       double[] hBias, double[] eK, double kFieldAperM, double[][] nDemag,
                                       double gamma, double alpha, VoltageDrive drive) {
        double[] dy = new double[2 * n + 3];
        double[] iCur = new double[n];
        double[] m = new double[3];
        for (int k = 0; k < n; k++) { iCur[k] = y[n + k]; dy[k] = y[n + k]; }
        m[0] = y[2 * n]; m[1] = y[2 * n + 1]; m[2] = y[2 * n + 2];
        m = unit(m);
        // Coil current field in ferrite
        double[] hCoil = new double[3];
        for (int j = 0; j < n; j++) for (int p = 0; p < 3; p++) hCoil[p] += gField[j][p] * iCur[j];
        double[] dm = LlgNonlinear.dmDt(m, hBias, hCoil, eK, kFieldAperM, msAperM, nDemag, null, gamma, alpha);
        for (int k = 0; k < 3; k++) dy[2 * n + k] = dm[k];
        for (int i = 0; i < n; i++) {
            // Induced emf from magnetization change: v_emf = mu0 * areaM2 * Ms * (n_i . dm/dt)
            double vEmf = MU0 * areaM2 * msAperM * (gField[i][0] * dm[0] + gField[i][1] * dm[1] + gField[i][2] * dm[2]);
            double vCap = (cTune[i] > 0.0) ? y[i] / cTune[i] : 0.0;
            double vd = drive != null ? drive.value(i, t) : 0.0;
            dy[n + i] = (vd - rCoil[i] * iCur[i] - vCap - vEmf) / lLoop[i];
        }
        return dy;
    }

    /** Integrate coupled RLC + nonlinear LLG ODE with RK4; records every recordStride steps. */
    public static double[][] simulateCoupledTime(int n, double[] q0, double[] i0, double[] mStart,
                                                 double[] rCoil, double[] lLoop, double[] cTune,
                                                 double[][] gField, double areaM2, double msAperM,
                                                 double[] hBias, double[] eK, double kFieldAperM, double[][] nDemag,
                                                 double gamma, double alpha, VoltageDrive drive,
                                                 double dt, int nSteps, int recordStride) {
        double[] y = new double[2 * n + 3];
        for (int k = 0; k < n; k++) { y[k] = q0[k]; y[n + k] = i0[k]; }
        double[] m = unit(mStart);
        y[2 * n] = m[0]; y[2 * n + 1] = m[1]; y[2 * n + 2] = m[2];
        int nRec = (nSteps / recordStride) + 1;
        double[] tRec = new double[nRec];
        double[][] iRec = new double[nRec][n];
        double[][] mRec = new double[nRec][3];
        int idx = 0;
        double t = 0.0;
        for (int s = 0; s <= nSteps; s++) {
            if (s % recordStride == 0 && idx < nRec) {
                tRec[idx] = t;
                for (int k = 0; k < n; k++) iRec[idx][k] = y[n + k];
                mRec[idx][0] = y[2 * n]; mRec[idx][1] = y[2 * n + 1]; mRec[idx][2] = y[2 * n + 2];
                idx++;
            }
            if (s == nSteps) break;
            double[] k1 = coupledRhs(y, t, n, rCoil, lLoop, cTune, gField, areaM2, msAperM, hBias, eK, kFieldAperM, nDemag, gamma, alpha, drive);
            double[] y2 = addScaled(y, k1, 0.5 * dt);
            double[] k2 = coupledRhs(y2, t + 0.5 * dt, n, rCoil, lLoop, cTune, gField, areaM2, msAperM, hBias, eK, kFieldAperM, nDemag, gamma, alpha, drive);
            double[] y3 = addScaled(y, k2, 0.5 * dt);
            double[] k3 = coupledRhs(y3, t + 0.5 * dt, n, rCoil, lLoop, cTune, gField, areaM2, msAperM, hBias, eK, kFieldAperM, nDemag, gamma, alpha, drive);
            double[] y4 = addScaled(y, k3, dt);
            double[] k4 = coupledRhs(y4, t + dt, n, rCoil, lLoop, cTune, gField, areaM2, msAperM, hBias, eK, kFieldAperM, nDemag, gamma, alpha, drive);
            for (int j = 0; j < y.length; j++) y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            // keep unit direction normalization on magnetization state
            double[] mn = unit(new double[]{y[2 * n], y[2 * n + 1], y[2 * n + 2]});
            y[2 * n] = mn[0]; y[2 * n + 1] = mn[1]; y[2 * n + 2] = mn[2];
            t += dt;
        }
        return new double[][]{tRec, flatten(iRec, n), flattenM(mRec)};
    }

    private static double[] addScaled(double[] a, double[] b, double s) {
        double[] out = new double[a.length];
        for (int i = 0; i < a.length; i++) out[i] = a[i] + s * b[i];
        return out;
    }

    private static double[] flatten(double[][] a, int n) {
        double[] out = new double[a.length * n];
        for (int r = 0; r < a.length; r++) for (int c = 0; c < n; c++) out[r * n + c] = a[r][c];
        return out;
    }

    private static double[] flattenM(double[][] a) { return flatten(a, 3); }

    /** Pack recorded flat arrays back into matrix form for convenience. */
    public static double[][] unpack(double[] flat, int rows, int cols) {
        double[][] out = new double[rows][cols];
        for (int r = 0; r < rows; r++) for (int c = 0; c < cols; c++) out[r][c] = flat[r * cols + c];
        return out;
    }
}
