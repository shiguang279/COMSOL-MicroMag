package com.micromag;

public final class MultiportSynthesis {

    private MultiportSynthesis() {
    }

    public static final class Ladder {
        public final double[] L;
        public final double[] C;
        public final double zSourceOhm;
        public final double zLoadOhm;
        public final double fcHz;
        public final boolean shuntFirst;

        Ladder(double[] L, double[] C, double zSourceOhm, double zLoadOhm, double fcHz, boolean shuntFirst) {
            this.L = L;
            this.C = C;
            this.zSourceOhm = zSourceOhm;
            this.zLoadOhm = zLoadOhm;
            this.fcHz = fcHz;
            this.shuntFirst = shuntFirst;
        }

        public double insertionLossDb(double freqHz) {
            if (freqHz <= 0.0) throw new IllegalArgumentException("freqHz must be > 0");
            return ladderLossClean(L, C, shuntFirst, zSourceOhm, zLoadOhm, 2.0 * Math.PI * freqHz);
        }
    }

    public static double[] chebyshevLowpassG(int order, double rippleDb) {
        if (order < 1 || order % 2 == 0 || order > 25) {
            throw new IllegalArgumentException("Chebyshev equal-termination order must be odd in 1..25");
        }
        if (rippleDb <= 0.0 || rippleDb >= 20.0) {
            throw new IllegalArgumentException("rippleDb must be in (0, 20)");
        }
        double beta = Math.log(1.0 / Math.tanh(rippleDb / 17.37));
        double sh = Math.sinh(beta / (2.0 * order));
        double[] g = new double[order];
        g[0] = 2.0 * Math.sin(Math.PI / (2.0 * order)) / sh;
        for (int k = 2; k <= order; k++) {
            double ak1 = Math.sin((2 * (k - 1) - 1) * Math.PI / (2.0 * order));
            double ak = Math.sin((2 * k - 1) * Math.PI / (2.0 * order));
            double bk1 = sh * sh + Math.sin((k - 1) * Math.PI / (double) order) * Math.sin((k - 1) * Math.PI / (double) order);
            g[k - 1] = 4.0 * ak1 * ak / (bk1 * g[k - 2]);
        }
        return g;
    }

    public static double[] butterworthLowpassG(int order) {
        if (order < 1 || order > 60) throw new IllegalArgumentException("order must be in 1..60");
        double[] g = new double[order];
        for (int k = 1; k <= order; k++) {
            g[k - 1] = 2.0 * Math.sin((2 * k - 1) * Math.PI / (2.0 * order));
        }
        return g;
    }

    public static Ladder chebyshevLowpassLadder(int order, double rippleDb, double z0Ohm, double fcHz, boolean shuntFirst) {
        return buildLowpassLadder(chebyshevLowpassG(order, rippleDb), z0Ohm, fcHz, shuntFirst);
    }

    public static Ladder butterworthLowpassLadder(int order, double z0Ohm, double fcHz, boolean shuntFirst) {
        return buildLowpassLadder(butterworthLowpassG(order), z0Ohm, fcHz, shuntFirst);
    }

    private static Ladder buildLowpassLadder(double[] g, double z0Ohm, double fcHz, boolean shuntFirst) {
        if (z0Ohm <= 0.0 || fcHz <= 0.0) throw new IllegalArgumentException("z0Ohm and fcHz must be > 0");
        int n = g.length;
        double wc = 2.0 * Math.PI * fcHz;
        double[] L = new double[n];
        double[] C = new double[n];
        for (int k = 0; k < n; k++) {
            boolean isShunt = ((k % 2 == 0) == shuntFirst);
            if (isShunt) C[k] = g[k] / (z0Ohm * wc);
            else L[k] = g[k] * z0Ohm / wc;
        }
        return new Ladder(L, C, z0Ohm, z0Ohm, fcHz, shuntFirst);
    }

    private static double ladderLossClean(double[] L, double[] C, boolean shuntFirst,
                                          double zSrc, double zLoad, double w) {
        int n = L.length;
        int nSeries = 0;
        for (int k = 0; k < n; k++) {
            boolean isShunt = ((k % 2 == 0) == shuntFirst);
            if (!isShunt) nSeries++;
        }
        int dim = nSeries + 1;
        double[][] yr = new double[dim][dim];
        double[][] yi = new double[dim][dim];
        int cur = 0;
        int endNode = 0;
        for (int k = 0; k < n; k++) {
            boolean isShunt = ((k % 2 == 0) == shuntFirst);
            if (isShunt) {
                yi[cur][cur] += w * C[k];
                endNode = cur;
            } else {
                int next = cur + 1;
                addImpedance(yr, yi, cur, next, w * L[k]);
                cur = next;
                endNode = cur;
            }
        }
        yr[0][0] += 1.0 / zSrc;
        yr[endNode][endNode] += 1.0 / zLoad;
        double[] br = new double[dim];
        double[] bi = new double[dim];
        br[0] = 1.0 / zSrc;
        double[][][] sol = solveComplexMultiple(yr, yi, colVector(br), colVector(bi));
        double s21re = 2.0 * sol[0][endNode][0];
        double s21im = 2.0 * sol[1][endNode][0];
        double mag = Math.hypot(s21re, s21im);
        return -20.0 * Math.log10(Math.max(mag, 1e-30));
    }

    private static double[][] colVector(double[] v) {
        double[][] m = new double[v.length][1];
        for (int i = 0; i < v.length; i++) m[i][0] = v[i];
        return m;
    }

    private static void addImpedance(double[][] yr, double[][] yi, int a, int b, double zIm) {
        double yiV = -1.0 / zIm;
        yi[a][a] += yiV;
        yi[b][b] += yiV;
        yi[a][b] -= yiV;
        yi[b][a] -= yiV;
    }

    public static double[][][] reduceZ(double[][] zr, double[][] zi, int[] keepIndices) {
        int n = zr.length;
        if (zi.length != n || keepIndices.length == 0 || keepIndices.length >= n) {
            throw new IllegalArgumentException("invalid keepIndices for size " + n);
        }
        boolean[] keep = new boolean[n];
        int nk = keepIndices.length;
        for (int idx : keepIndices) {
            if (idx < 0 || idx >= n || keep[idx]) throw new IllegalArgumentException("bad/duplicate keep index");
            keep[idx] = true;
        }
        int[] drop = new int[n - nk];
        int di = 0;
        for (int i = 0; i < n; i++) if (!keep[i]) drop[di++] = i;

        double[][] aar = subMat(zr, keepIndices, keepIndices);
        double[][] aai = subMat(zi, keepIndices, keepIndices);
        double[][] adr = subMat(zr, keepIndices, drop);
        double[][] adi = subMat(zi, keepIndices, drop);
        double[][] dar = subMat(zr, drop, keepIndices);
        double[][] dai = subMat(zi, drop, keepIndices);
        double[][] ddr = subMat(zr, drop, drop);
        double[][] ddi = subMat(zi, drop, drop);

        // X = Dd^{-1} Dda  (size nd x nk)
        double[][][] x = solveComplexMultiple(ddr, ddi, dar, dai);
        // Zred = Zaa - Zad * X
        double[][][] prod = mulComplex(adr, adi, x[0], x[1]);
        double[][] rr = aar, ri = aai;
        double[][] outR = new double[nk][nk], outI = new double[nk][nk];
        for (int i = 0; i < nk; i++) {
            for (int j = 0; j < nk; j++) {
                outR[i][j] = rr[i][j] - prod[0][i][j];
                outI[i][j] = ri[i][j] - prod[1][i][j];
            }
        }
        return new double[][][]{outR, outI};
    }

    public static double[][][] renormalizeS(double[][] sr, double[][] si, double[] zOld, double[] zNew) {
        int n = sr.length;
        if (zOld.length != n || zNew.length != n) throw new IllegalArgumentException("impedance array length mismatch");
        // Z = diag(sqrt(zOld)) * (I+S) * (I-S)^{-1} * diag(1/sqrt(zOld))
        double[][] ipr = new double[n][n], ipi = new double[n][n];
        double[][] imr = new double[n][n], imi = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                ipr[i][j] = sr[i][j];
                ipi[i][j] = si[i][j];
                imr[i][j] = -sr[i][j];
                imi[i][j] = -si[i][j];
            }
            ipr[i][i] += 1.0;
            imr[i][i] += 1.0;
        }
        // Q = (I+S)*(I-S)^{-1} -> solve (I-S)*Q^T? Use solveComplexMultiple on transpose:
        // Compute Q = (I+S) * inv(I-S) = transpose(inv(I-S)^T * (I+S)^T). Simpler: compute inv(I-S) columns then multiply.
        double[][] eyeR = new double[n][n], eyeI = new double[n][n];
        for (int i = 0; i < n; i++) eyeR[i][i] = 1.0;
        double[][][] invIm = solveComplexMultiple(imr, imi, eyeR, eyeI);
        double[][][] isPlusQ = mulComplex(ipr, ipi, invIm[0], invIm[1]);
        // Z = diag(sqrt(zOld)) * isPlusQ * diag(1/sqrt(zOld))
        double[][] zr = new double[n][n], zi = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double s = Math.sqrt(zOld[i] * zOld[j]);
                zr[i][j] = isPlusQ[0][i][j] * s;
                zi[i][j] = isPlusQ[1][i][j] * s;
            }
        }
        // S_new = (Z - diag(zNew)) * (Z + diag(zNew))^{-1} -> compute inv(Z+diag(zNew)) via multiple RHS solve then multiply
        // S_new = (Z*D_inv_sqrt - D_sqrt) * (D_sqrt + Z*D_inv_sqrt)^{-1}
        double[][] nr = new double[n][n], ni = new double[n][n];
        double[][] mr = new double[n][n], mi = new double[n][n];
        for (int i = 0; i < n; i++) {
            double ds = Math.sqrt(zNew[i]);
            for (int j = 0; j < n; j++) {
                double invDsJ = 1.0 / Math.sqrt(zNew[j]);
                nr[i][j] = zr[i][j] * invDsJ - (i == j ? ds : 0.0);
                ni[i][j] = zi[i][j] * invDsJ;
                mr[i][j] = zr[i][j] * invDsJ + (i == j ? ds : 0.0);
                mi[i][j] = zi[i][j] * invDsJ;
            }
        }
        double[][][] sol = solveComplexMultiple(mr, mi, nr, ni);
        return new double[][][]{sol[0], sol[1]};
    }

    public static double[][][] reduceY(double[][] yr, double[][] yi, int[] keepIndices) {
        int n = yr.length;
        if (yi.length != n || keepIndices.length == 0 || keepIndices.length >= n) {
            throw new IllegalArgumentException("invalid keepIndices for size " + n);
        }
        boolean[] keep = new boolean[n];
        for (int idx : keepIndices) {
            if (idx < 0 || idx >= n || keep[idx]) throw new IllegalArgumentException("bad/duplicate keep index");
            keep[idx] = true;
        }
        int nk = keepIndices.length;
        int[] drop = new int[n - nk];
        int di = 0;
        for (int i = 0; i < n; i++) if (!keep[i]) drop[di++] = i;
        double[][] aar = subMat(yr, keepIndices, keepIndices);
        double[][] aai = subMat(yi, keepIndices, keepIndices);
        double[][] adr = subMat(yr, keepIndices, drop);
        double[][] adi = subMat(yi, keepIndices, drop);
        double[][] dar = subMat(yr, drop, keepIndices);
        double[][] dai = subMat(yi, drop, keepIndices);
        double[][] ddr = subMat(yr, drop, drop);
        double[][] ddi = subMat(yi, drop, drop);
        double[][][] x = solveComplexMultiple(ddr, ddi, dar, dai);
        double[][][] prod = mulComplex(adr, adi, x[0], x[1]);
        double[][] outR = new double[nk][nk], outI = new double[nk][nk];
        for (int i = 0; i < nk; i++) {
            for (int j = 0; j < nk; j++) {
                outR[i][j] = aar[i][j] - prod[0][i][j];
                outI[i][j] = aai[i][j] - prod[1][i][j];
            }
        }
        return new double[][][]{outR, outI};
    }

    private static double[][] transpose(double[][] m) {
        int n = m.length;
        double[][] t = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t[i][j] = m[j][i];
        return t;
    }

    private static double[][] subMat(double[][] m, int[] rIdx, int[] cIdx) {
        double[][] s = new double[rIdx.length][cIdx.length];
        for (int i = 0; i < rIdx.length; i++) {
            for (int j = 0; j < cIdx.length; j++) s[i][j] = m[rIdx[i]][cIdx[j]];
        }
        return s;
    }

    private static double[][][] mulComplex(double[][] ar, double[][] ai, double[][] br, double[][] bi) {
        int n = ar.length, k = br.length, m = br[0].length;
        double[][] rr = new double[n][m], ri = new double[n][m];
        for (int i = 0; i < n; i++) {
            for (int t = 0; t < k; t++) {
                for (int j = 0; j < m; j++) {
                    rr[i][j] += ar[i][t] * br[t][j] - ai[i][t] * bi[t][j];
                    ri[i][j] += ar[i][t] * bi[t][j] + ai[i][t] * br[t][j];
                }
            }
        }
        return new double[][][]{rr, ri};
    }

    private static double[][][] solveComplexMultiple(double[][] ar, double[][] ai, double[][] br, double[][] bi) {
        int n = ar.length, nrhs = br[0].length;
        double[][] mR = new double[n][n], mI = new double[n][n];
        double[][] xR = new double[n][nrhs], xI = new double[n][nrhs];
        for (int i = 0; i < n; i++) {
            mR[i] = ar[i].clone(); mI[i] = ai[i].clone();
            xR[i] = br[i].clone(); xI[i] = bi[i].clone();
        }
        for (int k = 0; k < n; k++) {
            int piv = k;
            double best = mR[k][k] * mR[k][k] + mI[k][k] * mI[k][k];
            for (int r = k + 1; r < n; r++) {
                double v = mR[r][k] * mR[r][k] + mI[r][k] * mI[r][k];
                if (v > best) { best = v; piv = r; }
            }
            if (best < 1e-300) throw new IllegalArgumentException("singular complex matrix");
            double[] tr = mR[k], ti = mI[k], xr = xR[k], xi = xI[k];
            mR[k] = mR[piv]; mI[k] = mI[piv]; xR[k] = xR[piv]; xI[k] = xI[piv];
            mR[piv] = tr; mI[piv] = ti; xR[piv] = xr; xI[piv] = xi;
            for (int r = k + 1; r < n; r++) {
                double arP = mR[r][k], aiP = mI[r][k];
                double den = mR[k][k] * mR[k][k] + mI[k][k] * mI[k][k];
                double fR = (arP * mR[k][k] + aiP * mI[k][k]) / den;
                double fI = (aiP * mR[k][k] - arP * mI[k][k]) / den;
                for (int c = k; c < n; c++) {
                    mR[r][c] -= fR * mR[k][c] - fI * mI[k][c];
                    mI[r][c] -= fR * mI[k][c] + fI * mR[k][c];
                }
                for (int c = 0; c < nrhs; c++) {
                    xR[r][c] -= fR * xR[k][c] - fI * xI[k][c];
                    xI[r][c] -= fR * xI[k][c] + fI * xR[k][c];
                }
            }
        }
        double[][] outR = new double[n][nrhs], outI = new double[n][nrhs];
        for (int i = n - 1; i >= 0; i--) {
            for (int c = 0; c < nrhs; c++) {
                double sr = xR[i][c], si = xI[i][c];
                for (int j = i + 1; j < n; j++) {
                    sr -= mR[i][j] * outR[j][c] - mI[i][j] * outI[j][c];
                    si -= mR[i][j] * outI[j][c] + mI[i][j] * outR[j][c];
                }
                double den = mR[i][i] * mR[i][i] + mI[i][i] * mI[i][i];
                outR[i][c] = (sr * mR[i][i] + si * mI[i][i]) / den;
                outI[i][c] = (si * mR[i][i] - sr * mI[i][i]) / den;
            }
        }
        return new double[][][]{outR, outI};
    }

}
