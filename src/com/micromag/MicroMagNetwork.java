package com.micromag;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

public class MicroMagNetwork {

    public static class SData {
        public double[] freqHz;
        public double[] sRe;
        public double[] sIm;
        public int nPort;
        public double zRef;
        public int nFreq;

        public SData(int nFreq, int nPort) {
            this.nFreq = nFreq;
            this.nPort = nPort;
            this.freqHz = new double[nFreq];
            this.sRe = new double[nFreq * nPort * nPort];
            this.sIm = new double[nFreq * nPort * nPort];
            this.zRef = 50.0;
        }
    }

    private static double[] cDiv(double ar, double ai, double br, double bi) {
        double d = br * br + bi * bi;
        return new double[]{(ar * br + ai * bi) / d, (ai * br - ar * bi) / d};
    }

    private static double[] cMul(double ar, double ai, double br, double bi) {
        return new double[]{ar * br - ai * bi, ar * bi + ai * br};
    }

    private static double[][] identityCm(int n) {
        double[][] m = new double[n][n];
        for (int i = 0; i < n; i++) m[i][i] = 1.0;
        return m;
    }

    private static double[][] scale2(double[][] a, double f) {
        double[][] b = new double[a.length][a[0].length];
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < a[i].length; j++) b[i][j] = a[i][j] * f;
        }
        return b;
    }

    public static double[][][] matMulCm(double[][][] a, double[][][] b) {
        double[][] ar = a[0], ai = a[1], br = b[0], bi = b[1];
        int n = ar.length;
        double[][] cr = new double[n][n], ci = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double sr = 0.0, si = 0.0;
                for (int k = 0; k < n; k++) {
                    sr += ar[i][k] * br[k][j] - ai[i][k] * bi[k][j];
                    si += ar[i][k] * bi[k][j] + ai[i][k] * br[k][j];
                }
                cr[i][j] = sr;
                ci[i][j] = si;
            }
        }
        return new double[][][]{cr, ci};
    }

    public static double[][][] matInvCm(double[][][] m) {
        int n = m[0].length;
        double[][] re = new double[n][n], im = new double[n][n];
        for (int i = 0; i < n; i++) {
            System.arraycopy(m[0][i], 0, re[i], 0, n);
            System.arraycopy(m[1][i], 0, im[i], 0, n);
        }
        double[][] ir = identityCm(n), ii = new double[n][n];
        for (int col = 0; col < n; col++) {
            int piv = col;
            double best = re[col][col] * re[col][col] + im[col][col] * im[col][col];
            for (int r = col + 1; r < n; r++) {
                double v = re[r][col] * re[r][col] + im[r][col] * im[r][col];
                if (v > best) { best = v; piv = r; }
            }
            if (best < 1e-300) throw new IllegalArgumentException("Singular complex matrix");
            double[] tr = re[col]; re[col] = re[piv]; re[piv] = tr;
            double[] ti = im[col]; im[col] = im[piv]; im[piv] = ti;
            double[] tr2 = ir[col]; ir[col] = ir[piv]; ir[piv] = tr2;
            double[] ti2 = ii[col]; ii[col] = ii[piv]; ii[piv] = ti2;
            double[] pinv = cDiv(1.0, 0.0, re[col][col], im[col][col]);
            for (int j = 0; j < n; j++) {
                double r0 = re[col][j], i0 = im[col][j];
                re[col][j] = r0 * pinv[0] - i0 * pinv[1];
                im[col][j] = r0 * pinv[1] + i0 * pinv[0];
                double s0 = ir[col][j], t0 = ii[col][j];
                ir[col][j] = s0 * pinv[0] - t0 * pinv[1];
                ii[col][j] = s0 * pinv[1] + t0 * pinv[0];
            }
            for (int r = 0; r < n; r++) {
                if (r == col) continue;
                double fr = re[r][col], fi = im[r][col];
                for (int j = 0; j < n; j++) {
                    re[r][j] -= fr * re[col][j] - fi * im[col][j];
                    im[r][j] -= fr * im[col][j] + fi * re[col][j];
                    ir[r][j] -= fr * ir[col][j] - fi * ii[col][j];
                    ii[r][j] -= fr * ii[col][j] + fi * ir[col][j];
                }
            }
        }
        return new double[][][]{ir, ii};
    }

    private static double[][][] smFlatToCm(double[] sRe, double[] sIm, int nPort, int k) {
        int stride = nPort * nPort;
        double[][] r = new double[nPort][nPort], i = new double[nPort][nPort];
        for (int a = 0; a < nPort; a++) {
            for (int b = 0; b < nPort; b++) {
                r[a][b] = sRe[k * stride + a * nPort + b];
                i[a][b] = sIm[k * stride + a * nPort + b];
            }
        }
        return new double[][][]{r, i};
    }

    private static void cmToFlat(double[][][] m, double[] sRe, double[] sIm, int nPort, int k) {
        int stride = nPort * nPort;
        for (int a = 0; a < nPort; a++) {
            for (int b = 0; b < nPort; b++) {
                sRe[k * stride + a * nPort + b] = m[0][a][b];
                sIm[k * stride + a * nPort + b] = m[1][a][b];
            }
        }
    }

    public static double[][] convertSMatrix(double[] sRe, double[] sIm, int nPort, double zRef, String target) {
        int nFreq = sRe.length / (nPort * nPort);
        double[] outRe = new double[sRe.length], outIm = new double[sIm.length];
        for (int k = 0; k < nFreq; k++) {
            double[][][] s = smFlatToCm(sRe, sIm, nPort, k);
            double[][] pr = new double[nPort][nPort], pi = new double[nPort][nPort];
            double[][] mr = new double[nPort][nPort], mi = new double[nPort][nPort];
            double factor;
            for (int i = 0; i < nPort; i++) {
                for (int j = 0; j < nPort; j++) {
                    double d = (i == j) ? 1.0 : 0.0;
                    if ("Z".equals(target)) {
                        pr[i][j] = d + s[0][i][j]; pi[i][j] = s[1][i][j];
                        mr[i][j] = d - s[0][i][j]; mi[i][j] = -s[1][i][j];
                    } else {
                        pr[i][j] = d - s[0][i][j]; pi[i][j] = -s[1][i][j];
                        mr[i][j] = d + s[0][i][j]; mi[i][j] = s[1][i][j];
                    }
                }
            }
            double[][][] p = matMulCm(new double[][][]{pr, pi}, matInvCm(new double[][][]{mr, mi}));
            factor = "Z".equals(target) ? zRef : (1.0 / zRef);
            double[][][] res = new double[][][]{scale2(p[0], factor), scale2(p[1], factor)};
            cmToFlat(res, outRe, outIm, nPort, k);
        }
        return new double[][]{outRe, outIm};
    }

    public static double[][] convertZOrYMatrix(double[] mRe, double[] mIm, int nPort, double zRef, String sourceType) {
        int nFreq = mRe.length / (nPort * nPort);
        double[] outRe = new double[mRe.length], outIm = new double[mIm.length];
        boolean isY = "Y".equals(sourceType);
        for (int k = 0; k < nFreq; k++) {
            double[][][] m = smFlatToCm(mRe, mIm, nPort, k);
            double[][] ar = new double[nPort][nPort], ai = new double[nPort][nPort];
            double[][] br = new double[nPort][nPort], bi = new double[nPort][nPort];
            for (int i = 0; i < nPort; i++) {
                for (int j = 0; j < nPort; j++) {
                    double mr, mi;
                    if (isY) {
                        mr = m[0][i][j] * zRef; mi = m[1][i][j] * zRef;
                    } else {
                        mr = m[0][i][j] / zRef; mi = m[1][i][j] / zRef;
                    }
                    double d = (i == j) ? 1.0 : 0.0;
                    if (isY) {
                        ar[i][j] = d - mr; ai[i][j] = -mi;
                        br[i][j] = d + mr; bi[i][j] = mi;
                    } else {
                        ar[i][j] = mr - d; ai[i][j] = mi;
                        br[i][j] = mr + d; bi[i][j] = mi;
                    }
                }
            }
            double[][][] p = matMulCm(new double[][][]{ar, ai}, matInvCm(new double[][][]{br, bi}));
            cmToFlat(p, outRe, outIm, nPort, k);
        }
        return new double[][]{outRe, outIm};
    }

    public static double[] sToAbcd(double s11r, double s11i, double s12r, double s12i,
                                   double s21r, double s21i, double s22r, double s22i, double z0) {
        double[] s12s21 = cMul(s12r, s12i, s21r, s21i);
        double[] tA = cMul(1.0 + s11r, s11i, 1.0 - s22r, -s22i);
        double[] tB = cMul(1.0 + s11r, s11i, 1.0 + s22r, s22i);
        double[] tC = cMul(1.0 - s11r, -s11i, 1.0 - s22r, -s22i);
        double[] tD = cMul(1.0 - s11r, -s11i, 1.0 + s22r, s22i);
        double dr = 2.0 * s21r, di = 2.0 * s21i;
        double[] A = cDiv(tA[0] + s12s21[0], tA[1] + s12s21[1], dr, di);
        double[] B = cDiv(tB[0] - s12s21[0], tB[1] - s12s21[1], dr, di);
        double[] C = cDiv(tC[0] - s12s21[0], tC[1] - s12s21[1], dr, di);
        double[] D = cDiv(tD[0] + s12s21[0], tD[1] + s12s21[1], dr, di);
        return new double[]{A[0], A[1], B[0] * z0, B[1] * z0, C[0] / z0, C[1] / z0, D[0], D[1]};
    }

    public static double[] abcdToS(double ar, double ai, double br, double bi,
                                   double cr, double ci, double dr, double di, double z0) {
        double brzR = br / z0, brzI = bi / z0, crzR = cr * z0, crzI = ci * z0;
        double denR = ar + brzR + crzR + dr, denI = ai + brzI + crzI + di;
        double[] s11 = cDiv(ar + brzR - crzR - dr, ai + brzI - crzI - di, denR, denI);
        double detR = ar * dr - ai * di - (br * cr - bi * ci);
        double detI = ar * di + ai * dr - (br * ci + bi * cr);
        double[] s12 = cDiv(2.0 * detR, 2.0 * detI, denR, denI);
        double[] s21 = cDiv(2.0, 0.0, denR, denI);
        double[] s22 = cDiv(-ar + brzR - crzR + dr, -ai + brzI - crzI + di, denR, denI);
        return new double[]{s11[0], s11[1], s12[0], s12[1], s21[0], s21[1], s22[0], s22[1]};
    }

    public static double[][] cascadeTwoPortBatch(double[] sARe, double[] sAIm, double[] sBRe, double[] sBIm, double z0) {
        int nF = sARe.length / 4;
        double[] outRe = new double[sARe.length], outIm = new double[sAIm.length];
        for (int k = 0; k < nF; k++) {
            double[] a = new double[]{sARe[4*k], sARe[4*k+1], sARe[4*k+2], sARe[4*k+3],
                                      sAIm[4*k], sAIm[4*k+1], sAIm[4*k+2], sAIm[4*k+3]};
            double[] b = new double[]{sBRe[4*k], sBRe[4*k+1], sBRe[4*k+2], sBRe[4*k+3],
                                      sBIm[4*k], sBIm[4*k+1], sBIm[4*k+2], sBIm[4*k+3]};
            double[] ab1 = sToAbcd(a[0], a[4], a[1], a[5], a[2], a[6], a[3], a[7], z0);
            double[] ab2 = sToAbcd(b[0], b[4], b[1], b[5], b[2], b[6], b[3], b[7], z0);
            double[][] m1 = {{ab1[0], ab1[2]}, {ab1[4], ab1[6]}};
            double[][] n1 = {{ab1[1], ab1[3]}, {ab1[5], ab1[7]}};
            double[][] m2 = {{ab2[0], ab2[2]}, {ab2[4], ab2[6]}};
            double[][] n2 = {{ab2[1], ab2[3]}, {ab2[5], ab2[7]}};
            double[][][] prod = matMulCm(new double[][][]{m1, n1}, new double[][][]{m2, n2});
            double[] s = abcdToS(prod[0][0][0], prod[1][0][0], prod[0][0][1], prod[1][0][1],
                    prod[0][1][0], prod[1][1][0], prod[0][1][1], prod[1][1][1], z0);
            // s layout from abcdToS is {s11r,s11i,s12r,s12i,s21r,s21i,s22r,s22i}; remap to [S11,S12,S21,S22]
            double[] rs = {s[0], s[2], s[4], s[6]}, is = {s[1], s[3], s[5], s[7]};
            for (int j = 0; j < 4; j++) {
                outRe[4*k+j] = rs[j];
                outIm[4*k+j] = is[j];
            }
        }
        return new double[][]{outRe, outIm};
    }

    public static double[] magDb(double[] re, double[] im, boolean neg) {
        double[] out = new double[re.length];
        double s = neg ? -20.0 : 20.0;
        for (int i = 0; i < re.length; i++) {
            double m = Math.hypot(re[i], im[i]);
            out[i] = s * Math.log10(Math.max(m, 1e-30));
        }
        return out;
    }

    public static double[] nonreciprocityDb(double[] s21Re, double[] s21Im, double[] s12Re, double[] s12Im) {
        double[] out = new double[s21Re.length];
        for (int i = 0; i < out.length; i++) {
            double m21 = Math.hypot(s21Re[i], s21Im[i]);
            double m12 = Math.hypot(s12Re[i], s12Im[i]);
            out[i] = 20.0 * Math.log10(Math.max(m21, 1e-30) / Math.max(m12, 1e-30));
        }
        return out;
    }

    public static double[] phaseNonreciprocityDeg(double[] s21Re, double[] s21Im, double[] s12Re, double[] s12Im) {
        double[] out = new double[s21Re.length];
        for (int i = 0; i < out.length; i++) {
            double d = Math.toDegrees(Math.atan2(s21Im[i], s21Re[i]) - Math.atan2(s12Im[i], s12Re[i]));
            while (d > 180.0) d -= 360.0;
            while (d < -180.0) d += 360.0;
            out[i] = d;
        }
        return out;
    }

    public static int argMax(double[] x) {
        int idx = 0;
        double best = -Double.MAX_VALUE;
        for (int i = 0; i < x.length; i++) {
            if (x[i] > best) { best = x[i]; idx = i; }
        }
        return idx;
    }

    public static String touchstoneString(double[] freqHz, int nPort, double zRef,
                                          double[] sRe, double[] sIm, String format) {
        int nF = freqHz.length;
        String fmt = "MA".equalsIgnoreCase(format) ? "MA" : "RI";
        StringBuilder sb = new StringBuilder();
        sb.append("! MicroMag JAR Touchstone export\n");
        sb.append(String.format(Locale.ROOT, "# Hz S %s R %.10g\n", fmt, zRef));
        int[] ord2 = {0, 2, 1, 3};
        for (int k = 0; k < nF; k++) {
            sb.append(String.format(Locale.ROOT, "%.12e", freqHz[k]));
            if (nPort == 2) {
                for (int p : ord2) appendPair(sb, sRe, sIm, k * 4 + p, fmt);
            } else {
                for (int j = 0; j < nPort * nPort; j++) {
                    if (j > 0 && j % nPort == 0) sb.append('\n').append("   ");
                    appendPair(sb, sRe, sIm, k * nPort * nPort + j, fmt);
                }
            }
            sb.append('\n');
        }
        return sb.toString();
    }

    private static void appendPair(StringBuilder sb, double[] sRe, double[] sIm, int i, String fmt) {
        double r = sRe[i], im = sIm[i];
        if ("MA".equals(fmt)) {
            sb.append(String.format(Locale.ROOT, " %.8e %.8e", Math.hypot(r, im), Math.toDegrees(Math.atan2(im, r))));
        } else {
            sb.append(String.format(Locale.ROOT, " %.8e %.8e", r, im));
        }
    }

    public static void writeTouchstone(String path, double[] freqHz, int nPort, double zRef,
                                       double[] sRe, double[] sIm, String format) throws IOException {
        Files.write(Paths.get(path), touchstoneString(freqHz, nPort, zRef, sRe, sIm, format).getBytes(StandardCharsets.UTF_8));
    }

    public static SData readTouchstone(String path) throws IOException {
        List<double[]> rows = new ArrayList<>();
        String format = "RI";
        double zRef = 50.0;
        try (BufferedReader br = new BufferedReader(new FileReader(path))) {
            String line;
            while ((line = br.readLine()) != null) {
                int bang = line.indexOf('!');
                if (bang >= 0) line = line.substring(0, bang);
                line = line.trim();
                if (line.isEmpty()) continue;
                if (line.startsWith("#")) {
                    String up = line.toUpperCase(Locale.ROOT);
                    format = up.contains(" MA") ? "MA" : "RI";
                    int ri = up.indexOf(" R ");
                    if (ri >= 0) {
                        String[] toks = up.substring(ri + 3).trim().split("\\s+");
                        try { zRef = Double.parseDouble(toks[0]); } catch (Exception ignore) {}
                    }
                    continue;
                }
                String[] t = line.split("\\s+");
                double[] vals = new double[t.length];
                for (int i = 0; i < t.length; i++) vals[i] = Double.parseDouble(t[i]);
                rows.add(vals);
            }
        }
        List<Double> f2 = new ArrayList<>();
        List<double[]> allPairs = new ArrayList<>();
        for (double[] row : rows) {
            int start = 0;
            if (row.length % 2 == 1) { f2.add(row[0]); start = 1; }
            for (int i = start; i + 1 < row.length; i += 2) allPairs.add(new double[]{row[i], row[i + 1]});
        }
        int nPairsPerFreq = allPairs.size() / f2.size();
        int nPort = nPairsPerFreq == 4 ? 2 : (int) Math.round(Math.sqrt(nPairsPerFreq));
        SData d = new SData(f2.size(), nPort);
        d.zRef = zRef;
        int[] ord2 = {0, 2, 1, 3};
        int pIdx = 0;
        for (int k = 0; k < f2.size(); k++) {
            d.freqHz[k] = f2.get(k);
            for (int j = 0; j < nPairsPerFreq; j++) {
                double[] pair = allPairs.get(pIdx++);
                double vr = pair[0], vi = pair[1];
                if ("MA".equals(format)) {
                    double rad = Math.toRadians(pair[1]);
                    vr = pair[0] * Math.cos(rad);
                    vi = pair[0] * Math.sin(rad);
                }
                int colPos = (nPort == 2) ? ord2[j] : j;
                d.sRe[k * nPort * nPort + colPos] = vr;
                d.sIm[k * nPort * nPort + colPos] = vi;
            }
        }
        return d;
    }

    public static String toJsonSummary(double[] freqHz, double[] s11Re, double[] s11Im,
                                       double[] s21Re, double[] s21Im, double[] s12Re, double[] s12Im,
                                       double[] s22Re, double[] s22Im) {
        double[] il = magDb(s21Re, s21Im, true);
        double[] rl = magDb(s11Re, s11Im, true);
        double[] iso = magDb(s12Re, s12Im, true);
        double[] nonrec = nonreciprocityDb(s21Re, s21Im, s12Re, s12Im);
        int pkMinIL = 0, pkMaxIso = 0;
        double minIL = Double.MAX_VALUE, maxIso = -Double.MAX_VALUE;
        for (int i = 0; i < il.length; i++) {
            if (il[i] < minIL) { minIL = il[i]; pkMinIL = i; }
            if (iso[i] > maxIso) { maxIso = iso[i]; pkMaxIso = i; }
        }
        double maxNonrec = 0.0;
        for (double v : nonrec) if (Math.abs(v) > Math.abs(maxNonrec)) maxNonrec = v;
        double rlMean = 0.0;
        for (double v : rl) rlMean += v;
        if (rl.length > 0) rlMean /= rl.length;
        StringWriter sw = new StringWriter();
        PrintWriter pw = new PrintWriter(sw);
        pw.printf(Locale.ROOT, "{\"n_freq\": %d, \"min_insertion_loss_db\": %.10g, \"freq_at_min_il_hz\": %.12g, ",
                il.length, minIL, freqHz[pkMinIL]);
        pw.printf(Locale.ROOT, "\"max_isolation_db\": %.10g, \"freq_at_max_iso_hz\": %.12g, ",
                maxIso, freqHz[pkMaxIso]);
        pw.printf(Locale.ROOT, "\"max_abs_nonreciprocity_db\": %.10g, \"rl_mean_db\": %.10g}", maxNonrec, rlMean);
        return sw.toString();
    }

    /** Maximum complex magnitude of S - S^T (zero for reciprocal networks). */
    public static double reciprocityError(double[][] sr, double[][] si) {
        int n = sr.length;
        double maxD = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double dr = sr[i][j] - sr[j][i], di = si[i][j] - si[j][i];
                maxD = Math.max(maxD, Math.hypot(dr, di));
            }
        }
        return maxD;
    }

    /** Largest singular value of complex S via power iteration on Hermitian S^H*S. */
    public static double maxSingularValueS(double[][] sr, double[][] si, int nIter) {
        int n = sr.length;
        double[] xr = new double[n], xi = new double[n];
        for (int i = 0; i < n; i++) xr[i] = 1.0 / Math.sqrt(Math.max(1, n));
        int iters = Math.max(40, nIter);
        for (int it = 0; it < iters; it++) {
            double[] srRe = new double[n], srIm = new double[n];
            for (int i = 0; i < n; i++) {
                double rr = 0.0, ri = 0.0;
                for (int j = 0; j < n; j++) {
                    rr += sr[i][j] * xr[j] - si[i][j] * xi[j];
                    ri += sr[i][j] * xi[j] + si[i][j] * xr[j];
                }
                srRe[i] = rr; srIm[i] = ri;
            }
            double[] sRe = new double[n], sIm = new double[n];
            for (int j = 0; j < n; j++) {
                double rr = 0.0, ri = 0.0;
                for (int i = 0; i < n; i++) {
                    rr += sr[i][j] * srRe[i] + si[i][j] * srIm[i];
                    ri += sr[i][j] * srIm[i] - si[i][j] * srRe[i];
                }
                sRe[j] = rr; sIm[j] = ri;
            }
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += sRe[i] * sRe[i] + sIm[i] * sIm[i];
            norm = Math.sqrt(norm);
            if (norm < 1e-30) return 0.0;
            for (int i = 0; i < n; i++) { xr[i] = sRe[i] / norm; xi[i] = sIm[i] / norm; }
        }
        double[] srRe = new double[n], srIm = new double[n];
        for (int i = 0; i < n; i++) {
            double rr = 0.0, ri = 0.0;
            for (int j = 0; j < n; j++) {
                rr += sr[i][j] * xr[j] - si[i][j] * xi[j];
                ri += sr[i][j] * xi[j] + si[i][j] * xr[j];
            }
            srRe[i] = rr; srIm[i] = ri;
        }
        double sNorm2 = 0.0, xNorm2 = 0.0;
        for (int i = 0; i < n; i++) {
            sNorm2 += srRe[i] * srRe[i] + srIm[i] * srIm[i];
            xNorm2 += xr[i] * xr[i] + xi[i] * xi[i];
        }
        return Math.sqrt(sNorm2 / Math.max(xNorm2, 1e-30));
    }

    /** Returns true when largest singular value of S is <= 1 + tol (passive S-matrix criterion). */
    public static boolean isPassiveS(double[][] sr, double[][] si, double tol) {
        return maxSingularValueS(sr, si, 250) <= 1.0 + tol;
    }
}
