package com.micromag;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Iterative BiCGSTAB solvers (complex matrix-free and Jacobi-scaled CSR) and dense LU linear solvers. */
public final class ComplexSparseSolver {

    private ComplexSparseSolver() {}

    public interface ComplexOp {
        void apply(double[] xr, double[] xi, double[] yr, double[] yi);
    }

    public interface RealOp {
        void apply(double[] x, double[] y);
    }

    private static double[] cmul(double ar, double ai, double br, double bi) {
        return new double[]{ar * br - ai * bi, ar * bi + ai * br};
    }

    private static double[] cdiv(double ar, double ai, double br, double bi) {
        double d = br * br + bi * bi;
        if (d == 0.0) d = 1e-300;
        return new double[]{(ar * br + ai * bi) / d, (ai * br - ar * bi) / d};
    }

    private static double[] cdot(double[] ar, double[] ai, double[] br, double[] bi) {
        double r = 0.0, im = 0.0;
        for (int i = 0; i < ar.length; i++) {
            r += ar[i] * br[i] + ai[i] * bi[i];
            im += ar[i] * bi[i] - ai[i] * br[i];
        }
        return new double[]{r, im};
    }

    private static double cnorm(double[] r, double[] im) {
        double s = 0.0;
        for (int i = 0; i < r.length; i++) s += r[i] * r[i] + im[i] * im[i];
        return Math.sqrt(s);
    }

    private static double rnorm(double[] r) {
        double s = 0.0;
        for (double v : r) s += v * v;
        return Math.sqrt(s);
    }

    private static double rdot(double[] a, double[] b) {
        double s = 0.0;
        for (int i = 0; i < a.length; i++) s += a[i] * b[i];
        return s;
    }

    public static double[][] solveComplexBiCgStab(ComplexOp op, double[] br, double[] bi, double tol, int maxIter, int[] itOut) {
        int n = br.length;
        double[] xr = new double[n], xi = new double[n];
        double[] rr = br.clone(), ri = bi.clone(), r0r = br.clone(), r0i = bi.clone();
        double[] pr = new double[n], pi = new double[n], vr = new double[n], vi = new double[n];
        double[] sr = new double[n], si = new double[n], tr = new double[n], ti = new double[n];
        double nb = cnorm(br, bi);
        if (nb == 0.0) { if (itOut != null && itOut.length > 0) itOut[0] = 0; return new double[][]{xr, xi}; }
        double[] rhoOld = {1.0, 0.0}, alpha = {1.0, 0.0}, omega = {1.0, 0.0};
        for (int it = 1; it <= maxIter; it++) {
            double[] rho = cdot(r0r, r0i, rr, ri);
            if (Math.hypot(rho[0], rho[1]) < 1e-280) break;
            if (it == 1) {
                System.arraycopy(rr, 0, pr, 0, n);
                System.arraycopy(ri, 0, pi, 0, n);
            } else {
                double[] t1 = cdiv(rho[0], rho[1], rhoOld[0], rhoOld[1]);
                double[] t2 = cdiv(alpha[0], alpha[1], omega[0], omega[1]);
                double[] beta = cmul(t1[0], t1[1], t2[0], t2[1]);
                for (int i = 0; i < n; i++) {
                    double[] ovr = cmul(omega[0], omega[1], vr[i], vi[i]);
                    double[] bp = cmul(beta[0], beta[1], pr[i] - ovr[0], pi[i] - ovr[1]);
                    pr[i] = rr[i] + bp[0];
                    pi[i] = ri[i] + bp[1];
                }
            }
            op.apply(pr, pi, vr, vi);
            double[] r0v = cdot(r0r, r0i, vr, vi);
            double[] aNew = cdiv(rho[0], rho[1], r0v[0], r0v[1]);
            alpha = aNew;
            for (int i = 0; i < n; i++) {
                double[] av = cmul(alpha[0], alpha[1], vr[i], vi[i]);
                sr[i] = rr[i] - av[0];
                si[i] = ri[i] - av[1];
            }
            if (cnorm(sr, si) <= tol * nb) {
                for (int i = 0; i < n; i++) {
                    double[] ap = cmul(alpha[0], alpha[1], pr[i], pi[i]);
                    xr[i] += ap[0];
                    xi[i] += ap[1];
                }
                if (itOut != null && itOut.length > 0) itOut[0] = it;
                return new double[][]{xr, xi};
            }
            op.apply(sr, si, tr, ti);
            double[] tts = cdot(tr, ti, sr, si);
            double ttn = 0.0;
            for (int i = 0; i < n; i++) ttn += tr[i] * tr[i] + ti[i] * ti[i];
            if (ttn < 1e-300) break;
            omega = new double[]{tts[0] / ttn, tts[1] / ttn};
            for (int i = 0; i < n; i++) {
                double[] ap = cmul(alpha[0], alpha[1], pr[i], pi[i]);
                double[] os = cmul(omega[0], omega[1], sr[i], si[i]);
                xr[i] += ap[0] + os[0];
                xi[i] += ap[1] + os[1];
                double[] ot = cmul(omega[0], omega[1], tr[i], ti[i]);
                rr[i] = sr[i] - ot[0];
                ri[i] = si[i] - ot[1];
            }
            if (cnorm(rr, ri) <= tol * nb) {
                if (itOut != null && itOut.length > 0) itOut[0] = it;
                return new double[][]{xr, xi};
            }
            rhoOld = rho;
        }
        if (itOut != null && itOut.length > 0) itOut[0] = maxIter;
        return new double[][]{xr, xi};
    }

    public static double[] solveRealBiCgStab(RealOp op, double[] b, double tol, int maxIter, int[] itOut) {
        int n = b.length;
        double[] x = new double[n], r = b.clone(), r0 = b.clone(), p = new double[n], v = new double[n];
        double[] s = new double[n], t = new double[n];
        double nb = rnorm(b);
        if (nb == 0.0) { if (itOut != null && itOut.length > 0) itOut[0] = 0; return x; }
        double rhoOld = 1.0, alpha = 1.0, omega = 1.0;
        for (int it = 1; it <= maxIter; it++) {
            double rho = rdot(r0, r);
            if (Math.abs(rho) < 1e-280) break;
            if (it == 1) {
                System.arraycopy(r, 0, p, 0, n);
            } else {
                double beta = (rho / rhoOld) * (alpha / omega);
                for (int i = 0; i < n; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
            }
            op.apply(p, v);
            double denom = rdot(r0, v);
            if (Math.abs(denom) < 1e-300) break;
            alpha = rho / denom;
            for (int i = 0; i < n; i++) s[i] = r[i] - alpha * v[i];
            if (rnorm(s) <= tol * nb) {
                for (int i = 0; i < n; i++) x[i] += alpha * p[i];
                if (itOut != null && itOut.length > 0) itOut[0] = it;
                return x;
            }
            op.apply(s, t);
            double tt = rdot(t, t);
            if (tt < 1e-300) break;
            omega = rdot(t, s) / tt;
            for (int i = 0; i < n; i++) {
                x[i] += alpha * p[i] + omega * s[i];
                r[i] = s[i] - omega * t[i];
            }
            if (rnorm(r) <= tol * nb) {
                if (itOut != null && itOut.length > 0) itOut[0] = it;
                return x;
            }
            rhoOld = rho;
        }
        if (itOut != null && itOut.length > 0) itOut[0] = maxIter;
        return x;
    }

    public static double[] solveDenseReal(double[][] a, double[] b) {
        int n = b.length;
        double[][] m = new double[n][n + 1];
        for (int i = 0; i < n; i++) { System.arraycopy(a[i], 0, m[i], 0, n); m[i][n] = b[i]; }
        for (int k = 0; k < n; k++) {
            int piv = k;
            double best = Math.abs(m[k][k]);
            for (int i = k + 1; i < n; i++) if (Math.abs(m[i][k]) > best) { best = Math.abs(m[i][k]); piv = i; }
            if (best < 1e-30) throw new IllegalArgumentException("Singular real matrix at pivot " + k);
            if (piv != k) { double[] tmp = m[piv]; m[piv] = m[k]; m[k] = tmp; }
            for (int i = k + 1; i < n; i++) {
                double f = m[i][k] / m[k][k];
                if (f == 0.0) continue;
                for (int j = k; j <= n; j++) m[i][j] -= f * m[k][j];
            }
        }
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double s = m[i][n];
            for (int j = i + 1; j < n; j++) s -= m[i][j] * x[j];
            x[i] = s / m[i][i];
        }
        return x;
    }

    public static double[][] solveDenseComplex(double[][] ar, double[][] ai, double[] br, double[] bi) {
        int n = br.length;
        double[][] mr = new double[n][n], mi = new double[n][n];
        double[] xr = br.clone(), xi = bi.clone();
        for (int i = 0; i < n; i++) { System.arraycopy(ar[i], 0, mr[i], 0, n); System.arraycopy(ai[i], 0, mi[i], 0, n); }
        for (int k = 0; k < n; k++) {
            int piv = k;
            double best = mr[k][k] * mr[k][k] + mi[k][k] * mi[k][k];
            for (int i = k + 1; i < n; i++) {
                double v = mr[i][k] * mr[i][k] + mi[i][k] * mi[i][k];
                if (v > best) { best = v; piv = i; }
            }
            if (best < 1e-60) throw new IllegalArgumentException("Singular complex matrix at pivot " + k);
            double[] tr = mr[piv]; mr[piv] = mr[k]; mr[k] = tr;
            double[] ti = mi[piv]; mi[piv] = mi[k]; mi[k] = ti;
            double tx = xr[piv]; xr[piv] = xr[k]; xr[k] = tx;
            tx = xi[piv]; xi[piv] = xi[k]; xi[k] = tx;
            for (int i = k + 1; i < n; i++) {
                double[] f = cdiv(mr[i][k], mi[i][k], mr[k][k], mi[k][k]);
                for (int j = k; j < n; j++) {
                    mr[i][j] -= f[0] * mr[k][j] - f[1] * mi[k][j];
                    mi[i][j] -= f[0] * mi[k][j] + f[1] * mr[k][j];
                }
                double xrNew = xr[i] - (f[0] * xr[k] - f[1] * xi[k]);
                double xiNew = xi[i] - (f[0] * xi[k] + f[1] * xr[k]);
                xr[i] = xrNew; xi[i] = xiNew;
            }
        }
        double[] outR = new double[n], outI = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double sr = xr[i], si = xi[i];
            for (int j = i + 1; j < n; j++) {
                sr -= mr[i][j] * outR[j] - mi[i][j] * outI[j];
                si -= mr[i][j] * outI[j] + mi[i][j] * outR[j];
            }
            double[] x = cdiv(sr, si, mr[i][i], mi[i][i]);
            outR[i] = x[0]; outI[i] = x[1];
        }
        return new double[][]{outR, outI};
    }

    public static class CsrMatrix {
        public final int n;
        public final int[] rowPtr, colIdx;
        public final double[] val;

        public CsrMatrix(int n, int[] rowPtr, int[] colIdx, double[] val) {
            this.n = n; this.rowPtr = rowPtr; this.colIdx = colIdx; this.val = val;
        }

        public void apply(double[] x, double[] y) {
            for (int i = 0; i < n; i++) {
                double s = 0.0;
                for (int p = rowPtr[i]; p < rowPtr[i + 1]; p++) s += val[p] * x[colIdx[p]];
                y[i] = s;
            }
        }

        public double[] mv(double[] x) { double[] y = new double[n]; apply(x, y); return y; }

        public double diagonal(int i) {
            for (int p = rowPtr[i]; p < rowPtr[i + 1]; p++) if (colIdx[p] == i) return val[p];
            return 0.0;
        }
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    public static CsrMatrix scaleAndSum(CsrMatrix a, double sa, CsrMatrix b, double sb) {
        Map<Integer, Double>[] rows = (Map<Integer, Double>[]) new HashMap[a.n];
        for (int i = 0; i < a.n; i++) rows[i] = new HashMap<>();
        for (int i = 0; i < a.n; i++) {
            for (int p = a.rowPtr[i]; p < a.rowPtr[i + 1]; p++) rows[i].put(a.colIdx[p], sa * a.val[p]);
            for (int p = b.rowPtr[i]; p < b.rowPtr[i + 1]; p++) {
                Integer c = b.colIdx[p];
                Double old = rows[i].get(c);
                rows[i].put(c, (old == null ? 0.0 : old) + sb * b.val[p]);
            }
        }
        return fromRowMaps(rows);
    }

    public static CsrMatrix fromRowMaps(Map<Integer, Double>[] rows) {
        int n = rows.length;
        int[] rp = new int[n + 1];
        List<Integer> cl = new ArrayList<>();
        List<Double> vl = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            rp[i] = cl.size();
            int[] ks = rows[i].keySet().stream().mapToInt(Integer::intValue).sorted().toArray();
            for (int key : ks) {
                double v = rows[i].get(key);
                if (Math.abs(v) < 1e-32) continue;
                cl.add(key);
                vl.add(v);
            }
        }
        rp[n] = cl.size();
        int[] ci = new int[cl.size()];
        double[] va = new double[cl.size()];
        for (int i = 0; i < ci.length; i++) { ci[i] = cl.get(i); va[i] = vl.get(i); }
        return new CsrMatrix(n, rp, ci, va);
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    public static CsrMatrix combineSparseTriples(int n, int[] rr, int[] cc, double[] vv) {
        Map<Integer, Double>[] rows = (Map<Integer, Double>[]) new HashMap[n];
        for (int i = 0; i < n; i++) rows[i] = new HashMap<>();
        for (int k = 0; k < rr.length; k++) {
            if (rr[k] < 0 || rr[k] >= n || cc[k] < 0 || cc[k] >= n) continue;
            Integer c = cc[k];
            Double old = rows[rr[k]].get(c);
            rows[rr[k]].put(c, (old == null ? 0.0 : old) + vv[k]);
        }
        return fromRowMaps(rows);
    }

    /** Restarted complex GMRES(m) using Modified Gram-Schmidt and complex Householder QR. */
    public static double[][] solveComplexGmres(ComplexOp op, double[] br, double[] bi, double tol, int maxOuterRestart, int restart, int[] itOut) {
        int n = br.length;
        double[] xr = new double[n], xi = new double[n];
        double nb = cnorm(br, bi);
        if (nb == 0.0) { if (itOut != null && itOut.length > 0) itOut[0] = 0; return new double[][]{xr, xi}; }
        int totalIt = 0;
        double[] ar = new double[n], ai = new double[n];
        for (int cyc = 0; cyc < maxOuterRestart; cyc++) {
            op.apply(xr, xi, ar, ai);
            double[] rr = new double[n], ri = new double[n];
            for (int i = 0; i < n; i++) { rr[i] = br[i] - ar[i]; ri[i] = bi[i] - ai[i]; }
            double beta = cnorm(rr, ri);
            if (beta <= tol * nb) { if (itOut != null && itOut.length > 0) itOut[0] = totalIt; return new double[][]{xr, xi}; }

            int m = Math.min(restart, n);
            double[][] vr = new double[m + 1][], vi = new double[m + 1][];
            vr[0] = new double[n]; vi[0] = new double[n];
            for (int i = 0; i < n; i++) { vr[0][i] = rr[i] / beta; vi[0][i] = ri[i] / beta; }
            double[][] hr = new double[m + 1][m], hi = new double[m + 1][m];
            double[] gr = new double[m + 1], gi = new double[m + 1];
            gr[0] = beta;
            double[] hu1r = new double[m], hu1i = new double[m], hu2r = new double[m], hu2i = new double[m], hsc = new double[m];

            int ns = 0;
            boolean happyBreakdown = false;
            for (int j = 0; j < m; j++) {
                ns = j + 1;
                totalIt++;
                op.apply(vr[j], vi[j], ar, ai);
                double[] wr = ar.clone(), wi = ai.clone();
                for (int i = 0; i <= j; i++) {
                    double[] hij = cdot(vr[i], vi[i], wr, wi);
                    hr[i][j] = hij[0]; hi[i][j] = hij[1];
                    for (int k = 0; k < n; k++) {
                        wr[k] -= hij[0] * vr[i][k] - hij[1] * vi[i][k];
                        wi[k] -= hij[0] * vi[i][k] + hij[1] * vr[i][k];
                    }
                }
                double hNext = cnorm(wr, wi);
                hr[j + 1][j] = hNext; hi[j + 1][j] = 0.0;
                vr[j + 1] = new double[n]; vi[j + 1] = new double[n];
                if (hNext > 1e-30) {
                    for (int k = 0; k < n; k++) { vr[j + 1][k] = wr[k] / hNext; vi[j + 1][k] = wi[k] / hNext; }
                }

                for (int i = 0; i < j; i++) {
                    double[] u = applyHouseholder2(hr[i][j], hi[i][j], hr[i + 1][j], hi[i + 1][j],
                            hu1r[i], hu1i[i], hu2r[i], hu2i[i], hsc[i]);
                    hr[i][j] = u[0]; hi[i][j] = u[1]; hr[i + 1][j] = u[2]; hi[i + 1][j] = u[3];
                }

                double aR = hr[j][j], aI = hi[j][j], bR = hr[j + 1][j], bI = hi[j + 1][j];
                double aAbs = Math.hypot(aR, aI), bAbs = Math.hypot(bR, bI);
                double betaAbs = Math.hypot(aAbs, bAbs);
                double sc;
                if (betaAbs == 0.0 || bAbs < 1e-30 * betaAbs) {
                    hu1r[j] = 1.0; hu1i[j] = 0.0; hu2r[j] = 0.0; hu2i[j] = 0.0; sc = 0.0;
                    hr[j + 1][j] = 0.0; hi[j + 1][j] = 0.0;
                } else {
                    double phR = (aAbs > 0.0) ? aR / aAbs : 1.0, phI = (aAbs > 0.0) ? aI / aAbs : 0.0;
                    hu1r[j] = aR + phR * betaAbs; hu1i[j] = aI + phI * betaAbs;
                    hu2r[j] = bR; hu2i[j] = bI;
                    double uNorm2 = hu1r[j] * hu1r[j] + hu1i[j] * hu1i[j] + hu2r[j] * hu2r[j] + hu2i[j] * hu2i[j];
                    sc = uNorm2 > 0.0 ? 2.0 / uNorm2 : 0.0;
                }
                hsc[j] = sc;
                double[] uNew = applyHouseholder2(hr[j][j], hi[j][j], hr[j + 1][j], hi[j + 1][j],
                        hu1r[j], hu1i[j], hu2r[j], hu2i[j], sc);
                hr[j][j] = uNew[0]; hi[j][j] = uNew[1]; hr[j + 1][j] = 0.0; hi[j + 1][j] = 0.0;

                double[] uG = applyHouseholder2(gr[j], gi[j], gr[j + 1], gi[j + 1], hu1r[j], hu1i[j], hu2r[j], hu2i[j], sc);
                gr[j] = uG[0]; gi[j] = uG[1]; gr[j + 1] = uG[2]; gi[j + 1] = uG[3];

                if (Math.hypot(gr[j + 1], gi[j + 1]) <= tol * nb || hNext <= 1e-30 * Math.max(beta, 1.0)) {
                    happyBreakdown = true;
                    break;
                }
            }

            double[] yr = new double[ns], yi = new double[ns];
            for (int i = ns - 1; i >= 0; i--) {
                double sr = gr[i], si = gi[i];
                for (int j = i + 1; j < ns; j++) {
                    sr -= hr[i][j] * yr[j] - hi[i][j] * yi[j];
                    si -= hr[i][j] * yi[j] + hi[i][j] * yr[j];
                }
                double[] x = cdiv(sr, si, hr[i][i], hi[i][i]);
                yr[i] = x[0]; yi[i] = x[1];
            }
            for (int j = 0; j < ns; j++) {
                for (int k = 0; k < n; k++) {
                    xr[k] += yr[j] * vr[j][k] - yi[j] * vi[j][k];
                    xi[k] += yr[j] * vi[j][k] + yi[j] * vr[j][k];
                }
            }
            op.apply(xr, xi, ar, ai);
            double[] tr2 = new double[n], ti2 = new double[n];
            for (int i = 0; i < n; i++) { tr2[i] = br[i] - ar[i]; ti2[i] = bi[i] - ai[i]; }
            double trueRes = cnorm(tr2, ti2);
            if (trueRes <= tol * nb) { if (itOut != null && itOut.length > 0) itOut[0] = totalIt; return new double[][]{xr, xi}; }
            if (happyBreakdown) {
                // Arnoldi happy breakdown but true residual slightly above tol: one more restart if budget allows, else report
                continue;
            }
        }
        if (itOut != null && itOut.length > 0) itOut[0] = totalIt;
        return new double[][]{xr, xi};
    }

    private static double[] applyHouseholder2(double ar, double ai, double br, double bi,
                                             double u1r, double u1i, double u2r, double u2i, double scale) {
        if (scale == 0.0) return new double[]{ar, ai, br, bi};
        double vrDot = (u1r * ar + u1i * ai) + (u2r * br + u2i * bi);
        double viDot = (u1r * ai - u1i * ar) + (u2r * bi - u2i * br);
        double cr = scale * vrDot, ci = scale * viDot;
        double out1r = ar - (u1r * cr - u1i * ci);
        double out1i = ai - (u1r * ci + u1i * cr);
        double out2r = br - (u2r * cr - u2i * ci);
        double out2i = bi - (u2r * ci + u2i * cr);
        return new double[]{out1r, out1i, out2r, out2i};
    }

    public static double[] solveCsrReal(CsrMatrix a, double[] b, double tol) {
        if (a.n <= 96) {
            double[][] dense = new double[a.n][a.n];
            for (int i = 0; i < a.n; i++) for (int p = a.rowPtr[i]; p < a.rowPtr[i + 1]; p++) dense[i][a.colIdx[p]] = a.val[p];
            return solveDenseReal(dense, b);
        }
        double[] invD = new double[a.n];
        for (int i = 0; i < a.n; i++) {
            double d = a.diagonal(i);
            invD[i] = Math.abs(d) > 1e-30 ? 1.0 / d : 1.0;
        }
        RealOp op = (x, y) -> {
            double[] sx = new double[x.length];
            for (int i = 0; i < x.length; i++) sx[i] = x[i] * invD[i];
            a.apply(sx, y);
            for (int i = 0; i < y.length; i++) y[i] *= invD[i];
        };
        double[] bs = new double[b.length];
        for (int i = 0; i < b.length; i++) bs[i] = b[i] * invD[i];
        double[] ys = solveRealBiCgStab(op, bs, tol, 5000, null);
        double[] out = new double[a.n];
        for (int i = 0; i < a.n; i++) out[i] = ys[i] * invD[i];
        return out;
    }

    public static double[][] solveCsrComplex(CsrMatrix ar, CsrMatrix ai, double[] br, double[] bi, double tol) {
        int n = ar.n;
        if (n <= 96) {
            double[][] dr = new double[n][n], di = new double[n][n];
            for (int i = 0; i < n; i++) {
                for (int p = ar.rowPtr[i]; p < ar.rowPtr[i + 1]; p++) dr[i][ar.colIdx[p]] = ar.val[p];
                for (int p = ai.rowPtr[i]; p < ai.rowPtr[i + 1]; p++) di[i][ai.colIdx[p]] = ai.val[p];
            }
            return solveDenseComplex(dr, di, br, bi);
        }
        final double[] axR = new double[n], axI = new double[n], bxR = new double[n], bxI = new double[n];
        ComplexOp base = new ComplexOp() {
            public void apply(double[] xr, double[] xi, double[] yr, double[] yi) {
                ar.apply(xr, axR); ai.apply(xi, axI);
                ar.apply(xi, bxR); ai.apply(xr, bxI);
                for (int i = 0; i < n; i++) { yr[i] = axR[i] - axI[i]; yi[i] = bxR[i] + bxI[i]; }
            }
        };
        final double[] dr = new double[n], di = new double[n];
        for (int i = 0; i < n; i++) {
            double r = ar.diagonal(i), im = ai.diagonal(i);
            double d = r * r + im * im;
            if (d < 1e-60) { dr[i] = 1.0; di[i] = 0.0; } else { dr[i] = r / d; di[i] = -im / d; }
        }
        ComplexOp scaled = new ComplexOp() {
            public void apply(double[] xr, double[] xi, double[] yr, double[] yi) {
                double[] sxr = new double[n], sxi = new double[n];
                for (int i = 0; i < n; i++) {
                    sxr[i] = dr[i] * xr[i] - di[i] * xi[i];
                    sxi[i] = dr[i] * xi[i] + di[i] * xr[i];
                }
                base.apply(sxr, sxi, yr, yi);
                for (int i = 0; i < n; i++) {
                    double tr = yr[i], ti = yi[i];
                    yr[i] = dr[i] * tr - di[i] * ti;
                    yi[i] = dr[i] * ti + di[i] * tr;
                }
            }
        };
        double[] sbr = new double[n], sbi = new double[n];
        for (int i = 0; i < n; i++) { sbr[i] = dr[i] * br[i] - di[i] * bi[i]; sbi[i] = dr[i] * bi[i] + di[i] * br[i]; }
        double[][] ys = solveComplexBiCgStab(scaled, sbr, sbi, tol, 6000, null);
        for (int i = 0; i < n; i++) {
            double r = dr[i] * ys[0][i] - di[i] * ys[1][i];
            double im = dr[i] * ys[1][i] + di[i] * ys[0][i];
            ys[0][i] = r; ys[1][i] = im;
        }
        return ys;
    }

    public static double[][] solveCsrComplexIlu0(CsrMatrix ar, CsrMatrix ai, double[] br, double[] bi, double tol) {
        return solveCsrComplexIlu0(ar, ai, br, bi, tol, 4000, null);
    }

    /**
     * Right-preconditioned BiCGSTAB with ILU(0) factorization on the union CSR sparsity pattern.
     * True residual of original system Ax=b is controlled directly by tol (right preconditioning).
     */
    @SuppressWarnings("unchecked")
    public static double[][] solveCsrComplexIlu0(CsrMatrix ar, CsrMatrix ai, double[] br, double[] bi,
                                                 double tol, int maxIter, int[] itOut) {
        int n = ar.n;
        if (ai.n != n || br.length != n || bi.length != n) {
            throw new IllegalArgumentException("Matrix and RHS dimensions must match for ILU0 solve");
        }
        final Map<Integer, Integer>[] rowMap = new Map[n];
        final int[][] rpTmp = new int[n][];
        for (int i = 0; i < n; i++) {
            Map<Integer, double[]> acc = new java.util.TreeMap<>();
            acc.put(i, new double[]{0.0, 0.0});
            for (int p = ar.rowPtr[i]; p < ar.rowPtr[i + 1]; p++) {
                int c = ar.colIdx[p];
                double[] v = acc.get(c);
                if (v == null) { v = new double[2]; acc.put(c, v); }
                v[0] += ar.val[p];
            }
            for (int p = ai.rowPtr[i]; p < ai.rowPtr[i + 1]; p++) {
                int c = ai.colIdx[p];
                double[] v = acc.get(c);
                if (v == null) { v = new double[2]; acc.put(c, v); }
                v[1] += ai.val[p];
            }
            int[] cols = new int[acc.size()];
            Map<Integer, Integer> posOf = new HashMap<>();
            int idx = 0;
            for (Map.Entry<Integer, double[]> e : acc.entrySet()) {
                cols[idx] = e.getKey().intValue();
                posOf.put(cols[idx], idx);
                idx++;
            }
            rpTmp[i] = cols;
            rowMap[i] = posOf;
        }
        int[] rp = new int[n + 1];
        int nnz = 0;
        for (int i = 0; i < n; i++) { rp[i] = nnz; nnz += rpTmp[i].length; }
        rp[n] = nnz;
        final int[] ci = new int[nnz];
        final double[] luR = new double[nnz], luI = new double[nnz];
        final int[] diagPos = new int[n];
        int cursor = 0;
        for (int i = 0; i < n; i++) {
            int[] cols = rpTmp[i];
            Map<Integer, double[]> vals = new java.util.TreeMap<>();
            for (int c : cols) vals.put(c, new double[2]);
            for (int p = ar.rowPtr[i]; p < ar.rowPtr[i + 1]; p++) vals.get(ar.colIdx[p])[0] += ar.val[p];
            for (int p = ai.rowPtr[i]; p < ai.rowPtr[i + 1]; p++) vals.get(ai.colIdx[p])[1] += ai.val[p];
            for (int c : cols) {
                ci[cursor] = c;
                luR[cursor] = vals.get(c)[0];
                luI[cursor] = vals.get(c)[1];
                if (c == i) diagPos[i] = cursor;
                cursor++;
            }
        }

        for (int i = 0; i < n; i++) {
            for (int j = rp[i]; j < rp[i + 1]; j++) {
                int k = ci[j];
                if (k >= i) continue;
                int dk = diagPos[k];
                double ur = luR[dk], ui = luI[dk];
                double d = ur * ur + ui * ui;
                if (d < 1e-60) d = 1e-60;
                double lr = (luR[j] * ur + luI[j] * ui) / d;
                double li = (luI[j] * ur - luR[j] * ui) / d;
                luR[j] = lr;
                luI[j] = li;
                for (int q = rp[k]; q < rp[k + 1]; q++) {
                    int c = ci[q];
                    if (c <= k) continue;
                    Integer posObj = rowMap[i].get(c);
                    if (posObj == null) continue;
                    int pos = posObj.intValue();
                    luR[pos] -= lr * luR[q] - li * luI[q];
                    luI[pos] -= lr * luI[q] + li * luR[q];
                }
            }
            int dp = diagPos[i];
            double dmag = Math.hypot(luR[dp], luI[dp]);
            if (dmag < 1e-20) { luR[dp] = 1e-20; luI[dp] = 0.0; }
        }

        final double[] minvR = new double[n], minvI = new double[n];
        final ComplexOp minv = new ComplexOp() {
            public void apply(double[] xr, double[] xi, double[] yr, double[] yi) {
                double[] outR = minvR, outI = minvI;
                for (int i = 0; i < n; i++) {
                    double sr = xr[i], si = xi[i];
                    for (int p = rp[i]; p < rp[i + 1]; p++) {
                        int c = ci[p];
                        if (c >= i) continue;
                        sr -= luR[p] * outR[c] - luI[p] * outI[c];
                        si -= luR[p] * outI[c] + luI[p] * outR[c];
                    }
                    outR[i] = sr;
                    outI[i] = si;
                }
                for (int i = n - 1; i >= 0; i--) {
                    double sr = outR[i], si = outI[i];
                    for (int p = rp[i]; p < rp[i + 1]; p++) {
                        int c = ci[p];
                        if (c <= i) continue;
                        sr -= luR[p] * outR[c] - luI[p] * outI[c];
                        si -= luR[p] * outI[c] + luI[p] * outR[c];
                    }
                    int dp = diagPos[i];
                    double ur = luR[dp], ui = luI[dp];
                    double d = ur * ur + ui * ui;
                    if (d < 1e-60) d = 1e-60;
                    outR[i] = (sr * ur + si * ui) / d;
                    outI[i] = (si * ur - sr * ui) / d;
                }
                System.arraycopy(outR, 0, yr, 0, n);
                System.arraycopy(outI, 0, yi, 0, n);
            }
        };
        final CsrMatrix far = ar, fai = ai;
        final double[] t1r = new double[n], t1i = new double[n], t2r = new double[n], t2i = new double[n];
        ComplexOp amOp = new ComplexOp() {
            public void apply(double[] xr, double[] xi, double[] yr, double[] yi) {
                minv.apply(xr, xi, t1r, t1i);
                for (int i = 0; i < n; i++) { t2r[i] = 0.0; t2i[i] = 0.0; }
                for (int i = 0; i < n; i++) {
                    double sr = 0.0, si = 0.0;
                    for (int p = far.rowPtr[i]; p < far.rowPtr[i + 1]; p++) {
                        int c = far.colIdx[p];
                        sr += far.val[p] * t1r[c];
                        si += far.val[p] * t1i[c];
                    }
                    for (int p = fai.rowPtr[i]; p < fai.rowPtr[i + 1]; p++) {
                        int c = fai.colIdx[p];
                        sr -= fai.val[p] * t1i[c];
                        si += fai.val[p] * t1r[c];
                    }
                    yr[i] = sr;
                    yi[i] = si;
                }
            }
        };
        double[][] v = solveComplexBiCgStab(amOp, br, bi, tol, maxIter, itOut);
        double[] xr = new double[n], xi = new double[n];
        minv.apply(v[0], v[1], xr, xi);
        return new double[][]{xr, xi};
    }
}
