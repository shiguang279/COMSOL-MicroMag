package com.micromag;

public class Fft {

    public static double[] trapezoidalWeights(double[] t) {
        int n = t.length;
        double[] w = new double[n];
        if (n < 2) return w;
        w[0] = 0.5 * (t[1] - t[0]);
        w[n - 1] = 0.5 * (t[n - 1] - t[n - 2]);
        for (int i = 1; i < n - 1; i++) w[i] = 0.5 * (t[i + 1] - t[i - 1]);
        return w;
    }

    public static double[][] dftAtFrequencies(double[] t, double[] xRe, double[] xIm,
                                              double[] freqHz, int windowType, double normHz) {
        int nT = t.length;
        int nF = freqHz.length;
        double[] w = trapezoidalWeights(t);
        double[] outR = new double[nF];
        double[] outI = new double[nF];
        double span = nT > 1 ? (t[nT - 1] - t[0]) : 1.0;
        for (int f = 0; f < nF; f++) {
            double wr = 0.0, wi = 0.0;
            double om = 2.0 * Math.PI * freqHz[f];
            for (int i = 0; i < nT; i++) {
                double win = 1.0;
                if (windowType == 1 && nT > 1) {
                    win = 0.5 * (1.0 - Math.cos(2.0 * Math.PI * i / (nT - 1)));
                }
                double wt = w[i] * win;
                double ph = om * (t[i] - (nT > 0 ? t[0] : 0.0));
                double cr = Math.cos(ph), cs = Math.sin(ph);
                // e^{-i*ph} kernel
                double re = xRe[i] * cr + (xIm == null ? 0.0 : xIm[i]) * cs;
                double im = (xIm == null ? 0.0 : xIm[i]) * cr - xRe[i] * cs;
                wr += wt * re;
                wi += wt * im;
            }
            double scale = 1.0;
            if (normHz > 0.0) scale = 2.0 / normHz;
            outR[f] = wr * scale;
            outI[f] = wi * scale;
        }
        return new double[][]{outR, outI};
    }

    public static double[][] fftReal(double[] xRe) {
        int n = xRe.length;
        int m = 1;
        while (m < n) m <<= 1;
        double[] r = new double[m];
        double[] im = new double[m];
        System.arraycopy(xRe, 0, r, 0, n);
        fftInPlace(r, im, false);
        double[][] half = new double[2][m / 2 + 1];
        for (int i = 0; i <= m / 2; i++) { half[0][i] = r[i]; half[1][i] = im[i]; }
        return half;
    }

    public static void fftInPlace(double[] re, double[] im, boolean inverse) {
        int n = re.length;
        int j = 0;
        for (int i = 0; i < n - 1; i++) {
            if (i < j) {
                double t = re[i]; re[i] = re[j]; re[j] = t;
                t = im[i]; im[i] = im[j]; im[j] = t;
            }
            int k = n >>> 1;
            while (k >= 1 && j >= k) { j -= k; k >>= 1; }
            j += k;
        }
        double sgn = inverse ? 1.0 : -1.0;
        for (int len = 2; len <= n; len <<= 1) {
            double ang = sgn * 2.0 * Math.PI / len;
            double wlr = Math.cos(ang), wli = Math.sin(ang);
            int half = len >>> 1;
            for (int i = 0; i < n; i += len) {
                double wr = 1.0, wi = 0.0;
                for (int k = 0; k < half; k++) {
                    int a = i + k, b = a + half;
                    double tr = wr * re[b] - wi * im[b];
                    double ti = wr * im[b] + wi * re[b];
                    re[b] = re[a] - tr; im[b] = im[a] - ti;
                    re[a] += tr; im[a] += ti;
                    double nwr = wr * wlr - wi * wli;
                    wi = wr * wli + wi * wlr;
                    wr = nwr;
                }
            }
        }
        if (inverse) {
            for (int i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
        }
    }
}
