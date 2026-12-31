package com.micromag;

public class FerritePolder {

    private static double[] cross(double[] a, double[] b) {
        return new double[]{
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]
        };
    }

    private static double dot(double[] a, double[] b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    public static double[][] solve2x2(double[][] ar, double[][] ai, double[][] br, double[][] bi) {
        double ar00 = ar[0][0], ai00 = ai[0][0];
        double ar01 = ar[0][1], ai01 = ai[0][1];
        double ar10 = ar[1][0], ai10 = ai[1][0];
        double ar11 = ar[1][1], ai11 = ai[1][1];
        double b0r = br[0][0], b0i = bi[0][0];
        double b1r = br[1][0], b1i = bi[1][0];
        double dr = ar00 * ar11 - ai00 * ai11 - ar01 * ar10 + ai01 * ai10;
        double di = ar00 * ai11 + ai00 * ar11 - ar01 * ai10 - ai01 * ar10;
        double d2 = dr * dr + di * di;
        double n0r = b0r * ar11 - b0i * ai11 - ar01 * b1r + ai01 * b1i;
        double n0i = b0r * ai11 + b0i * ar11 - ar01 * b1i - ai01 * b1r;
        double n1r = ar00 * b1r - ai00 * b1i - b0r * ar10 + b0i * ai10;
        double n1i = ar00 * b1i + ai00 * b1r - b0r * ai10 - b0i * ar10;
        return new double[][]{
            {(n0r * dr + n0i * di) / d2, (n0i * dr - n0r * di) / d2},
            {(n1r * dr + n1i * di) / d2, (n1i * dr - n1r * di) / d2}
        };
    }

    // L(x) real-coefficient part of linearized JAR LLG Eq.(13):
    // L(x) = -gamma*alpha*(m0 x x)*omega + gamma*(m0 x H_anis(x)) + gamma*(x x h0) plus i*omega*x handled separately.
    private static double[] opLreal(double[] v, double[] m0, double[] h0, double[] eK, double K, double gamma) {
        double eKn2 = dot(eK, eK);
        double[] r = new double[3];
        double[] crossAnis = new double[3];
        if (eKn2 > 0) {
            double dotEK = dot(eK, v);
            double[] hani = {K * dotEK * eK[0] / eKn2, K * dotEK * eK[1] / eKn2, K * dotEK * eK[2] / eKn2};
            crossAnis = cross(m0, hani);
        }
        double[] vcrossH0 = cross(v, h0);
        for (int i = 0; i < 3; i++) r[i] = gamma * crossAnis[i] + gamma * vcrossH0[i];
        return r;
    }

    private static double[] opLimagRate(double[] v, double[] m0, double alpha, double omega) {
        // Coefficient multiplying i in L(x): i*omega*x - i*omega*alpha*(m0 x x) -> imag part = omega*(x - alpha*(m0 x x))
        double[] m0crossV = cross(m0, v);
        double[] r = new double[3];
        for (int i = 0; i < 3; i++) r[i] = omega * (v[i] - alpha * m0crossV[i]);
        return r;
    }

    private static double[] orthoUnit(double[] m0) {
        double n0 = Math.sqrt(dot(m0, m0));
        double[] u0 = {m0[0] / n0, m0[1] / n0, m0[2] / n0};
        double[] ax = (Math.abs(u0[0]) < 0.9) ? new double[]{1.0, 0.0, 0.0} : new double[]{0.0, 1.0, 0.0};
        double d = dot(u0, ax);
        double[] e = {ax[0] - d * u0[0], ax[1] - d * u0[1], ax[2] - d * u0[2]};
        double ne = Math.sqrt(dot(e, e));
        return new double[]{e[0] / ne, e[1] / ne, e[2] / ne};
    }

    public static double[] llgDmForDh(double[] dh, double[] m0, double[] h0, double[] eK,
                                      double K, double gamma, double alpha, double freqHz) {
        double omega = 2.0 * Math.PI * freqHz;
        double[] e1 = orthoUnit(m0);
        double[] e2 = cross(m0, e1);
        double[][] lr = new double[2][2], li = new double[2][2];
        for (int j = 0; j < 2; j++) {
            double[] ej = (j == 0) ? e1 : e2;
            double[] lre = opLreal(ej, m0, h0, eK, K, gamma);
            double[] lim = opLimagRate(ej, m0, alpha, omega);
            for (int i = 0; i < 2; i++) {
                double[] ei = (i == 0) ? e1 : e2;
                lr[i][j] = dot(lre, ei);
                li[i][j] = dot(lim, ei);
            }
        }
        double[] bvec = cross(m0, dh);
        double[][] br = {{-gamma * dot(bvec, e1)}, {-gamma * dot(bvec, e2)}};
        double[][] bi = {{0.0}, {0.0}};
        double[][] x = solve2x2(lr, li, br, bi);
        double[] dm6 = new double[6];
        for (int k = 0; k < 3; k++) {
            dm6[k] = x[0][0] * e1[k] + x[1][0] * e2[k];
            dm6[k + 3] = x[0][1] * e1[k] + x[1][1] * e2[k];
        }
        return dm6;
    }

    public static double[][] murTensorAtFreq(double freqHz, double Ms, double gamma, double alpha,
                                             double[] m0, double[] h0, double[] eK, double K) {
        double[][] r = new double[3][3], im = new double[3][3];
        double[][] basis = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        for (int col = 0; col < 3; col++) {
            double[] dm6 = llgDmForDh(basis[col], m0, h0, eK, K, gamma, alpha, freqHz);
            for (int row = 0; row < 3; row++) {
                r[row][col] = (row == col ? 1.0 : 0.0) + Ms * dm6[row];
                im[row][col] = Ms * dm6[row + 3];
            }
        }
        return new double[][]{flatten(r), flatten(im)};
    }

    private static double[] flatten(double[][] a) {
        double[] f = new double[9];
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) f[i * 3 + j] = a[i][j];
        return f;
    }
}
