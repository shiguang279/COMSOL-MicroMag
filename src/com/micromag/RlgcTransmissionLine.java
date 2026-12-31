package com.micromag;

/**
 * Exact distributed RLGC transmission line two-port model in frequency domain.
 * Units: freq Hz, length m, R ohm/m, L H/m, G S/m, C F/m, Zref ohm.
 * Z and S matrices are returned as double[2] {real[2][2], imag[2][2]} matching MicroMagCoupling conventions.
 */
public final class RlgcTransmissionLine {

    private RlgcTransmissionLine() {
    }

    private static double[] cmul(double ar, double ai, double br, double bi) {
        return new double[]{ar * br - ai * bi, ar * bi + ai * br};
    }

    private static double[] cdiv(double ar, double ai, double br, double bi) {
        double d = br * br + bi * bi;
        if (d < 1e-300) d = 1e-300;
        return new double[]{(ar * br + ai * bi) / d, (ai * br - ar * bi) / d};
    }

    private static double[] csqrt(double ar, double ai) {
        double m = Math.hypot(ar, ai);
        double sr = Math.sqrt(Math.max(0.0, 0.5 * (m + ar)));
        double si = Math.sqrt(Math.max(0.0, 0.5 * (m - ar)));
        if (ai < 0.0) si = -si;
        return new double[]{sr, si};
    }

    private static void checkParams(double freqHz, double rPerM, double lPerM, double gPerM, double cPerM) {
        if (!Double.isFinite(freqHz) || freqHz < 0.0) throw new IllegalArgumentException("freqHz must be finite and non-negative");
        if (!Double.isFinite(rPerM) || rPerM < 0.0) throw new IllegalArgumentException("rPerM must be non-negative");
        if (!Double.isFinite(lPerM) || lPerM < 0.0) throw new IllegalArgumentException("lPerM must be non-negative");
        if (!Double.isFinite(gPerM) || gPerM < 0.0) throw new IllegalArgumentException("gPerM must be non-negative");
        if (!Double.isFinite(cPerM) || cPerM <= 0.0) throw new IllegalArgumentException("cPerM must be positive");
    }

    /** Returns [gammaRe, gammaIm] (1/m) and [zcRe, zcIm] (ohm) packed as a single length-4 array. */
    public static double[] propagationConstantAndImpedance(double freqHz, double rPerM, double lPerM,
                                                           double gPerM, double cPerM) {
        checkParams(freqHz, rPerM, lPerM, gPerM, cPerM);
        double w = 2.0 * Math.PI * freqHz;
        double zr = rPerM, zi = w * lPerM;
        double yr = gPerM, yi = w * cPerM;
        double[] g2 = cmul(zr, zi, yr, yi);
        double[] gam = csqrt(g2[0], g2[1]);
        double[] ratio = cdiv(zr, zi, yr, yi);
        double[] zc = csqrt(ratio[0], ratio[1]);
        return new double[]{gam[0], gam[1], zc[0], zc[1]};
    }

    /** Returns [zReal[2][2], zImag[2][2]] of the exact distributed RLGC two-port. */
    public static double[][][] zParameters(double freqHz, double lengthM, double rPerM, double lPerM,
                                           double gPerM, double cPerM) {
        if (!Double.isFinite(lengthM) || lengthM <= 0.0) throw new IllegalArgumentException("lengthM must be positive");
        double[] gz = propagationConstantAndImpedance(freqHz, rPerM, lPerM, gPerM, cPerM);
        double x = gz[0] * lengthM, y = gz[1] * lengthM;
        double sinhX = Math.sinh(x), coshX = Math.cosh(x);
        double shR = sinhX * Math.cos(y), shI = coshX * Math.sin(y);
        double chR = coshX * Math.cos(y), chI = sinhX * Math.sin(y);
        double[] z12 = cdiv(gz[2], gz[3], shR, shI);
        double[] coth = cdiv(chR, chI, shR, shI);
        double[] z11 = cmul(gz[2], gz[3], coth[0], coth[1]);
        double[][] zr = new double[][]{{z11[0], z12[0]}, {z12[0], z11[0]}};
        double[][] zi = new double[][]{{z11[1], z12[1]}, {z12[1], z11[1]}};
        return new double[][][]{zr, zi};
    }

    /** Returns [sReal[2][2], sImag[2][2]] referenced to zRefOhm. */
    public static double[][][] sParameters(double freqHz, double lengthM, double rPerM, double lPerM,
                                           double gPerM, double cPerM, double zRefOhm) {
        double[][][] z = zParameters(freqHz, lengthM, rPerM, lPerM, gPerM, cPerM);
        return MicroMagFerrite.zToS(z[0], z[1], zRefOhm);
    }
}
