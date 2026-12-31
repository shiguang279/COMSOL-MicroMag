package com.micromag;

/**
 * Analytic and eigenvalue-based spin-wave dispersion helpers consistent with JAR LLG conventions:
 * H in A/m, Ms in A/m, K (anisotropy field H_k) in A/m, gamma = gamma_SI*mu0 in m/(A*s) (default 2.21e5),
 * D_ex = 2*A_ex/(mu0*Ms) exchange field coefficient in A*m multiplying laplacian(m) (positive A_ex -> softening? sign set by field H_ex = +D_ex*lap(m)?).
 *
 * Sign convention in JAR LLG weak form: effective exchange field enters torque as m x H_ex with H_ex = D_ex*lap(m).
 * For plane wave m = m0 + dm*exp(i(k.r - omega t)), lap(dm) = -k^2*dm, so H_ex(k) = -D_ex*k^2*dm.
 */
public class SpinWaveDispersion {

    public static final double MU0 = 4.0e-7 * Math.PI;

    /** Convert exchange stiffness A_J in J/m to exchange field coefficient D_ex in A*m for given Ms in A/m: D_ex = 2*A_J/(mu0*Ms). */
    public static double exchangeFieldCoeffFromJoules(double aJoulesPerM, double msAperM) {
        return 2.0 * aJoulesPerM / (MU0 * msAperM);
    }

    /** Convert uniaxial anisotropy constant K1 in J/m^3 to anisotropy field H_k in A/m: H_k = 2*K1/(mu0*Ms). */
    public static double anisotropyFieldFromJoulesPerM3(double k1JoulesPerM3, double msAperM) {
        return 2.0 * k1JoulesPerM3 / (MU0 * msAperM);
    }

    /** In-plane Kittel FMR frequency in Hz (magnetization in plane along H0, perpendicular demag term Ms): f = gamma*sqrt(H0*(H0+Ms))/(2pi). */
    public static double kittelInPlaneHz(double h0AperM, double msAperM, double gammaMperAs) {
        return gammaMperAs * Math.sqrt(Math.max(0.0, h0AperM * (h0AperM + msAperM))) / (2.0 * Math.PI);
    }

    /** Backward-volume magnetostatic band lower edge f_L = gamma*H0/(2pi) and upper edge f_U = gamma*sqrt(H0*(H0+Ms))/(2pi). */
    public static double[] backwardVolumeBandHz(double h0AperM, double msAperM, double gammaMperAs) {
        double lo = gammaMperAs * Math.max(0.0, h0AperM) / (2.0 * Math.PI);
        double hi = kittelInPlaneHz(h0AperM, msAperM, gammaMperAs);
        return new double[]{lo, hi};
    }

    /** Damon-Eshbach surface spin-wave k limits: [sqrt(H0*(H0+Ms)), H0+Ms/2] * gamma/(2pi) Hz. */
    public static double[] damonEshbachBandLimitsHz(double h0AperM, double msAperM, double gammaMperAs) {
        double lo = kittelInPlaneHz(h0AperM, msAperM, gammaMperAs);
        double hi = gammaMperAs * (h0AperM + 0.5 * msAperM) / (2.0 * Math.PI);
        return new double[]{lo, hi};
    }

    /**
     * Hard-axis in-plane field tilted-equilibrium collective precession branch (uniaxial effective stiffness H_k along z,
     * external field H along in-plane hard axis x): for H < H_k, sin(theta0)=H/H_k, omega = gamma*sqrt(H_k^2 - H^2).
     * Returns [0, 0] when H >= H_k (coherent rotation branch limit reached; spin waves above require full LLG steady state).
     */
    public static double[] hardAxisSoftModeHz(double hkEffAperM, double hHardAperM, double gammaMperAs) {
        if (hHardAperM >= hkEffAperM || hkEffAperM <= 0.0) {
            return new double[]{0.0, 0.0};
        }
        double f = gammaMperAs * Math.sqrt(hkEffAperM * hkEffAperM - hHardAperM * hHardAperM) / (2.0 * Math.PI);
        double sinTh = hHardAperM / hkEffAperM;
        return new double[]{f, Math.toDegrees(Math.asin(Math.min(1.0, sinTh)))};
    }

    /**
     * Exact positive eigenfrequency in Hz of damped-free linearized LLG about unit equilibrium m0 with local field H0vec (A/m)
     * and exchange wave-vector term H_ex = -D_ex*k^2 * dm (i.e. dh_extra = [-D_ex*k^2*dmX, -D_ex*k^2*dmY, -D_ex*k^2*dmZ]).
     * Uses damping-free LLG: i*w*dm = -gamma*(m0 x (dh_ex + dH_loc) + dm x H0vec) with dH_loc = K*(eK.dm)*eK/knorm2.
     * Reconstructed 2x2 real operator L on basis (e1, e2) perpendicular to m0, returns two eigenfrequencies sorted ascending (Hz).
     */
    public static double[] eigenFreqsHz(double[] m0in, double[] h0vec, double[] eK, double kAperM, double dExAm, double kMagPerM,
                                        double gammaMperAs) {
        double[] m0 = norm3(m0in);
        double[] e1 = orthoUnit(m0);
        double[] e2 = cross(m0, e1);
        double k2 = kMagPerM * kMagPerM;
        double ekn2 = dot(eK, eK);
        double[][] L = new double[2][2];
        for (int j = 0; j < 2; j++) {
            double[] dj = (j == 0) ? e1 : e2;
            // delta H_eff = anisotropy(dm) + exchange(k*dm) with H_ex = -D_ex*k^2*dm -> dHex_j = -dExAm*k2*dj
            double[] hAn = new double[]{0.0, 0.0, 0.0};
            if (ekn2 > 0.0 && kAperM != 0.0) {
                double dotk = dot(eK, dj) * kAperM / ekn2;
                hAn[0] = dotk * eK[0]; hAn[1] = dotk * eK[1]; hAn[2] = dotk * eK[2];
            }
            double[] hTot = {hAn[0] - dExAm * k2 * dj[0], hAn[1] - dExAm * k2 * dj[1], hAn[2] - dExAm * k2 * dj[2]};
            // dm/dt = -gamma*(m0 x dh + dj x H0)
            double[] c1 = cross(m0, hTot);
            double[] c2 = cross(dj, h0vec);
            double[] rhs = {-gammaMperAs * (c1[0] + c2[0]), -gammaMperAs * (c1[1] + c2[1]), -gammaMperAs * (c1[2] + c2[2])};
            L[0][j] = dot(rhs, e1);
            L[1][j] = dot(rhs, e2);
        }
        // 2x2 matrix eigenvalues lambda^2 - tr*lambda + det = 0; eigenfrequencies f = |imag(lambda)|/(2pi) when oscillatory
        double tr = L[0][0] + L[1][1];
        double det = L[0][0] * L[1][1] - L[0][1] * L[1][0];
        double disc = tr * tr - 4.0 * det;
        if (disc >= 0.0) {
            double l1 = 0.5 * (tr - Math.sqrt(disc));
            double l2 = 0.5 * (tr + Math.sqrt(disc));
            return new double[]{Math.abs(l1) / (2.0 * Math.PI), Math.abs(l2) / (2.0 * Math.PI)};
        }
        double fosc = Math.sqrt(-disc) / (4.0 * Math.PI); // sqrt(4det-tr^2)/(4pi)? Im(lambda) = sqrt(-disc)/2 -> f = Im/(2pi) = sqrt(-disc)/(4pi)
        return new double[]{fosc, fosc};
    }

    private static double dot(double[] a, double[] b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

    private static double[] cross(double[] a, double[] b) {
        return new double[]{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    private static double[] norm3(double[] v) {
        double n = Math.sqrt(dot(v, v));
        return new double[]{v[0] / n, v[1] / n, v[2] / n};
    }

    private static double[] orthoUnit(double[] u0) {
        double[] ax = (Math.abs(u0[0]) < 0.9) ? new double[]{1.0, 0.0, 0.0} : new double[]{0.0, 1.0, 0.0};
        double d = dot(u0, ax);
        double[] e = {ax[0] - d * u0[0], ax[1] - d * u0[1], ax[2] - d * u0[2]};
        double n = Math.sqrt(dot(e, e));
        return new double[]{e[0] / n, e[1] / n, e[2] / n};
    }
}
