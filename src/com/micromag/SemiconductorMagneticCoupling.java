package com.micromag;

/**
 * Micromagnetics and semiconductor/spin-transport coupling models.
 * Provides spin Hall polarization from charge current and layer normal, inverse spin Hall voltage,
 * GMR/TMR/AMR magnetoresistive readout laws, exact-boundary finite-difference steady 1D spin accumulation,
 * and a bidirectional voltage-driven magnetoresistive loop coupled RK4 simulation with LlgNonlinear.
 * Units follow SI (fields in A/m, current density in A/m^2, lengths in m, times in s).
 */
public final class SemiconductorMagneticCoupling {

    private SemiconductorMagneticCoupling() {
    }

    private static double dot3(double[] a, double[] b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    private static double[] cross3(double[] a, double[] b) {
        return new double[]{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    private static void checkVec3(double[] v, String name) {
        if (v == null || v.length != 3) throw new IllegalArgumentException(name + " must be double[3]");
        for (double x : v) if (!Double.isFinite(x)) throw new IllegalArgumentException(name + " has non-finite entry");
    }

    /** Spin diffusion length lambda_sf = sqrt(D_s * tau_sf) in meters (ds in m^2/s, tauSf in s). */
    public static double spinDiffusionLength(double ds, double tauSf) {
        if (!(ds > 0.0) || !(tauSf > 0.0) || !Double.isFinite(ds) || !Double.isFinite(tauSf)) {
            throw new IllegalArgumentException("ds and tauSf must be finite positive");
        }
        return Math.sqrt(ds * tauSf);
    }

    /**
     * Transverse spin Hall polarization vector s = normalize(normal) x jCharge / jRef.
     * Matches the domain weak-form spin Hall field direction used by the physics interfaces.
     */
    public static double[] spinHallPolarization(double[] jCharge, double[] normal, double jRef) {
        checkVec3(jCharge, "jCharge");
        checkVec3(normal, "normal");
        if (jRef == 0.0 || !Double.isFinite(jRef)) throw new IllegalArgumentException("jRef must be finite nonzero");
        double[] n = LlgNonlinear.unit(normal);
        double[] c = cross3(n, jCharge);
        return new double[]{c[0] / jRef, c[1] / jRef, c[2] / jRef};
    }

    /**
     * Inverse spin Hall open-circuit voltage V_ISHE = thetaSH * resistivity * (lengthM / thicknessM) * jsIn.
     * jsIn is the spin current density expressed in electrical-equivalent current density units (A/m^2),
     * resistivity in ohm*m, lengthM along voltage probe direction and thicknessM along spin flow direction.
     */
    public static double inverseSpinHallVoltage(double jsIn, double thetaSH, double resistivity,
                                                double lengthM, double thicknessM) {
        if (!Double.isFinite(jsIn) || !Double.isFinite(thetaSH) || !Double.isFinite(resistivity)
                || !(resistivity > 0.0) || !(lengthM > 0.0) || !(thicknessM > 0.0)
                || !Double.isFinite(lengthM) || !Double.isFinite(thicknessM)) {
            throw new IllegalArgumentException("invalid ISHE parameters");
        }
        return thetaSH * resistivity * (lengthM / thicknessM) * jsIn;
    }

    /** Julliere tunneling magnetoresistance ratio (R_AP - R_P)/R_P = 2*P1*P2/(1 - P1*P2). */
    public static double juliereTmr(double p1, double p2) {
        if (!Double.isFinite(p1) || !Double.isFinite(p2) || Math.abs(p1 * p2) >= 1.0) {
            throw new IllegalArgumentException("polarizations require |p1*p2| < 1");
        }
        return 2.0 * p1 * p2 / (1.0 - p1 * p2);
    }

    /** Angle-dependent MTJ resistance R(theta) = R_P + (R_AP - R_P)/2 * (1 - mDotRef). */
    public static double mtjResistance(double rParallel, double rAntiparallel, double mDotRef) {
        if (!(rParallel > 0.0) || !(rAntiparallel >= rParallel) || !Double.isFinite(rParallel)
                || !Double.isFinite(rAntiparallel) || !Double.isFinite(mDotRef)) {
            throw new IllegalArgumentException("require rParallel > 0 and rAntiparallel >= rParallel");
        }
        double md = Math.max(-1.0, Math.min(1.0, mDotRef));
        return rParallel + 0.5 * (rAntiparallel - rParallel) * (1.0 - md);
    }

    /** Two-current model CPP-GMR ratio (R_AP - R_P)/R_P = (rUp - rDown)^2 / (4*rUp*rDown). */
    public static double gmrRatio(double rUp, double rDown) {
        if (!(rUp > 0.0) || !(rDown > 0.0) || !Double.isFinite(rUp) || !Double.isFinite(rDown)) {
            throw new IllegalArgumentException("rUp and rDown must be finite positive");
        }
        double d = rUp - rDown;
        return d * d / (4.0 * rUp * rDown);
    }

    /** Anisotropic magnetoresistance resistivity rho0 * (1 + etaAmr * (normalize(m) . normalize(jDir))^2). */
    public static double amrResistivity(double rho0, double etaAmr, double[] m, double[] jDir) {
        if (!Double.isFinite(rho0) || rho0 <= 0.0 || !Double.isFinite(etaAmr)) {
            throw new IllegalArgumentException("rho0 must be positive finite and etaAmr finite");
        }
        checkVec3(m, "m");
        checkVec3(jDir, "jDir");
        double[] mu = LlgNonlinear.unit(m);
        double[] ju = LlgNonlinear.unit(jDir);
        double mdj = dot3(mu, ju);
        return rho0 * (1.0 + etaAmr * mdj * mdj);
    }

    /**
     * Solves steady 1D spin diffusion D_s mu'' - mu/tau_sf = 0 on [0, thickness] with outward/inward flux BCs
     * -D_s mu'(0) = qLeft (flux entering from left boundary) and D_s mu'(L) = qRight (flux leaving right boundary).
     * Uses second-order ghost-point Neumann conditions and a tridiagonal Thomas solve on nPoints uniform nodes.
     * Returns muS values at uniform nodes x_i = i * thickness / (nPoints - 1), i = 0..nPoints-1.
     */
    public static double[] solveSteadySpinAccumulation1D(double ds, double tauSf, double thickness,
                                                         double qLeft, double qRight, int nPoints) {
        spinDiffusionLength(ds, tauSf);
        if (!(thickness > 0.0) || !Double.isFinite(thickness) || !Double.isFinite(qLeft)
                || !Double.isFinite(qRight) || nPoints < 3) {
            throw new IllegalArgumentException("invalid 1D spin diffusion geometry/source parameters");
        }
        double h = thickness / (nPoints - 1);
        double diagInt = -2.0 * ds / (h * h) - 1.0 / tauSf;
        double off = ds / (h * h);
        int n = nPoints;
        double[] lower = new double[n - 1];
        double[] diag = new double[n];
        double[] upper = new double[n - 1];
        double[] rhs = new double[n];
        for (int i = 0; i < n - 1; i++) {
            lower[i] = off;
            upper[i] = off;
        }
        for (int i = 0; i < n; i++) diag[i] = diagInt;
        diag[0] = -2.0 * ds / (h * h) - 1.0 / tauSf;
        upper[0] = 2.0 * ds / (h * h);
        rhs[0] = -2.0 * qLeft / h;
        diag[n - 1] = -2.0 * ds / (h * h) - 1.0 / tauSf;
        lower[n - 2] = 2.0 * ds / (h * h);
        rhs[n - 1] = -2.0 * qRight / h;

        double[] cStar = new double[n - 1];
        double[] dStar = new double[n];
        cStar[0] = upper[0] / diag[0];
        dStar[0] = rhs[0] / diag[0];
        for (int i = 1; i < n - 1; i++) {
            double den = diag[i] - lower[i - 1] * cStar[i - 1];
            cStar[i] = upper[i] / den;
            dStar[i] = (rhs[i] - lower[i - 1] * dStar[i - 1]) / den;
        }
        double denLast = diag[n - 1] - lower[n - 2] * cStar[n - 2];
        dStar[n - 1] = (rhs[n - 1] - lower[n - 2] * dStar[n - 2]) / denLast;
        double[] mu = new double[n];
        mu[n - 1] = dStar[n - 1];
        for (int i = n - 2; i >= 0; i--) mu[i] = dStar[i] - cStar[i] * mu[i + 1];
        return mu;
    }

    /** Exact analytic muS(x) for the same boundary conditions as solveSteadySpinAccumulation1D, for cross-checking. */
    public static double analyticSteadySpinAccumulation(double x, double ds, double tauSf, double thickness,
                                                        double qLeft, double qRight) {
        double lam = spinDiffusionLength(ds, tauSf);
        double u = thickness / lam;
        double b = -qLeft * lam / ds;
        double a = (qRight * lam / ds - b * Math.cosh(u)) / Math.sinh(u);
        double xi = x / lam;
        return a * Math.cosh(xi) + b * Math.sinh(xi);
    }

    /**
     * Bidirectional time-domain coupling between a voltage-driven magnetoresistive (GMR/TMR/AMR-like) branch and LLG.
     * At each RK4 stage: mDotRef = m . normalize(mRef); R(m) from mtjResistance; I = vDrive/(rSeries + R);
     * j = I / areaM2; spin Hall effective field H_extra = (hSemi * j / jRef) * sigmaDir, where sigmaDir is the
     * unit transverse polarization normalize(normal x currentDir). Drives LLG via LlgNonlinear.dmDt hExtra channel.
     * Returns rows [t, m0, m1, m2, currentA, resistanceOhm] sampled every stride steps (always includes final step).
     */
    public static double[][] simulateMagnetoresistiveSpinLoop(
            double vDrive, double rSeries, double rP, double rAp, double[] mRef, double[] currentDir, double[] normal,
            double areaM2, double hSemi, double jRef, double[] hBias, double msAperM, double[] eK, double kFieldAperM,
            double gamma, double alpha, double dt, int nSteps, int stride, double[] mStart) {
        checkVec3(mRef, "mRef");
        checkVec3(currentDir, "currentDir");
        checkVec3(normal, "normal");
        checkVec3(hBias, "hBias");
        checkVec3(mStart, "mStart");
        if (eK != null && eK.length != 3) throw new IllegalArgumentException("eK must be null or double[3]");
        if (!(areaM2 > 0.0) || !(rSeries + rP > 0.0) || !(rP > 0.0) || !(rAp >= rP) || !(dt > 0.0)
                || jRef == 0.0 || nSteps < 1 || stride < 1
                || !Double.isFinite(vDrive) || !Double.isFinite(hSemi) || !Double.isFinite(msAperM)
                || !Double.isFinite(kFieldAperM) || !Double.isFinite(gamma) || !(alpha >= 0.0)) {
            throw new IllegalArgumentException("invalid magnetoresistive loop parameters");
        }
        final double[] mRefU = LlgNonlinear.unit(mRef);
        final double[] sig = LlgNonlinear.unit(cross3(LlgNonlinear.unit(normal), LlgNonlinear.unit(currentDir)));
        final int estRows = (nSteps / stride) + 2;
        double[][] rows = new double[estRows][6];
        int count = 0;
        double[] m = LlgNonlinear.unit(mStart);

        double rNow = mtjResistance(rP, rAp, dot3(m, mRefU));
        double iNow = vDrive / (rSeries + rNow);
        rows[count++] = new double[]{0.0, m[0], m[1], m[2], iNow, rNow};

        double t = 0.0;
        for (int step = 1; step <= nSteps; step++) {
            double[] k1 = loopRhs(m, vDrive, rSeries, rP, rAp, mRefU, sig, areaM2, hSemi, jRef, hBias, msAperM, eK, kFieldAperM, gamma, alpha);
            double[] k2 = loopRhs(combineUnit(m, k1, 0.5 * dt), vDrive, rSeries, rP, rAp, mRefU, sig, areaM2, hSemi, jRef, hBias, msAperM, eK, kFieldAperM, gamma, alpha);
            double[] k3 = loopRhs(combineUnit(m, k2, 0.5 * dt), vDrive, rSeries, rP, rAp, mRefU, sig, areaM2, hSemi, jRef, hBias, msAperM, eK, kFieldAperM, gamma, alpha);
            double[] k4 = loopRhs(combineUnit(m, k3, dt), vDrive, rSeries, rP, rAp, mRefU, sig, areaM2, hSemi, jRef, hBias, msAperM, eK, kFieldAperM, gamma, alpha);
            double[] mn = new double[3];
            for (int i = 0; i < 3; i++) mn[i] = m[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            m = LlgNonlinear.unit(mn);
            t = step * dt;
            if (step % stride == 0 || step == nSteps) {
                rNow = mtjResistance(rP, rAp, dot3(m, mRefU));
                iNow = vDrive / (rSeries + rNow);
                rows[count++] = new double[]{t, m[0], m[1], m[2], iNow, rNow};
            }
        }
        double[][] out = new double[count][6];
        System.arraycopy(rows, 0, out, 0, count);
        return out;
    }

    private static double[] combineUnit(double[] m, double[] k, double s) {
        return LlgNonlinear.unit(new double[]{m[0] + s * k[0], m[1] + s * k[1], m[2] + s * k[2]});
    }

    private static double[] loopRhs(double[] mStage, double vDrive, double rSeries, double rP, double rAp,
                                    double[] mRefU, double[] sig, double areaM2, double hSemi, double jRef,
                                    double[] hBias, double msAperM, double[] eK, double kFieldAperM,
                                    double gamma, double alpha) {
        double[] mu = LlgNonlinear.unit(mStage);
        double r = mtjResistance(rP, rAp, dot3(mu, mRefU));
        double iCur = vDrive / (rSeries + r);
        double j = iCur / areaM2;
        double scale = hSemi * (j / jRef);
        double[] hExtra = new double[]{scale * sig[0], scale * sig[1], scale * sig[2]};
        return LlgNonlinear.dmDt(mu, hBias, null, eK, kFieldAperM, msAperM, null, hExtra, gamma, alpha);
    }
}
