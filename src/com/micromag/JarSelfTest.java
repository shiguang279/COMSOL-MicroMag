package com.micromag;

import java.util.Random;

/**
 * In-JAR self verification entry point callable from COMSOL model methods or a standalone JVM.
 * Exercises frequency-linear, frequency-nonlinear, time-linear and time-nonlinear LLG MNA coupling,
 * sparse iterative solves, periodic shooting, passivity, transmission line Z, parallel sweep.
 */
public final class JarSelfTest {

    private JarSelfTest() {
    }

    private static void require(boolean cond, String msg) {
        if (!cond) {
            throw new AssertionError(msg);
        }
    }

    private static double relC(double r1, double i1, double r2, double i2) {
        return Math.hypot(r1 - r2, i1 - i2) / Math.max(Math.hypot(r2, i2), 1e-30);
    }

    private static double[] fourierPhasor(double[] times, double[] vals, double f0, double tStart) {
        double sr = 0.0, si = 0.0, wsum = 0.0;
        double w = 2.0 * Math.PI * f0;
        for (int i = 1; i < times.length; i++) {
            if (times[i] < tStart) continue;
            double dt = times[i] - times[i - 1];
            double tMid = 0.5 * (times[i] + times[i - 1]);
            double vMid = 0.5 * (vals[i] + vals[i - 1]);
            sr += vMid * Math.cos(w * tMid) * dt;
            si -= vMid * Math.sin(w * tMid) * dt;
            wsum += dt;
        }
        return new double[]{2.0 * sr / wsum, 2.0 * si / wsum};
    }

    private static MicroMagCoupling ferriteLoop(double L, double R, double fDrive, double vAmp,
                                                     double ms, double alpha, double hBiasZ,
                                                     double gh, double vFerM3, int[] retIdx) {
        MicroMagCoupling c = new MicroMagCoupling(2);
        c.addAcVoltageSource(1, 0, 0.0, vAmp, 0.0, fDrive);
        int colL = c.addInductor(1, 2, L);
        c.addResistor(2, 0, R);
        int fr = c.addFerriteRegion(ms, MicroMagCoupling.GAMMA_DEFAULT, alpha,
                new double[]{0, 0, hBiasZ}, new double[]{0, 0, 1}, new double[]{0, 0, 1}, 0.0, null);
        c.addFieldFromNetwork(fr, colL, gh, 0.0, 0.0);
        double phiX = MicroMagCoupling.MU0 * vFerM3 * gh;
        c.addEmfFromMagnetization(fr, colL, phiX, 0.0, 0.0);
        retIdx[0] = colL;
        retIdx[1] = 1;
        retIdx[2] = fr;
        return c;
    }

    private static MicroMagCoupling ladder(int nNodes, int nFer) {
        MicroMagCoupling c = new MicroMagCoupling(nNodes);
        Random rng = new Random(123);
        int[] inductCols = new int[nNodes - 1];
        for (int i = 1; i <= nNodes; i++) {
            c.addCapacitor(i, 0, 0.5e-12 + 0.1e-12 * (i % 3));
            if (i > 1) {
                inductCols[i - 2] = c.addInductor(i - 1, i, 4e-9);
                c.addResistor(i, 0, 500.0 + 50.0 * (i % 5));
            } else {
                c.addResistor(1, 0, 200.0);
            }
        }
        double gh = 1.5e3, vf = 5.0e-11;
        for (int r = 0; r < nFer; r++) {
            double hx = 0.2 * (rng.nextDouble() - 0.5), hy = 0.3 * (rng.nextDouble() - 0.5);
            int fi = c.addFerriteRegion(1.3926e5, MicroMagCoupling.GAMMA_DEFAULT, 0.05,
                    new double[]{0, 0, 2.0e5}, new double[]{0, 0, 1}, new double[]{0, 0, 1}, 0.0, null);
            int colA = inductCols[r % (nNodes - 1)];
            int colB = inductCols[(r * 7 + 3) % (nNodes - 1)];
            c.addFieldFromNetwork(fi, colA, gh, 0.2 * gh * hx, 0.0);
            c.addFieldFromNetwork(fi, colB, 0.3 * gh, 0.5 * gh * hy, 0.0);
            c.addEmfFromMagnetization(fi, colA, MicroMagCoupling.MU0 * vf * gh, 0.0, 0.0);
            c.addEmfFromMagnetization(fi, colB, 0.0, 0.7 * MicroMagCoupling.MU0 * vf * gh, 0.0);
        }
        return c;
    }

    public static String runAll() {
        long t0 = System.nanoTime();
        int checks = 0;
        StringBuilder sb = new StringBuilder("JAR_SELF_TEST_PASS ");

        // Frequency linear MNA analytic impedance
        double L = 20e-9, C = 1e-12, R = 200.0;
        MicroMagCoupling rc = new MicroMagCoupling(2);
        rc.addInductor(1, 2, L);
        rc.addCapacitor(2, 0, C);
        rc.addResistor(2, 0, R);
        rc.build();
        double maxZErr = 0.0;
        for (double f : new double[]{20e6, 80e6, 160e6}) {
            double[][][] zz = rc.solveImpedanceMatrix(f, new int[]{1}, true);
            double w = 2.0 * Math.PI * f;
            double d2 = 1.0 + (w * R * C) * (w * R * C);
            double zpr = R / d2, zpi = -R * w * R * C / d2;
            maxZErr = Math.max(maxZErr, Math.hypot(zz[0][0][0] - zpr, zz[1][0][0] - zpi - w * L) / (w * L));
        }
        require(maxZErr < 1e-11, "RLC Z mismatch " + maxZErr);
        checks++;
        sb.append("rlcZErr=").append(maxZErr).append(' ');

        // Linearized LLG frequency iterative vs dense and time vs frequency
        double fFer = 7.03e9, ms = 1.3926e5, alpha = 0.05, gh = 2.0e3, vFer = 1.0e-9;
        int[] idx = new int[3];
        MicroMagCoupling lc = ferriteLoop(10e-9, 60.0, fFer, 0.05, ms, alpha, 2.0e5, gh, vFer, idx);
        lc.build();
        int colL = idx[0];
        double[] br = new double[lc.stateDim()], bi = new double[lc.stateDim()];
        lc.fillFreqSourcePhasor(fFer, br, bi);
        MicroMagCoupling.FreqLinearResult fd = lc.solveFreqLinearAt(fFer, br, bi, true);
        MicroMagCoupling.FreqLinearResult fi = lc.solveFreqLinearAt(fFer, br, bi, false);
        double errDI = relC(fi.xRe[colL], fi.xIm[colL], fd.xRe[colL], fd.xIm[colL]);
        require(errDI < 1e-6 && fi.relResidual < 1e-5, "GMRES vs dense mismatch " + errDI);
        checks++;
        sb.append("gmresErr=").append(errDI).append(' ');

        double period = 1.0 / fFer;
        MicroMagCoupling.TimeResult tr = lc.simulateTransient(140 * period,
                new MicroMagCoupling.TimeConfig(period / 160.0, true), null, null, new int[]{colL, 1}, 1);
        double[] phT = fourierPhasor(tr.timesS, tr.probeSeries[0], fFer, 90 * period);
        double errTF = relC(phT[0], phT[1], fd.xRe[colL], fd.xIm[colL]);
        require(errTF < 0.03, "Linear time-freq mismatch " + errTF);
        checks++;
        sb.append("linTFErr=").append(errTF).append(' ');

        // Nonlinear LLG small-signal limit and norm conservation
        final double fDrive = 7.2e9, hSmall = 1e3;
        double period2 = 1.0 / fDrive;
        MicroMagCoupling linC = ferriteLoop(10e-9, 60.0, fDrive, 0.01, ms, alpha, 2.0e5, gh, vFer, new int[3]);
        linC.setExternalFieldWaveform(0, new MicroMagCoupling.Waveform() {
            public double value(double t) { return hSmall * Math.cos(2 * Math.PI * fDrive * t); }
        }, null, null);
        MicroMagCoupling nlC = ferriteLoop(10e-9, 60.0, fDrive, 0.01, ms, alpha, 2.0e5, gh, vFer, new int[3]);
        nlC.setExternalFieldWaveform(0, new MicroMagCoupling.Waveform() {
            public double value(double t) { return hSmall * Math.cos(2 * Math.PI * fDrive * t); }
        }, null, null);
        MicroMagCoupling.TimeResult tLin = linC.simulateTransient(100 * period2,
                new MicroMagCoupling.TimeConfig(period2 / 200.0, true), null, null, new int[0], 1);
        MicroMagCoupling.TimeResult tNl = nlC.simulateTransient(100 * period2,
                new MicroMagCoupling.TimeConfig(period2 / 200.0, false), null, null, new int[0], 1);
        double[] m2Lin = fourierPhasor(tLin.timesS, tLin.magSeries[1], fDrive, 60 * period2);
        double[] m2Nl = fourierPhasor(tNl.timesS, tNl.magSeries[1], fDrive, 60 * period2);
        double errSm = relC(m2Nl[0], m2Nl[1], m2Lin[0], m2Lin[1]);
        double normDev = 0.0;
        for (int i = 0; i < tNl.timesS.length; i++) {
            double nn = Math.hypot(Math.hypot(tNl.magSeries[0][i], tNl.magSeries[1][i]), tNl.magSeries[2][i]);
            normDev = Math.max(normDev, Math.abs(nn - 1.0));
        }
        require(errSm < 0.01 && normDev < 1e-12, "Nonlinear LLG limit/norm fail " + errSm + " " + normDev);
        checks++;
        sb.append("nlSmallErr=").append(errSm).append(" normDev=").append(normDev).append(' ');

        // Nonlinear periodic shooting
        final double hDrv = 1.5e4;
        MicroMagCoupling sc = ferriteLoop(10e-9, 60.0, fDrive, 0.01, ms, alpha, 2.0e5, gh, vFer, new int[3]);
        sc.setExternalFieldWaveform(0, new MicroMagCoupling.Waveform() {
            public double value(double t) { return hDrv * Math.cos(2 * Math.PI * fDrive * t); }
        }, null, null);
        sc.build();
        MicroMagCoupling.NonlinearPeriodicResult np = sc.solveNonlinearPeriodic(
                fDrive, 128, 120, 1e-8, 5, false, null, new int[]{colL}, 4);
        require(np.converged && np.finalRelDefect < 1e-6, "Periodic shooting failed defect=" + np.finalRelDefect);
        checks++;
        sb.append("shootDefect=").append(np.finalRelDefect).append(' ');

        // Large sparse multi-region solve
        MicroMagCoupling big = ladder(1200, 32);
        big.build();
        double[] bbr = new double[big.stateDim()], bbi = new double[big.stateDim()];
        bbr[0] = 1e-3;
        double worstRes = 0.0;
        for (int k = 0; k < 3; k++) {
            MicroMagCoupling.FreqLinearResult r = big.solveFreqLinearAt(6.8e9 + 0.15e9 * k, bbr, bbi, false);
            worstRes = Math.max(worstRes, r.relResidual);
        }
        require(worstRes < 1e-5, "Large sparse residual too large " + worstRes);
        checks++;
        sb.append("largeN=").append(big.stateDim()).append(" largeRes=").append(worstRes).append(' ');

        // Lossless transmission line analytic input impedance
        double Z0 = 50.0, ZL = 100.0, f0 = 2.0e9, bl = 0.35;
        MicroMagCoupling line = new MicroMagCoupling(2);
        line.addTransmissionLine(1, 2, Z0, bl, f0, 64);
        line.addResistor(2, 0, ZL);
        line.build();
        double[][][] zzl = line.solveImpedanceMatrix(f0, new int[]{1}, true);
        double tb = Math.tan(bl);
        double denR = Z0, denI = ZL * tb, numR = ZL, numI = Z0 * tb;
        double d2 = denR * denR + denI * denI;
        double zinR = Z0 * (numR * denR + numI * denI) / d2;
        double zinI = Z0 * (numI * denR - numR * denI) / d2;
        double lineErr = Math.hypot(zzl[0][0][0] - zinR, zzl[1][0][0] - zinI) / Math.hypot(zinR, zinI);
        require(lineErr < 1e-4, "Transmission line impedance mismatch " + lineErr);
        checks++;
        sb.append("tlZErr=").append(lineErr).append(' ');

        // Parallel frequency sweep equals serial solve
        MicroMagCoupling pc = ladder(200, 8);
        pc.build();
        double[] fs = new double[8];
        double[][] prs = new double[8][], pis = new double[8][];
        for (int k = 0; k < 8; k++) {
            fs[k] = 6.6e9 + 0.1e9 * k;
            prs[k] = new double[pc.stateDim()];
            pis[k] = new double[pc.stateDim()];
            prs[k][0] = 1e-3;
        }
        MicroMagCoupling.FreqLinearResult[] ser = pc.solveFreqLinearSweep(fs, prs, pis, false, 1);
        MicroMagCoupling.FreqLinearResult[] par = pc.solveFreqLinearSweep(fs, prs, pis, false, 4);
        double parDiff = 0.0;
        for (int k = 0; k < 8; k++) {
            parDiff = Math.max(parDiff, relC(par[k].xRe[0], par[k].xIm[0], ser[k].xRe[0], ser[k].xIm[0]));
        }
        require(parDiff < 1e-10, "Parallel sweep differs from serial " + parDiff);
        checks++;
        sb.append("parSweepErr=").append(parDiff).append(' ');

        MicroMagCoupling mc = new MicroMagCoupling(2);
        double l1 = 20e-9, l2 = 40e-9, mMut = 6e-9, rSec = 25.0, fMut = 3.0e9;
        int mc1 = mc.addInductor(1, 0, l1);
        int mc2 = mc.addInductor(2, 0, l2);
        mc.addResistor(2, 0, rSec);
        mc.addMutualInductance(mc1, mc2, mMut);
        mc.build();
        double[][][] zm = mc.solveImpedanceMatrix(fMut, new int[]{1}, true);
        double wm = 2.0 * Math.PI * fMut;
        double denM = rSec * rSec + (wm * l2) * (wm * l2);
        double zinMr = (wm * mMut) * (wm * mMut) * rSec / denM;
        double zinMi = wm * l1 - (wm * mMut) * (wm * mMut) * (wm * l2) / denM;
        double mutErr = Math.hypot(zm[0][0][0] - zinMr, zm[1][0][0] - zinMi)
                / Math.hypot(zinMr, zinMi);
        require(mutErr < 1e-6, "Mutual inductance reflected Z mismatch " + mutErr);
        checks++;
        sb.append("mutZErr=").append(mutErr).append(' ');

        double lenTl = 0.05, rTl = 2.0, lTl = 250e-9, gTl = 1e-3, cTl = 100e-12, zLoad = 75.0, fTl = 2.0e9;
        double[][][] zExact = RlgcTransmissionLine.zParameters(fTl, lenTl, rTl, lTl, gTl, cTl);
        double ze11r = zExact[0][0][0], ze11i = zExact[1][0][0];
        double ze12r = zExact[0][0][1], ze12i = zExact[1][0][1];
        double ze22r = zExact[0][1][1] + zLoad, ze22i = zExact[1][1][1];
        double denLr = zExact[0][1][1] + zLoad, denLi = zExact[1][1][1];
        double dL2 = denLr * denLr + denLi * denLi;
        double numLr = ze12r * ze12r - ze12i * ze12i, numLi = 2.0 * ze12r * ze12i;
        double qLr = (numLr * denLr + numLi * denLi) / dL2, qLi = (numLi * denLr - numLr * denLi) / dL2;
        double zinExactR = ze11r - qLr, zinExactI = ze11i - qLi;
        double err16 = 0.0, err64 = 0.0;
        for (int ns : new int[]{16, 64}) {
            MicroMagCoupling lcTl = new MicroMagCoupling(2);
            lcTl.addLossyTransmissionLine(1, 2, lenTl, rTl, lTl, gTl, cTl, ns);
            lcTl.addResistor(2, 0, zLoad);
            lcTl.build();
            double[][][] zt = lcTl.solveImpedanceMatrix(fTl, new int[]{1}, true);
            double e = Math.hypot(zt[0][0][0] - zinExactR, zt[1][0][0] - zinExactI)
                    / Math.hypot(zinExactR, zinExactI);
            if (ns == 16) err16 = e; else err64 = e;
        }
        require(err64 < 2e-3 && err64 < err16, "RLGC ladder convergence fail " + err16 + " " + err64);
        checks++;
        sb.append("rlgcErr64=").append(err64).append(' ');

        int nIl = 160;
        java.util.Map<Integer, Double>[] rrMap = new java.util.Map[nIl], iiMap = new java.util.Map[nIl];
        double[] xTrue = new double[nIl];
        Random rngI = new Random(77);
        for (int i = 0; i < nIl; i++) {
            rrMap[i] = new java.util.HashMap<>(); iiMap[i] = new java.util.HashMap<>();
            xTrue[i] = rngI.nextDouble() - 0.5;
            rrMap[i].put(i, 30.0 + (i % 7)); iiMap[i].put(i, 5.0);
            for (int d = -3; d <= 3; d++) {
                int j = i + d;
                if (j < 0 || j >= nIl || d == 0) continue;
                rrMap[i].put(j, -2.5 + 0.3 * d);
                iiMap[i].put(j, 0.4 * d);
            }
        }
        ComplexSparseSolver.CsrMatrix arI = ComplexSparseSolver.fromRowMaps(rrMap);
        ComplexSparseSolver.CsrMatrix aiI = ComplexSparseSolver.fromRowMaps(iiMap);
        double[] brI = new double[nIl], biI = new double[nIl];
        for (int i = 0; i < nIl; i++) {
            double sr2 = 0.0, si2 = 0.0;
            for (int j = 0; j < nIl; j++) {
                double xr = rrMap[i].containsKey(j) ? rrMap[i].get(j) : 0.0;
                double xi = iiMap[i].containsKey(j) ? iiMap[i].get(j) : 0.0;
                sr2 += xr * xTrue[j];
                si2 += xi * xTrue[j];
            }
            brI[i] = sr2; biI[i] = si2;
        }
        int[] itIlu = new int[1];
        double[][] xIlu = ComplexSparseSolver.solveCsrComplexIlu0(arI, aiI, brI, biI, 1e-10, 2000, itIlu);
        double numIl = 0.0, denIl = 0.0;
        for (int i = 0; i < nIl; i++) {
            numIl += Math.pow(xIlu[0][i] - xTrue[i], 2) + xIlu[1][i] * xIlu[1][i];
            denIl += xTrue[i] * xTrue[i];
        }
        double errIlu = Math.sqrt(numIl / denIl);
        require(errIlu < 1e-8, "ILU0 complex solve error " + errIlu + " it=" + itIlu[0]);
        checks++;
        sb.append("ilu0Err=").append(errIlu).append(" it=").append(itIlu[0]).append(' ');

        int[] ports = new int[]{1, 5, 10, 20};
        double[][][] zSer = pc.solveImpedanceMatrix(7.1e9, ports, false, 1);
        double[][][] zPar = pc.solveImpedanceMatrix(7.1e9, ports, false, 4);
        double pzDiff = 0.0;
        for (int i = 0; i < ports.length; i++) {
            for (int j = 0; j < ports.length; j++) {
                pzDiff = Math.max(pzDiff, Math.hypot(zSer[0][i][j] - zPar[0][i][j], zSer[1][i][j] - zPar[1][i][j])
                        / Math.max(Math.hypot(zSer[0][i][j], zSer[1][i][j]), 1e-30));
            }
        }
        double[][][] sPar = pc.solveSMatrix(7.1e9, ports, 50.0, false, 4);
        require(pzDiff < 1e-11 && sPar.length == 2 && sPar[0].length == 4, "Parallel port Z/S mismatch " + pzDiff);
        checks++;
        sb.append("parZDiff=").append(pzDiff).append(' ');

        double[][] spR = {{0.1, 0.5}, {0.5, 0.2}}, spI = {{0, 0.05}, {0.05, 0}};
        boolean passOk = MicroMagNetwork.isPassiveS(spR, spI, 1e-9) && MicroMagNetwork.reciprocityError(spR, spI) < 1e-12;
        double[][] spR2 = {{0.2, 1.0}, {1.0, 0.4}};
        boolean nonPassOk = !MicroMagNetwork.isPassiveS(spR2, spI, 1e-9);
        require(passOk && nonPassOk && MicroMagNetwork.maxSingularValueS(spR, spI, 100) < 1.0, "S passivity check fail");
        checks++;
        sb.append("sPassivityOk=1 ");

        // Harmonic balance periodic solver vs long-time transient steady state
        double hbFreq = 7.2e9, hbAlpha = 0.05;
        double[] hbBias = {0.0, 0.0, 2.0e5}, hbEk = {0.0, 0.0, 1.0};
        double[] hbDrive = {0.0, 5.0e3, 0.0, 0.0, 0.0, 0.0};
        HarmonicBalanceSolver.HarmonicBalanceResult hbOut = HarmonicBalanceSolver.solveLlgPeriodic(
                hbFreq, 1.3926e5, 2.21e5, hbAlpha, hbEk, 3.88e4, hbBias, hbDrive, null, 6, 30, 1e-9);
        LlgNonlinear.SteadyState ssRef = LlgNonlinear.simulatePeriodic(
                hbFreq, 1.3926e5, 2.21e5, hbAlpha, hbEk, 3.88e4, hbBias, hbDrive, null, 120, 8, 300, false);
        double[] hbPh = hbOut.fundamentalPhasor6();
        double[] ssPh = {ssRef.c1Re[0], ssRef.c1Re[1], ssRef.c1Re[2], ssRef.c1Im[0], ssRef.c1Im[1], ssRef.c1Im[2]};
        double hbNum = 0.0, hbDen = 0.0;
        for (int i = 0; i < 6; i++) {
            hbNum += (hbPh[i] - ssPh[i]) * (hbPh[i] - ssPh[i]);
            hbDen += ssPh[i] * ssPh[i];
        }
        double hbRelErr = Math.sqrt(hbNum / Math.max(hbDen, 1e-30));
        require(hbOut.converged && hbRelErr < 1e-5, "Harmonic balance vs transient mismatch " + hbRelErr);
        checks++;
        sb.append("hbVsTransErr=").append(hbRelErr).append(' ');

        // Multiport synthesis: Chebyshev g values and ladder loss, Schur reduction, S renormalization
        MultiportSynthesis.Ladder ch5 = MultiportSynthesis.chebyshevLowpassLadder(5, 0.5, 50.0, 1.0e9, true);
        double[] chG = MultiportSynthesis.chebyshevLowpassG(5, 0.5);
        double gRef0 = 1.705826, gMaxDiff = Math.abs(chG[0] - gRef0);
        double gMid = MultiportSynthesis.chebyshevLowpassG(5, 0.5)[2];
        gMaxDiff = Math.max(gMaxDiff, Math.abs(gMid - 2.540938));
        double passLoss = ch5.insertionLossDb(0.4e9);
        double edgeLoss = ch5.insertionLossDb(1.0e9);
        double stopLoss = ch5.insertionLossDb(2.0e9);
        double[][] yTest = {{0.11, 0.0, 0.0, -0.1}, {0.0, 0.0566666667, 0.0, -0.05},
                {0.0, 0.0, 0.0373333333, -0.0333333333}, {-0.1, -0.05, -0.0333333333, 0.1833333333}};
        double[][][] yRed = MultiportSynthesis.reduceY(yTest, new double[4][4], new int[]{0, 1, 2});
        double yErr = 0.0;
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
            double expY = yTest[i][j] - yTest[i][3] * yTest[3][j] / yTest[3][3];
            yErr = Math.max(yErr, Math.abs(yRed[0][i][j] - expY));
        }
        double[][] sOrigR = {{0.2, 0.5}, {0.5, 0.1}}, sOrigI = {{0.05, -0.1}, {0.1, 0.03}};
        double[][][] sRen = MultiportSynthesis.renormalizeS(sOrigR, sOrigI, new double[]{50, 50}, new double[]{25, 75});
        double[][][] sBack = MultiportSynthesis.renormalizeS(sRen[0], sRen[1], new double[]{25, 75}, new double[]{50, 50});
        double renErr = 0.0;
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
            renErr = Math.max(renErr, Math.hypot(sBack[0][i][j] - sOrigR[i][j], sBack[1][i][j] - sOrigI[i][j]));
        }
        double zRedTest = MultiportSynthesis.reduceZ(new double[][]{{2, 1}, {1, 4}}, new double[][]{{0, 0}, {0, 0}}, new int[]{0})[0][0][0];
        require(gMaxDiff < 1e-4 && passLoss >= 0.0 && passLoss <= 0.501 && Math.abs(edgeLoss - 0.5) < 1e-3
                && stopLoss > 40.0 && yErr < 1e-9 && renErr < 1e-12 && Math.abs(zRedTest - 1.75) < 1e-12,
                "Multiport synthesis failed: gDiff=" + gMaxDiff + " edge=" + edgeLoss + " stop=" + stopLoss);
        checks++;
        sb.append("multiportSynthOk=1 ");

        // Spin diffusion 1D exact analytic solution and linearity cross-check
        double dsS = 1e-3, tauS = 1e-9, thS = 2.0e-6, qL = 3e6;
        double lamS = SemiconductorMagneticCoupling.spinDiffusionLength(dsS, tauS);
        double[] muNum = SemiconductorMagneticCoupling.solveSteadySpinAccumulation1D(dsS, tauS, thS, qL, 0.0, 201);
        double muAn0 = SemiconductorMagneticCoupling.analyticSteadySpinAccumulation(0.0, dsS, tauS, thS, qL, 0.0);
        double sdErr = 0.0, sdScale = Math.abs(muAn0);
        for (int i = 0; i < muNum.length; i++) {
            double x = i * thS / (muNum.length - 1);
            double an = SemiconductorMagneticCoupling.analyticSteadySpinAccumulation(x, dsS, tauS, thS, qL, 0.0);
            sdErr = Math.max(sdErr, Math.abs(muNum[i] - an) / Math.max(sdScale, 1e-30));
        }
        double muCothExpected = (qL * lamS / dsS) / Math.tanh(thS / lamS);
        require(Math.abs(lamS - 1e-6) < 1e-15 && Math.abs(muAn0 - muCothExpected) < 1e-9 * Math.abs(muCothExpected)
                && sdErr < 2e-4, "1D spin accumulation analytic mismatch " + sdErr);
        checks++;
        sb.append("spinDiff1DErr=").append(sdErr).append(' ');

        // Spin Hall polarization, ISHE, GMR, TMR, AMR analytic formulas
        double[] sp = SemiconductorMagneticCoupling.spinHallPolarization(new double[]{1e11, 0, 0}, new double[]{0, 0, 1}, 1e11);
        double vIshe = SemiconductorMagneticCoupling.inverseSpinHallVoltage(1e6, 0.1, 2e-7, 1e-3, 1e-8);
        double tmrVal = SemiconductorMagneticCoupling.juliereTmr(0.5, 0.5);
        double gmrVal = SemiconductorMagneticCoupling.gmrRatio(1.0, 3.0);
        double rP0 = SemiconductorMagneticCoupling.mtjResistance(100.0, 200.0, 1.0);
        double rAp0 = SemiconductorMagneticCoupling.mtjResistance(100.0, 200.0, -1.0);
        double amrP = SemiconductorMagneticCoupling.amrResistivity(1e-7, 0.05, new double[]{1, 0, 0}, new double[]{1, 0, 0});
        require(Math.abs(sp[0]) < 1e-12 && Math.abs(sp[1] - 1.0) < 1e-12 && Math.abs(sp[2]) < 1e-12,
                "spin hall polarization direction fail");
        require(Math.abs(vIshe - 0.1 * 2e-7 * (1e-3 / 1e-8) * 1e6) < 1e-9
                && Math.abs(tmrVal - 2.0 / 3.0) < 1e-14 && Math.abs(gmrVal - 1.0 / 3.0) < 1e-14
                && Math.abs(rP0 - 100.0) < 1e-12 && Math.abs(rAp0 - 200.0) < 1e-12
                && Math.abs(amrP - 1.05e-7) < 1e-20, "magnetoresistance formula fail");
        checks++;
        sb.append("mrFormulasOk=1 ");

        // Bidirectional magnetoresistive spin loop: unit norm and magnetization-dependent current response
        double[][] traj = SemiconductorMagneticCoupling.simulateMagnetoresistiveSpinLoop(
                0.02, 10.0, 100.0, 180.0, new double[]{1, 0, 0}, new double[]{0, 1, 0}, new double[]{0, 0, 1},
                1e-12, 2e4, 1e11, new double[]{0, 0, 5e4}, 1.3926e5, new double[]{1, 0, 0}, 2e4,
                2.21e5, 0.02, 2e-13, 2000, 100, new double[]{0.0, 0.9, Math.sqrt(1 - 0.81)});
        double normMaxDev = 0.0, curMin = Double.MAX_VALUE, curMax = -Double.MAX_VALUE;
        for (int i = 0; i < traj.length; i++) {
            double nrm = Math.sqrt(traj[i][1] * traj[i][1] + traj[i][2] * traj[i][2] + traj[i][3] * traj[i][3]);
            normMaxDev = Math.max(normMaxDev, Math.abs(nrm - 1.0));
            curMin = Math.min(curMin, traj[i][4]);
            curMax = Math.max(curMax, traj[i][4]);
        }
        double[][] ohm = SemiconductorMagneticCoupling.simulateMagnetoresistiveSpinLoop(
                0.02, 10.0, 100.0, 100.0, new double[]{1, 0, 0}, new double[]{0, 1, 0}, new double[]{0, 0, 1},
                1e-12, 0.0, 1e11, new double[]{0, 0, 5e4}, 1.3926e5, new double[]{1, 0, 0}, 2e4,
                2.21e5, 0.02, 2e-13, 200, 100, new double[]{1, 0, 0});
        double ohmSpread = 0.0;
        for (int i = 1; i < ohm.length; i++) ohmSpread = Math.max(ohmSpread, Math.abs(ohm[i][4] - 0.02 / 110.0));
        require(normMaxDev < 1e-9 && (curMax - curMin) > 1e-8 && ohmSpread < 1e-15,
                "coupled magnetoresistive spin loop fail norm=" + normMaxDev + " dI=" + (curMax - curMin) + " ohm=" + ohmSpread);
        checks++;
        sb.append("mrSpinLoopOk=1 ");

        String vj = JarInfo.versionInfoJson();
        require(vj.contains("\"bundle_version\"") && JarInfo.physicsInterfaceIds().length == 7 && JarInfo.engineClassNames().length == 14, "JarInfo metadata fail");
        checks++;
        sb.append("checks=").append(checks).append(" wallS=")
                .append(String.format(java.util.Locale.US, "%.2f", (System.nanoTime() - t0) / 1e9));
        return sb.toString().trim();
    }

    public static void main(String[] args) {
        System.out.println(runAll());
    }
}
