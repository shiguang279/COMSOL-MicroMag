package com.micromag;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Large-scale MNA microwave circuit bidirectionally coupled to multiple independent LLG magnetization regions.
 * All interfaces are plain Java arrays so they can be called from COMSOL methods or standalone JVM tests.
 * Units: H A/m, M A/m, Ms A/m, gamma m/(A*s), time s, freq Hz, R ohm, L H, C F, flux Wb, EMF V.
 * Phasor convention: x(t) = Re(X * exp(i*omega*t)), complex frequency MNA uses s = i*omega.
 */
public class MicroMagCoupling {

    public static final double MU0 = 4.0e-7 * Math.PI;
    public static final double GAMMA_DEFAULT = 2.21e5;

    public interface Waveform {
        double value(double t);
    }

    private static final class VSource {
        int row;
        int nodePos, nodeNeg;
        Waveform wave;
        VSource(int row, int np, int nm, Waveform w) { this.row = row; this.nodePos = np; this.nodeNeg = nm; this.wave = w; }
    }

    private static final class ISource {
        int fromNode, toNode;
        Waveform wave;
        ISource(int fromNode, int toNode, Waveform w) { this.fromNode = fromNode; this.toNode = toNode; this.wave = w; }
    }

    private static final class FieldCoupling {
        int ferIdx, mnaCol;
        double hxPer, hyPer, hzPer;
        FieldCoupling(int f, int c, double hx, double hy, double hz) {
            ferIdx = f; mnaCol = c; hxPer = hx; hyPer = hy; hzPer = hz;
        }
    }

    private static final class EmfCoupling {
        int ferIdx, inductorRow;
        double phiPerMx, phiPerMy, phiPerMz;
        EmfCoupling(int f, int row, double phiX, double phiY, double phiZ) {
            ferIdx = f; inductorRow = row; phiPerMx = phiX; phiPerMy = phiY; phiPerMz = phiZ;
        }
    }

    private static final class Region {
        double ms, gamma, alpha, kAnis;
        double[] hBias, m0, eK;
        double[][] nDemag;
        Region(double ms, double g, double al, double[] hb, double[] m0, double[] ek, double ka, double[][] nd) {
            this.ms = ms; this.gamma = g; this.alpha = al;
            this.hBias = hb == null ? new double[3] : hb.clone();
            this.m0 = unit3(m0);
            this.eK = ek == null ? new double[]{0, 0, 1} : unit3(ek);
            this.kAnis = ka;
            this.nDemag = nd;
        }
    }

    private final int nNodesGroundExcluded;
    private int nX;
    private final List<double[]> eTrips = new ArrayList<>();
    private final List<double[]> rTrips = new ArrayList<>();
    private final List<VSource> vSources = new ArrayList<>();
    private final List<ISource> iSources = new ArrayList<>();
    private final List<Region> regions = new ArrayList<>();
    private final List<FieldCoupling> fieldCoups = new ArrayList<>();
    private final List<EmfCoupling> emfCoups = new ArrayList<>();
    private final Map<Integer, Waveform[]> extHWaves = new java.util.HashMap<>();
    private final Map<Integer, Integer> internalNodeRows = new HashMap<>();
    private int nextInternalNode = -1;
    private int[] inductorCols = new int[0];

    private boolean built = false;
    private int nFer;
    private ComplexSparseSolver.CsrMatrix matE, matR;
    private double[][] linJm, linJhTangent;
    private boolean linPrecompDone = false;

    public MicroMagCoupling(int nNonGroundNodes) {
        if (nNonGroundNodes < 1) throw new IllegalArgumentException("nNonGroundNodes must be >= 1");
        this.nNodesGroundExcluded = nNonGroundNodes;
        this.nX = nNonGroundNodes;
    }

    public int nodeCount() { return nNodesGroundExcluded; }
    public int stateDim() { return nX; }
    public int regionCount() { return regions.size(); }

    public int inductorVarColumn(int inductorIndex) {
        return inductorCols[inductorIndex];
    }

    private int allocRow() {
        checkNotBuilt();
        return nX++;
    }

    private void checkNotBuilt() {
        if (built) throw new IllegalStateException("Model already built");
    }

    private int nodeRow(int node) {
        if (node == 0) return -1;
        if (node >= 1 && node <= nNodesGroundExcluded) return node - 1;
        Integer r = internalNodeRows.get(node);
        if (r != null) return r.intValue();
        throw new IllegalArgumentException("Invalid node index " + node);
    }

    private int allocInternalNode() {
        checkNotBuilt();
        int id = nextInternalNode--;
        internalNodeRows.put(Integer.valueOf(id), Integer.valueOf(allocRow()));
        return id;
    }

    private void addTrip(List<double[]> list, int r, int c, double v) {
        if (r >= 0 && c >= 0 && v != 0.0) list.add(new double[]{r, c, v});
    }

    public void addResistor(int a, int b, double rOhm) {
        checkNotBuilt();
        if (rOhm <= 0) throw new IllegalArgumentException("Resistor value must be positive");
        double g = 1.0 / rOhm;
        int ma = nodeRow(a), mb = nodeRow(b);
        addTrip(rTrips, ma, ma, -g);
        addTrip(rTrips, ma, mb, g);
        addTrip(rTrips, mb, ma, g);
        addTrip(rTrips, mb, mb, -g);
    }

    public void addCapacitor(int a, int b, double cFarad) {
        checkNotBuilt();
        if (cFarad < 0) throw new IllegalArgumentException("Capacitor value must be non-negative");
        int ma = nodeRow(a), mb = nodeRow(b);
        addTrip(eTrips, ma, ma, cFarad);
        addTrip(eTrips, ma, mb, -cFarad);
        addTrip(eTrips, mb, ma, -cFarad);
        addTrip(eTrips, mb, mb, cFarad);
    }

    /** Adds inductor branch with current i_L flowing from a to b; returns MNA variable column index of i_L. */
    public int addInductor(int a, int b, double lHenry) {
        checkNotBuilt();
        if (lHenry <= 0) throw new IllegalArgumentException("Inductor value must be positive");
        int col = allocRow();
        int ma = nodeRow(a), mb = nodeRow(b);
        addTrip(eTrips, col, col, lHenry);
        addTrip(rTrips, col, ma, 1.0);
        addTrip(rTrips, col, mb, -1.0);
        addTrip(rTrips, ma, col, -1.0);
        addTrip(rTrips, mb, col, 1.0);
        int idx = inductorCols.length;
        int[] grown = Arrays.copyOf(inductorCols, idx + 1);
        grown[idx] = col;
        inductorCols = grown;
        return col;
    }

    /**
     * Adds a lossless transmission line between nodes a and b as a symmetric LC ladder.
     * phaseRad is electrical length beta*l (radians) at refFreqHz; z0Ohm is characteristic impedance (ohm).
     * Internal shunt nodes are allocated internally and never exposed as user port nodes.
     */
    public void addTransmissionLine(int a, int b, double z0Ohm, double phaseRad, double refFreqHz, int nSections) {
        checkNotBuilt();
        if (z0Ohm <= 0.0 || phaseRad <= 0.0 || refFreqHz <= 0.0) {
            throw new IllegalArgumentException("Transmission line parameters must be positive");
        }
        if (nSections < 2) throw new IllegalArgumentException("nSections must be >= 2");
        nodeRow(a);
        nodeRow(b);
        double tau = phaseRad / (2.0 * Math.PI * refFreqHz);
        double lTot = z0Ohm * tau;
        double cTot = tau / z0Ohm;
        double lSeg = lTot / nSections;
        double cSeg = cTot / nSections;
        int[] nodes = new int[nSections + 1];
        nodes[0] = a;
        for (int s = 1; s < nSections; s++) nodes[s] = allocInternalNode();
        nodes[nSections] = b;
        for (int s = 0; s < nSections; s++) {
            addInductor(nodes[s], nodes[s + 1], lSeg);
        }
        addCapacitor(a, 0, 0.5 * cSeg);
        for (int s = 1; s < nSections; s++) {
            addCapacitor(nodes[s], 0, cSeg);
        }
        addCapacitor(b, 0, 0.5 * cSeg);
    }

    public int addVoltageSource(int nodePos, int nodeNeg, Waveform wave) {
        checkNotBuilt();
        int row = allocRow();
        int mp = nodeRow(nodePos), mn = nodeRow(nodeNeg);
        addTrip(rTrips, row, mp, -1.0);
        addTrip(rTrips, row, mn, 1.0);
        addTrip(rTrips, mp, row, -1.0);
        addTrip(rTrips, mn, row, 1.0);
        vSources.add(new VSource(row, mp, mn, wave));
        return vSources.size() - 1;
    }

    /** Injects current I(t) from fromNode (may be 0 ground) into toNode. */
    public void addCurrentSource(int fromNode, int toNode, Waveform wave) {
        checkNotBuilt();
        nodeRow(fromNode);
        nodeRow(toNode);
        iSources.add(new ISource(fromNode, toNode, wave));
    }

    public int addAcVoltageSource(int nodePos, int nodeNeg, double dcV, double ampCos, double phaseRad, double freqHz) {
        checkNotBuilt();
        final double w = 2.0 * Math.PI * freqHz;
        int idx = addVoltageSource(nodePos, nodeNeg, new Waveform() {
            public double value(double t) { return dcV + ampCos * Math.cos(w * t + phaseRad); }
        });
        acVsrcMeta.add(new double[]{freqHz, ampCos, phaseRad, vSources.get(idx).row});
        return idx;
    }

    public int addAcCurrentSource(int fromNode, int toNode, double dcA, double ampCos, double phaseRad, double freqHz) {
        checkNotBuilt();
        final double w = 2.0 * Math.PI * freqHz;
        int before = iSources.size();
        addCurrentSource(fromNode, toNode, new Waveform() {
            public double value(double t) { return dcA + ampCos * Math.cos(w * t + phaseRad); }
        });
        int rowKey = -1 - (iSources.size() - 1);
        acIsrcMeta.put(iSources.size() - 1, new double[]{freqHz, ampCos, phaseRad});
        return before;
    }

    private final List<double[]> acVsrcMeta = new ArrayList<>();
    private final Map<Integer, double[]> acIsrcMeta = new HashMap<>();

    /** Phasor source vector B for harmonic freqHz from sources whose excitation frequency matches freqHz (others zero). */
    public void fillFreqSourcePhasor(double freqHz, double[] bRe, double[] bIm) {
        build();
        Arrays.fill(bRe, 0.0);
        Arrays.fill(bIm, 0.0);
        for (double[] m : acVsrcMeta) {
            if (Math.abs(m[0] - freqHz) <= 1e-9 * freqHz) {
                bRe[(int) m[3]] += m[1] * Math.cos(m[2]);
                bIm[(int) m[3]] += m[1] * Math.sin(m[2]);
            }
        }
        for (Map.Entry<Integer, double[]> e : acIsrcMeta.entrySet()) {
            double[] m = e.getValue();
            if (Math.abs(m[0] - freqHz) <= 1e-9 * freqHz) {
                ISource is = iSources.get(e.getKey());
                double pr = m[1] * Math.cos(m[2]), pi = m[1] * Math.sin(m[2]);
                int mt = is.toNode - 1, mf = is.fromNode - 1;
                if (mt >= 0) { bRe[mt] += pr; bIm[mt] += pi; }
                if (mf >= 0) { bRe[mf] -= pr; bIm[mf] -= pi; }
            }
        }
    }

    /** Registers independent LLG magnetization region; returns region index. */
    public int addFerriteRegion(double msAperM, double gamma, double alpha, double[] hBias, double[] m0,
                                double[] eK, double kAnisFieldAperM, double[][] nDemag) {
        checkNotBuilt();
        Region r = new Region(msAperM, gamma, alpha, hBias, m0, eK, kAnisFieldAperM, nDemag);
        regions.add(r);
        return regions.size() - 1;
    }

    /** Maps MNA variable x[col] (e.g. inductor branch current) to microwave H field vector at ferrite region. */
    public void addFieldFromNetwork(int ferIdx, int mnaCol, double hxPerUnit, double hyPerUnit, double hzPerUnit) {
        checkNotBuilt();
        if (ferIdx < 0 || ferIdx >= regions.size()) throw new IllegalArgumentException("Invalid region " + ferIdx);
        fieldCoups.add(new FieldCoupling(ferIdx, mnaCol, hxPerUnit, hyPerUnit, hzPerUnit));
    }

    /** Maps magnetization M_r (A/m) to flux linkage in inductor (whose variable row is inductorRow); EMF = -dPhi_m/dt. */
    public void addEmfFromMagnetization(int ferIdx, int inductorVarRow, double phiPerMx, double phiPerMy, double phiPerMz) {
        checkNotBuilt();
        if (ferIdx < 0 || ferIdx >= regions.size()) throw new IllegalArgumentException("Invalid region " + ferIdx);
        emfCoups.add(new EmfCoupling(ferIdx, inductorVarRow, phiPerMx, phiPerMy, phiPerMz));
    }

    /** Additional direct external AC field drive on region as time waveform (A/m vector), superposed onto circuit-induced field. */
    public void setExternalFieldWaveform(int ferIdx, Waveform wx, Waveform wy, Waveform wz) {
        checkNotBuilt();
        extHWaves.put(ferIdx, new Waveform[]{wx, wy, wz});
    }

    public void build() {
        if (built) return;
        nFer = regions.size();
        matE = ComplexSparseSolver.combineSparseTriples(nX, colOf(eTrips, 0), colOf(eTrips, 1), colOfDouble(eTrips, 2));
        matR = ComplexSparseSolver.combineSparseTriples(nX, colOf(rTrips, 0), colOf(rTrips, 1), colOfDouble(rTrips, 2));
        precomputeLinearLlg();
        built = true;
    }

    private static int[] colOf(List<double[]> tr, int k) {
        int[] out = new int[tr.size()];
        for (int i = 0; i < tr.size(); i++) out[i] = (int) tr.get(i)[k];
        return out;
    }

    private static double[] colOfDouble(List<double[]> tr, int k) {
        double[] out = new double[tr.size()];
        for (int i = 0; i < tr.size(); i++) out[i] = tr.get(i)[k];
        return out;
    }

    private static double dot3(double[] a, double[] b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

    private static double[] unit3(double[] v) {
        double n = Math.sqrt(dot3(v, v));
        if (n <= 0) throw new IllegalArgumentException("Zero vector");
        return new double[]{v[0] / n, v[1] / n, v[2] / n};
    }

    private static double[] cross3(double[] a, double[] b) {
        return new double[]{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    private static double[] tangentBasis(double[] m0) {
        double[] ax = Math.abs(m0[0]) < 0.9 ? new double[]{1, 0, 0} : new double[]{0, 1, 0};
        double[] e1 = unit3(new double[]{ax[0] - dot3(m0, ax) * m0[0], ax[1] - dot3(m0, ax) * m0[1], ax[2] - dot3(m0, ax) * m0[2]});
        double[] e2 = cross3(m0, e1);
        return new double[]{e1[0], e1[1], e1[2], e2[0], e2[1], e2[2]};
    }

    /** Linearized LLG about equilibrium m0: dm_dt = Jm*dm + Jh*hWave projected onto tangent plane. */
    private double[] llgRhsLinear(int r, double[] dmVec, double[] hWave) {
        double[] dm = dmVec, h = hWave;
        double[] out = new double[3];
        for (int i = 0; i < 3; i++) {
            double s = 0.0;
            for (int j = 0; j < 3; j++) s += linJm[r][i * 3 + j] * dm[j] + linJhTangent[r][i * 3 + j] * h[j];
            out[i] = s;
        }
        return out;
    }

    private void precomputeLinearLlg() {
        linJm = new double[nFer][9];
        linJhTangent = new double[nFer][9];
        for (int r = 0; r < nFer; r++) {
            Region rg = regions.get(r);
            double epsM = 1e-6, epsH = 1.0;
            double[] mBase = unit3(rg.m0);
            for (int j = 0; j < 3; j++) {
                double[] mp = mBase.clone(), mm = mBase.clone();
                mp[j] += epsM; mm[j] -= epsM;
                double[] fp = LlgNonlinear.dmDt(mp, rg.hBias, new double[3], rg.eK, rg.kAnis, rg.ms, rg.nDemag, null, rg.gamma, rg.alpha);
                double[] fm = LlgNonlinear.dmDt(mm, rg.hBias, new double[3], rg.eK, rg.kAnis, rg.ms, rg.nDemag, null, rg.gamma, rg.alpha);
                for (int i = 0; i < 3; i++) linJm[r][i * 3 + j] = (fp[i] - fm[i]) / (2 * epsM);
            }
            for (int j = 0; j < 3; j++) {
                double[] hp = new double[3], hm = new double[3];
                hp[j] = epsH; hm[j] = -epsH;
                double[] fp = LlgNonlinear.dmDt(mBase, rg.hBias, hp, rg.eK, rg.kAnis, rg.ms, rg.nDemag, null, rg.gamma, rg.alpha);
                double[] fm = LlgNonlinear.dmDt(mBase, rg.hBias, hm, rg.eK, rg.kAnis, rg.ms, rg.nDemag, null, rg.gamma, rg.alpha);
                for (int i = 0; i < 3; i++) linJhTangent[r][i * 3 + j] = (fp[i] - fm[i]) / (2 * epsH);
            }
        }
        linPrecompDone = true;
    }

    // ---------------- Time-domain coupled solver ----------------

    public static class TimeConfig {
        public double dt;
        public boolean linearized;
        public int maxPicard = 10;
        public double tolPicard = 1e-10;
        public TimeConfig(double dt, boolean linearized) { this.dt = dt; this.linearized = linearized; }
    }

    public interface StepObserver {
        void onSample(double t, double[] x, double[] mState);
    }

    public static class TimeResult {
        public double[] timesS;
        public double[][] probeSeries;
        public double[][] magSeries;
        public double meanPicardIters;
        public double maxPicardRelDelta;
        public int nSteps;
    }

    private double cachedDt = Double.NaN;
    private ComplexSparseSolver.CsrMatrix matTrap, matEPlus;

    private void prepareStepMatrices(double dt) {
        if (!Double.isNaN(cachedDt) && Math.abs(cachedDt - dt) <= 1e-15 * dt) return;
        matTrap = ComplexSparseSolver.scaleAndSum(matE, 1.0, matR, -0.5 * dt);
        matEPlus = ComplexSparseSolver.scaleAndSum(matE, 1.0, matR, 0.5 * dt);
        cachedDt = dt;
    }

    private double[] externalVoltageVector(double t, int dim) {
        double[] b = new double[dim];
        for (VSource vs : vSources) b[vs.row] += vs.wave.value(t);
        for (ISource is : iSources) {
            double val = is.wave.value(t);
            int mf = is.fromNode - 1, mt = is.toNode - 1;
            if (mf >= 0) b[mf] -= val;
            if (mt >= 0) b[mt] += val;
        }
        return b;
    }

    private double[] regionHFromNetwork(double[] x, double t, int r) {
        double[] h = new double[3];
        for (FieldCoupling fc : fieldCoups) {
            if (fc.ferIdx != r) continue;
            h[0] += fc.hxPer * x[fc.mnaCol];
            h[1] += fc.hyPer * x[fc.mnaCol];
            h[2] += fc.hzPer * x[fc.mnaCol];
        }
        Waveform[] ew = extHWaves.get(r);
        if (ew != null) {
            if (ew[0] != null) h[0] += ew[0].value(t);
            if (ew[1] != null) h[1] += ew[1].value(t);
            if (ew[2] != null) h[2] += ew[2].value(t);
        }
        return h;
    }

    private double[][] regionHAll(double[] x, double t) {
        double[][] h = new double[nFer][3];
        for (int r = 0; r < nFer; r++) h[r] = regionHFromNetwork(x, t, r);
        return h;
    }

    private double[] projectTangent(int r, double[] v) {
        Region rg = regions.get(r);
        double d = dot3(v, rg.m0);
        return new double[]{v[0] - d * rg.m0[0], v[1] - d * rg.m0[1], v[2] - d * rg.m0[2]};
    }

    private double[] tangentLinearRhs(int r, double[] dm, double[] hWave) {
        double[] raw = llgRhsLinear(r, dm, hWave);
        return projectTangent(r, raw);
    }

    private double[] nonlinearLlgStep(int r, double[] mIn, double t0, double dt, double[] hWave0, double[] hWave1) {
        Region rg = regions.get(r);
        LlgNonlinear.FieldSampler sampler = new LlgNonlinear.FieldSampler() {
            public double[] value(double tt) {
                double s = (dt > 0) ? (tt - t0) / dt : 1.0;
                if (s < 0.0) s = 0.0;
                if (s > 1.0) s = 1.0;
                return new double[]{hWave0[0] + s * (hWave1[0] - hWave0[0]),
                                    hWave0[1] + s * (hWave1[1] - hWave0[1]),
                                    hWave0[2] + s * (hWave1[2] - hWave0[2])};
            }
        };
        return LlgNonlinear.trapezoidalStep(mIn, t0, dt, sampler, rg.hBias, rg.eK, rg.kAnis, rg.ms, rg.nDemag,
                                            rg.gamma, rg.alpha, 40, 1e-11, null);
    }

    private double[] linearLlgDmDt(int r, double[] dm, double[] hWave0) {
        return tangentLinearRhs(r, dm, hWave0);
    }

    private double[] linearLlgNextDm(int r, double[] dm0, double dt, double[] h0, double[] h1) {
        double[][] jm = new double[3][3];
        for (int col = 0; col < 3; col++) {
            double[] colv = {linJm[r][col], linJm[r][3 + col], linJm[r][6 + col]};
            double[] proj = projectTangent(r, colv);
            for (int i = 0; i < 3; i++) jm[i][col] = proj[i];
        }
        double[][] a = new double[3][3];
        double[] rhs = new double[3];
        for (int i = 0; i < 3; i++) {
            rhs[i] = 0.0;
            for (int j = 0; j < 3; j++) {
                a[i][j] = (i == j ? 1.0 : 0.0) - 0.5 * dt * jm[i][j];
                rhs[i] += ((i == j ? 1.0 : 0.0) + 0.5 * dt * jm[i][j]) * dm0[j];
            }
            double jhRhs = 0.0;
            for (int k = 0; k < 3; k++) jhRhs += linJhTangent[r][i * 3 + k] * (h0[k] + h1[k]);
            rhs[i] += 0.5 * dt * jhRhs;
        }
        double[] out = ComplexSparseSolver.solveDenseReal(a, rhs);
        return projectTangent(r, out);
    }

    private double[] linearDmDtAt(int r, double[] dm, double[] hWave) {
        return tangentLinearRhs(r, dm, hWave);
    }

    private double[] computeEmfRhs(double[] dmDirDtOrDmDt) {
        // For linear mode pass d(delta_m)/dt (direction derivative); multiply Ms inside for physical dM/dt
        double[] bEmf = new double[nX];
        for (EmfCoupling ec : emfCoups) {
            Region rg = regions.get(ec.ferIdx);
            int o = 3 * ec.ferIdx;
            double mx = dmDirDtOrDmDt[o], my = dmDirDtOrDmDt[o + 1], mz = dmDirDtOrDmDt[o + 2];
            double dPhi = rg.ms * (ec.phiPerMx * mx + ec.phiPerMy * my + ec.phiPerMz * mz);
            bEmf[ec.inductorRow] += -dPhi;
        }
        return bEmf;
    }

    /** Integrates coupled system from current initial arrays in place for nSteps steps. */
    public double[] integrateChunk(TimeConfig cfg, double tStart, int nSteps, double[] x, double[] mState,
                                   int[] picardStatOut, StepObserver observer, int sampleEvery) {
        build();
        prepareStepMatrices(cfg.dt);
        if (mState.length != 3 * nFer) throw new IllegalArgumentException("mState length must be 3*nRegions");
        if (x.length != nX) throw new IllegalArgumentException("x length must equal stateDim()");
        double dt = cfg.dt;
        for (int r = 0; r < nFer; r++) {
            if (cfg.linearized) {
                double[] pr = projectTangent(r, new double[]{mState[3 * r], mState[3 * r + 1], mState[3 * r + 2]});
                mState[3 * r] = pr[0]; mState[3 * r + 1] = pr[1]; mState[3 * r + 2] = pr[2];
            }
        }
        long picardSum = 0;
        double maxRelDelta = 0.0;
        double[] rhs = new double[nX];
        double[] bN = externalVoltageVector(tStart, nX);
        for (int step = 0; step < nSteps; step++) {
            double t0 = tStart + step * dt;
            double t1 = t0 + dt;
            double[] b1 = externalVoltageVector(t1, nX);
            double[] exBase = matEPlus.mv(x);
            double[] rhsBase = new double[nX];
            for (int i = 0; i < nX; i++) rhsBase[i] = exBase[i] + 0.5 * dt * (bN[i] + b1[i]);

            double[][] hN = regionHAll(x, t0);
            double[] dmDtN = new double[3 * nFer];
            for (int r = 0; r < nFer; r++) {
                double[] mVec = {mState[3 * r], mState[3 * r + 1], mState[3 * r + 2]};
                double[] d = cfg.linearized ? linearDmDtAt(r, mVec, hN[r])
                        : LlgNonlinear.dmDt(mVec, regions.get(r).hBias, hN[r], regions.get(r).eK, regions.get(r).kAnis,
                                           regions.get(r).ms, regions.get(r).nDemag, null, regions.get(r).gamma, regions.get(r).alpha);
                dmDtN[3 * r] = d[0]; dmDtN[3 * r + 1] = d[1]; dmDtN[3 * r + 2] = d[2];
            }
            double[] bEmfN = computeEmfRhs(dmDtN);

            double[] xPrevIt = x.clone();
            double[] mPrevIt = mState.clone();
            double[] xSol = x.clone();
            double[] mNext = mState.clone();
            int usedIt = 0;
            double relDelta = 0.0;
            for (int it = 1; it <= cfg.maxPicard; it++) {
                usedIt = it;
                double[][] hGuess = regionHAll(xPrevIt, t1);
                double[] dmDtGuess1 = new double[3 * nFer];
                double[] mCand = new double[3 * nFer];
                for (int r = 0; r < nFer; r++) {
                    double[] mStartVec = {mState[3 * r], mState[3 * r + 1], mState[3 * r + 2]};
                    if (cfg.linearized) {
                        double[] mn = linearLlgNextDm(r, mStartVec, dt, hN[r], hGuess[r]);
                        mCand[3 * r] = mn[0]; mCand[3 * r + 1] = mn[1]; mCand[3 * r + 2] = mn[2];
                        double[] d1 = linearDmDtAt(r, mn, hGuess[r]);
                        dmDtGuess1[3 * r] = d1[0]; dmDtGuess1[3 * r + 1] = d1[1]; dmDtGuess1[3 * r + 2] = d1[2];
                    } else {
                        double[] mn = nonlinearLlgStep(r, mStartVec, t0, dt, hN[r], hGuess[r]);
                        mCand[3 * r] = mn[0]; mCand[3 * r + 1] = mn[1]; mCand[3 * r + 2] = mn[2];
                        double[] d1 = LlgNonlinear.dmDt(mn, regions.get(r).hBias, hGuess[r], regions.get(r).eK,
                                regions.get(r).kAnis, regions.get(r).ms, regions.get(r).nDemag, null,
                                regions.get(r).gamma, regions.get(r).alpha);
                        dmDtGuess1[3 * r] = d1[0]; dmDtGuess1[3 * r + 1] = d1[1]; dmDtGuess1[3 * r + 2] = d1[2];
                    }
                }
                double[] bEmf1 = computeEmfRhs(dmDtGuess1);
                for (int i = 0; i < nX; i++) rhs[i] = rhsBase[i] + 0.5 * dt * (bEmfN[i] + bEmf1[i]);
                xSol = ComplexSparseSolver.solveCsrReal(matTrap, rhs, 1e-12);

                double maxDx = 0.0, maxXm = 1e-30;
                for (int i = 0; i < nX; i++) { maxDx = Math.max(maxDx, Math.abs(xSol[i] - xPrevIt[i])); maxXm = Math.max(maxXm, Math.abs(xSol[i])); }
                double maxDm = 0.0;
                for (int i = 0; i < 3 * nFer; i++) { maxDm = Math.max(maxDm, Math.abs(mCand[i] - mPrevIt[i])); maxXm = Math.max(maxXm, Math.abs(mCand[i])); }
                relDelta = Math.max(maxDx, maxDm) / Math.max(maxXm, 1e-30);
                xPrevIt = xSol.clone();
                mPrevIt = mCand.clone();
                mNext = mCand;
                if (relDelta < cfg.tolPicard) break;
            }
            System.arraycopy(xSol, 0, x, 0, nX);
            System.arraycopy(mNext, 0, mState, 0, 3 * nFer);
            bN = b1;
            picardSum += usedIt;
            maxRelDelta = Math.max(maxRelDelta, relDelta);
            if (observer != null && (sampleEvery <= 1 || (step + 1) % sampleEvery == 0)) {
                observer.onSample(t1, x, mState);
            }
        }
        if (picardStatOut != null && picardStatOut.length >= 2) {
            picardStatOut[0] = (int) Math.round((double) picardSum / Math.max(nSteps, 1));
            picardStatOut[1] = 0;
        }
        double[] summary = {picardSum / (double) Math.max(nSteps, 1), maxRelDelta};
        return summary;
    }

    public TimeResult simulateTransient(double tEnd, TimeConfig cfg, double[] x0, double[] m0State,
                                        int[] probeCols, int sampleEvery) {
        build();
        double[] x = (x0 != null ? x0.clone() : new double[nX]);
        double[] mSt;
        if (m0State != null) {
            mSt = m0State.clone();
        } else {
            mSt = new double[3 * nFer];
            for (int r = 0; r < nFer; r++) {
                Region rg = regions.get(r);
                if (cfg.linearized) {
                    mSt[3 * r] = mSt[3 * r + 1] = mSt[3 * r + 2] = 0.0;
                } else {
                    mSt[3 * r] = rg.m0[0]; mSt[3 * r + 1] = rg.m0[1]; mSt[3 * r + 2] = rg.m0[2];
                }
            }
        }
        final List<Double> tList = new ArrayList<>();
        final List<double[]> pList = new ArrayList<>();
        final List<double[]> mList = new ArrayList<>();
        tList.add(0.0);
        double[] p0 = new double[probeCols == null ? 0 : probeCols.length];
        if (probeCols != null) for (int j = 0; j < probeCols.length; j++) p0[j] = x[probeCols[j]];
        pList.add(p0);
        mList.add(mSt.clone());

        int nSteps = (int) Math.ceil(tEnd / cfg.dt - 1e-12);
        int se = Math.max(1, sampleEvery);
        double[] stat = integrateChunk(cfg, 0.0, nSteps, x, mSt, null, new StepObserver() {
            public void onSample(double t, double[] xv, double[] mv) {
                tList.add(t);
                double[] pv = new double[probeCols == null ? 0 : probeCols.length];
                if (probeCols != null) for (int j = 0; j < probeCols.length; j++) pv[j] = xv[probeCols[j]];
                pList.add(pv);
                mList.add(mv.clone());
            }
        }, se);
        TimeResult res = new TimeResult();
        res.nSteps = nSteps;
        res.meanPicardIters = stat[0];
        res.maxPicardRelDelta = stat[1];
        res.timesS = new double[tList.size()];
        for (int i = 0; i < res.timesS.length; i++) res.timesS[i] = tList.get(i);
        int np = probeCols == null ? 0 : probeCols.length;
        res.probeSeries = new double[np][tList.size()];
        for (int j = 0; j < np; j++) for (int i = 0; i < res.timesS.length; i++) res.probeSeries[j][i] = pList.get(i)[j];
        res.magSeries = new double[3 * nFer][tList.size()];
        for (int k = 0; k < 3 * nFer; k++) for (int i = 0; i < res.timesS.length; i++) res.magSeries[k][i] = mList.get(i)[k];
        return res;
    }

    // ---------------- Frequency-domain linearized coupled solver ----------------

    public static class FreqLinearResult {
        public double freqHz;
        public double[] xRe, xIm;
        public double[] dmRe, dmIm;
        public int iterations;
        public double relResidual;
        public boolean usedDense;
    }

    private double[][][] regionChiPolderMinusI(double freqHz) {
        double[][][] out = new double[nFer][2][9];
        for (int r = 0; r < nFer; r++) {
            Region rg = regions.get(r);
            double[][] mur = FerritePolder.murTensorAtFreq(freqHz, rg.ms, rg.gamma, rg.alpha, rg.m0, rg.hBias, rg.eK, rg.kAnis);
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) {
                    out[r][0][i * 3 + j] = mur[0][i * 3 + j] - (i == j ? 1.0 : 0.0);
                    out[r][1][i * 3 + j] = mur[1][i * 3 + j];
                }
            }
        }
        return out;
    }



    /** Low-level frequency solve with caller-supplied complex source phasor RHS of size nX. */
    public FreqLinearResult solveFreqLinearAt(double freqHz, double[] bRe, double[] bIm, boolean useDenseIfSmall) {
        build();
        double omega = 2.0 * Math.PI * freqHz;
        double[][][] chiMinusI = regionChiPolderMinusI(freqHz);
        int nAug = nX + 3 * nFer;
        ComplexSparseSolver.ComplexOp op = new ComplexSparseSolver.ComplexOp() {
            public void apply(double[] xr, double[] xi, double[] yr, double[] yi) {
                // Input vector layout: [x(nX), dM(3*nFer)]
                double[] xR = new double[nX], xI = new double[nX], mR = new double[3 * nFer], mI = new double[3 * nFer];
                System.arraycopy(xr, 0, xR, 0, nX); System.arraycopy(xi, 0, xI, 0, nX);
                System.arraycopy(xr, nX, mR, 0, 3 * nFer); System.arraycopy(xi, nX, mI, 0, 3 * nFer);
                double[] exR = matE.mv(xR), exI = matE.mv(xI), rxR = matR.mv(xR), rxI = matR.mv(xI);
                for (int i = 0; i < nX; i++) {
                    yr[i] = -rxR[i] - omega * exI[i];
                    yi[i] = omega * exR[i] - rxI[i];
                }
                for (EmfCoupling ec : emfCoups) {
                    int o = 3 * ec.ferIdx;
                    double pr = ec.phiPerMx * mR[o] + ec.phiPerMy * mR[o + 1] + ec.phiPerMz * mR[o + 2];
                    double pi = ec.phiPerMx * mI[o] + ec.phiPerMy * mI[o + 1] + ec.phiPerMz * mI[o + 2];
                    // B_emf = -i*omega*Phi -> real = omega*pi, imag = -omega*pr; subtracting B_emf from LHS:
                    yr[ec.inductorRow] -= omega * pi;
                    yi[ec.inductorRow] += omega * pr;
                }
                double[] hR = new double[3 * nFer], hI = new double[3 * nFer];
                for (FieldCoupling fc : fieldCoups) {
                    int b = 3 * fc.ferIdx;
                    hR[b] += fc.hxPer * xR[fc.mnaCol]; hI[b] += fc.hxPer * xI[fc.mnaCol];
                    hR[b + 1] += fc.hyPer * xR[fc.mnaCol]; hI[b + 1] += fc.hyPer * xI[fc.mnaCol];
                    hR[b + 2] += fc.hzPer * xR[fc.mnaCol]; hI[b + 2] += fc.hzPer * xI[fc.mnaCol];
                }
                for (int r = 0; r < nFer; r++) {
                    for (int i = 0; i < 3; i++) {
                        double sr = 0.0, si = 0.0;
                        for (int j = 0; j < 3; j++) {
                            double cr = chiMinusI[r][0][i * 3 + j], ci = chiMinusI[r][1][i * 3 + j];
                            double hr = hR[3 * r + j], hi = hI[3 * r + j];
                            sr += cr * hr - ci * hi;
                            si += cr * hi + ci * hr;
                        }
                        int row = nX + 3 * r + i;
                        yr[row] = mR[3 * r + i] - sr;
                        yi[row] = mI[3 * r + i] - si;
                    }
                }
            }
        };

        double[] br = new double[nAug], bi = new double[nAug];
        System.arraycopy(bRe, 0, br, 0, nX);
        System.arraycopy(bIm, 0, bi, 0, nX);

        FreqLinearResult res = new FreqLinearResult();
        res.freqHz = freqHz;
        double[] zr, zi;
        if (useDenseIfSmall && nAug <= 400) {
            res.usedDense = true;
            double[][] ar = new double[nAug][nAug], ai = new double[nAug][nAug];
            for (int col = 0; col < nAug; col++) {
                double[] er = new double[nAug], ei = new double[nAug], yr = new double[nAug], yi = new double[nAug];
                er[col] = 1.0;
                op.apply(er, ei, yr, yi);
                for (int row = 0; row < nAug; row++) { ar[row][col] = yr[row]; ai[row][col] = yi[row]; }
            }
            double[][] sol = ComplexSparseSolver.solveDenseComplex(ar, ai, br, bi);
            zr = sol[0]; zi = sol[1];
            res.iterations = 1;
        } else {
            res.usedDense = false;
            final double[] dInvR = new double[nAug], dInvI = new double[nAug];
            for (int i = 0; i < nX; i++) {
                double dr = -matR.diagonal(i), di = omega * matE.diagonal(i);
                double d2 = dr * dr + di * di;
                if (d2 < 1e-60) { dInvR[i] = 1.0; dInvI[i] = 0.0; } else { dInvR[i] = dr / d2; dInvI[i] = -di / d2; }
            }
            for (int i = nX; i < nAug; i++) { dInvR[i] = 1.0; dInvI[i] = 0.0; }
            final double[][] scr = new double[4][nAug];
            ComplexSparseSolver.ComplexOp scaled = new ComplexSparseSolver.ComplexOp() {
                public void apply(double[] inR, double[] inI, double[] outR, double[] outI) {
                    for (int i = 0; i < nAug; i++) {
                        scr[0][i] = dInvR[i] * inR[i] - dInvI[i] * inI[i];
                        scr[1][i] = dInvR[i] * inI[i] + dInvI[i] * inR[i];
                    }
                    op.apply(scr[0], scr[1], scr[2], scr[3]);
                    for (int i = 0; i < nAug; i++) {
                        outR[i] = dInvR[i] * scr[2][i] - dInvI[i] * scr[3][i];
                        outI[i] = dInvR[i] * scr[3][i] + dInvI[i] * scr[2][i];
                    }
                }
            };
            double[] sbr = new double[nAug], sbi = new double[nAug];
            for (int i = 0; i < nAug; i++) { sbr[i] = br[i]; sbi[i] = bi[i]; }
            // Use symmetric scaling on rhs as well via outer solve: op_scaled(D*y) with rhs D^{-1}? Use two-sided scaling consistently:
            for (int i = 0; i < nAug; i++) {
                sbr[i] = dInvR[i] * br[i] - dInvI[i] * bi[i];
                sbi[i] = dInvR[i] * bi[i] + dInvI[i] * br[i];
            }
            int[] it = new int[1];
            double[][] sol = ComplexSparseSolver.solveComplexGmres(scaled, sbr, sbi, 1e-10, 80, 30, it);
            zr = new double[nAug]; zi = new double[nAug];
            for (int i = 0; i < nAug; i++) {
                zr[i] = dInvR[i] * sol[0][i] - dInvI[i] * sol[1][i];
                zi[i] = dInvR[i] * sol[1][i] + dInvI[i] * sol[0][i];
            }
            res.iterations = it[0];
        }
        double[] cr = new double[nAug], ci = new double[nAug];
        op.apply(zr, zi, cr, ci);
        double num = 0.0, den = 0.0;
        for (int i = 0; i < nAug; i++) {
            num += (cr[i] - br[i]) * (cr[i] - br[i]) + (ci[i] - bi[i]) * (ci[i] - bi[i]);
            den += br[i] * br[i] + bi[i] * bi[i];
        }
        res.relResidual = Math.sqrt(num / Math.max(den, 1e-60));
        res.xRe = Arrays.copyOfRange(zr, 0, nX);
        res.xIm = Arrays.copyOfRange(zi, 0, nX);
        res.dmRe = Arrays.copyOfRange(zr, nX, nAug);
        res.dmIm = Arrays.copyOfRange(zi, nX, nAug);
        return res;
    }

    /**
     * Solves multiple frequency linear MNA+LLG points concurrently while preserving input frequency order.
     * Each bReList/bImList entry is the complex source vector of size stateDim(). Thread-safe after build().
     */
    public FreqLinearResult[] solveFreqLinearSweep(double[] freqsHz, double[][] bReList, double[][] bImList,
                                                   boolean useDenseIfSmall, int nThreads) {
        build();
        int nf = freqsHz.length;
        if (bReList.length != nf || bImList.length != nf) {
            throw new IllegalArgumentException("Source list lengths must match freqsHz length");
        }
        for (int i = 0; i < nf; i++) {
            if (bReList[i].length != nX || bImList[i].length != nX) {
                throw new IllegalArgumentException("Source vector length must equal stateDim() " + nX);
            }
        }
        final FreqLinearResult[] out = new FreqLinearResult[nf];
        int nt = Math.max(1, nThreads);
        if (nt == 1 || nf <= 1) {
            for (int i = 0; i < nf; i++) {
                out[i] = solveFreqLinearAt(freqsHz[i], bReList[i].clone(), bImList[i].clone(), useDenseIfSmall);
            }
            return out;
        }
        int poolSize = Math.min(nt, nf);
        java.util.concurrent.ExecutorService pool = java.util.concurrent.Executors.newFixedThreadPool(poolSize);
        try {
            java.util.List<java.util.concurrent.Future<FreqLinearResult>> futs =
                    new java.util.ArrayList<java.util.concurrent.Future<FreqLinearResult>>(nf);
            for (int i = 0; i < nf; i++) {
                final double f = freqsHz[i];
                final double[] br = bReList[i].clone(), bi = bImList[i].clone();
                final boolean dense = useDenseIfSmall;
                futs.add(pool.submit(new java.util.concurrent.Callable<FreqLinearResult>() {
                    public FreqLinearResult call() {
                        return solveFreqLinearAt(f, br, bi, dense);
                    }
                }));
            }
            for (int i = 0; i < nf; i++) {
                try {
                    out[i] = futs.get(i).get();
                } catch (InterruptedException ie) {
                    Thread.currentThread().interrupt();
                    throw new RuntimeException("Frequency sweep interrupted", ie);
                } catch (java.util.concurrent.ExecutionException ee) {
                    Throwable cause = ee.getCause() != null ? ee.getCause() : ee;
                    throw new RuntimeException("Frequency sweep task failed: " + cause, cause);
                }
            }
        } finally {
            pool.shutdownNow();
        }
        return out;
    }

    /** Convenience frequency sweep using the built-in AC source definitions and internal parallel phasor assembly. */
    public FreqLinearResult[] solveFreqLinearSweep(double[] freqsHz, boolean useDenseIfSmall, int nThreads) {
        build();
        int nf = freqsHz.length;
        double[][] br = new double[nf][];
        double[][] bi = new double[nf][];
        for (int i = 0; i < nf; i++) {
            br[i] = new double[nX];
            bi[i] = new double[nX];
            fillFreqSourcePhasor(freqsHz[i], br[i], bi[i]);
        }
        return solveFreqLinearSweep(freqsHz, br, bi, useDenseIfSmall, nThreads);
    }

    /** Couples two inductor branch columns with mutual inductance mHenry (M^2 <= L1*L2 physically). */
    public void addMutualInductance(int colInd1, int colInd2, double mHenry) {
        checkNotBuilt();
        if (!Double.isFinite(mHenry)) throw new IllegalArgumentException("mHenry must be finite");
        if (colInd1 == colInd2) throw new IllegalArgumentException("Mutual inductance requires distinct inductor columns");
        if (!isInductorColumn(colInd1) || !isInductorColumn(colInd2)) {
            throw new IllegalArgumentException("Both columns must be inductor branch columns returned by addInductor");
        }
        addTrip(eTrips, colInd1, colInd2, mHenry);
        addTrip(eTrips, colInd2, colInd1, mHenry);
    }

    private boolean isInductorColumn(int col) {
        for (int c : inductorCols) if (c == col) return true;
        return false;
    }

    /**
     * Adds a distributed RLGC transmission line as a symmetric pi-section R/L/G/C ladder.
     * Supports time-domain transient, frequency-domain Z/S analysis, and coupled LLG runs.
     */
    public void addLossyTransmissionLine(int a, int b, double lengthM, double rPerM, double lPerM,
                                         double gPerM, double cPerM, int nSections) {
        checkNotBuilt();
        nodeRow(a);
        nodeRow(b);
        if (!Double.isFinite(lengthM) || lengthM <= 0.0 || lPerM <= 0.0 || cPerM <= 0.0) {
            throw new IllegalArgumentException("lengthM, lPerM and cPerM must be positive");
        }
        if (rPerM < 0.0 || gPerM < 0.0) throw new IllegalArgumentException("rPerM and gPerM must be non-negative");
        if (nSections < 1) throw new IllegalArgumentException("nSections must be >= 1");
        double dx = lengthM / nSections;
        int[] nodes = new int[nSections + 1];
        nodes[0] = a;
        for (int s = 1; s < nSections; s++) nodes[s] = allocInternalNode();
        nodes[nSections] = b;
        double cHalf = 0.5 * cPerM * dx;
        double gHalf = 0.5 * gPerM * dx;
        for (int s = 0; s < nSections; s++) {
            int n0 = nodes[s], n1 = nodes[s + 1];
            addCapacitor(n0, 0, cHalf);
            addCapacitor(n1, 0, cHalf);
            if (gHalf > 0.0) {
                addResistor(n0, 0, 1.0 / gHalf);
                addResistor(n1, 0, 1.0 / gHalf);
            }
            double rs = rPerM * dx, ls = lPerM * dx;
            if (rs > 0.0) {
                int mid = allocInternalNode();
                addResistor(n0, mid, rs);
                addInductor(mid, n1, ls);
            } else {
                addInductor(n0, n1, ls);
            }
        }
    }

    /** Computes port-to-ground impedance matrix Z from unit current injections at specified non-ground node numbers. */
    public double[][][] solveImpedanceMatrix(double freqHz, int[] portNodes, boolean useDenseIfSmall) {
        return solveImpedanceMatrix(freqHz, portNodes, useDenseIfSmall, 1);
    }

    /** Parallel port excitation Z matrix; results are identical in value to serial evaluation. */
    public double[][][] solveImpedanceMatrix(double freqHz, int[] portNodes, boolean useDenseIfSmall, int nThreads) {
        build();
        int np = portNodes.length;
        final FreqLinearResult[] sols = new FreqLinearResult[np];
        for (int j = 0; j < np; j++) {
            int row = portNodes[j] - 1;
            if (row < 0 || row >= nNodesGroundExcluded) {
                throw new IllegalArgumentException("Port node must be non-ground and within model");
            }
        }
        int nt = Math.min(Math.max(1, nThreads), Math.max(1, np));
        if (nt == 1 || np <= 1) {
            for (int j = 0; j < np; j++) {
                double[] br = new double[nX], bi = new double[nX];
                br[portNodes[j] - 1] = 1.0;
                sols[j] = solveFreqLinearAt(freqHz, br, bi, useDenseIfSmall);
            }
        } else {
            java.util.concurrent.ExecutorService pool = java.util.concurrent.Executors.newFixedThreadPool(nt);
            try {
                java.util.List<java.util.concurrent.Future<FreqLinearResult>> futs =
                        new java.util.ArrayList<java.util.concurrent.Future<FreqLinearResult>>(np);
                for (int j = 0; j < np; j++) {
                    final double[] br = new double[nX], bi = new double[nX];
                    br[portNodes[j] - 1] = 1.0;
                    final boolean dense = useDenseIfSmall;
                    futs.add(pool.submit(new java.util.concurrent.Callable<FreqLinearResult>() {
                        public FreqLinearResult call() {
                            return solveFreqLinearAt(freqHz, br, bi, dense);
                        }
                    }));
                }
                for (int j = 0; j < np; j++) {
                    try {
                        sols[j] = futs.get(j).get();
                    } catch (InterruptedException ie) {
                        Thread.currentThread().interrupt();
                        throw new RuntimeException("Impedance solve interrupted", ie);
                    } catch (java.util.concurrent.ExecutionException ee) {
                        Throwable cause = ee.getCause() != null ? ee.getCause() : ee;
                        throw new RuntimeException("Impedance solve task failed: " + cause, cause);
                    }
                }
            } finally {
                pool.shutdownNow();
            }
        }
        double[][] zr = new double[np][np], zi = new double[np][np];
        for (int j = 0; j < np; j++) {
            for (int i = 0; i < np; i++) {
                int ri = portNodes[i] - 1;
                zr[i][j] = sols[j].xRe[ri];
                zi[i][j] = sols[j].xIm[ri];
            }
        }
        return new double[][][]{zr, zi};
    }

    public double[][][] solveSMatrix(double freqHz, int[] portNodes, double zRefOhm, boolean useDenseIfSmall) {
        return solveSMatrix(freqHz, portNodes, zRefOhm, useDenseIfSmall, 1);
    }

    public double[][][] solveSMatrix(double freqHz, int[] portNodes, double zRefOhm, boolean useDenseIfSmall, int nThreads) {
        double[][][] z = solveImpedanceMatrix(freqHz, portNodes, useDenseIfSmall, nThreads);
        return MicroMagFerrite.zToS(z[0], z[1], zRefOhm);
    }

    // ---------------- Nonlinear frequency steady state via Anderson-accelerated shooting ----------------

    public static class NonlinearPeriodicResult {
        public boolean converged;
        public double freqHz;
        public int outerIterations;
        public double finalRelDefect;
        public double[] timesS;
        public double[][] probeSeries;
        public double[][] probePhasorRe;
        public double[][] probePhasorIm;
        public int nHarmonics;
    }

    public NonlinearPeriodicResult solveNonlinearPeriodic(double freqHz, int nStepsPerPeriod, int maxOuterIter,
                                                         double tolRelDefect, int andersonDepth, boolean linearized,
                                                         double[] y0Init, int[] probeCols, int nHarmonics) {
        build();
        double period = 1.0 / freqHz;
        double dt = period / nStepsPerPeriod;
        TimeConfig cfg = new TimeConfig(dt, linearized);
        cfg.maxPicard = 12;
        cfg.tolPicard = 1e-11;
        int nShoot = nX + 3 * nFer;

        double[] yInit = y0Init != null ? y0Init.clone() : initialDefaultState(linearized);
        double[] yW = yInit.clone();
        int warmPeriods = 4;
        for (int w = 0; w < warmPeriods; w++) {
            yW = advancePeriod(cfg, w * period, nStepsPerPeriod, yW);
        }

        final List<double[]> yHist = new ArrayList<>();
        final List<double[]> gHist = new ArrayList<>();
        yHist.add(yW.clone());
        double[] gW = advancePeriod(cfg, warmPeriods * period, nStepsPerPeriod, yW);
        gHist.add(gW);

        int usedOuter = 0;
        double relDefect = Double.POSITIVE_INFINITY;
        for (int it = 1; it <= maxOuterIter; it++) {
            usedOuter = it;
            int last = yHist.size() - 1;
            double[] yL = yHist.get(last), gL = gHist.get(last);
            double[] fL = new double[nShoot];
            double nF = 0.0, scaleY = 1e-30;
            for (int k = 0; k < nShoot; k++) { fL[k] = gL[k] - yL[k]; nF = Math.max(nF, Math.abs(fL[k])); scaleY = Math.max(scaleY, Math.abs(yL[k])); }
            relDefect = nF / scaleY;
            if (relDefect < tolRelDefect) break;

            int m = Math.min(andersonDepth, yHist.size() - 1);
            double[] yNext;
            if (m == 0) {
                yNext = gL;
            } else {
                // Minimize || f_last - sum_j alpha_j (f_last - f_prev_j) ||^2
                double[][] hmat = new double[m][m];
                double[] bvec = new double[m];
                double traceH = 0.0;
                for (int a = 0; a < m; a++) {
                    double[] dfA = diffF(yHist.get(last - 1 - a), gHist.get(last - 1 - a), yL, gL);
                    for (int b = 0; b < m; b++) {
                        double[] dfB = diffF(yHist.get(last - 1 - b), gHist.get(last - 1 - b), yL, gL);
                        hmat[a][b] = dotFull(dfA, dfB);
                    }
                    bvec[a] = dotFull(dfA, fL);
                    traceH += Math.abs(hmat[a][a]);
                }
                for (int a = 0; a < m; a++) hmat[a][a] += 1e-14 * Math.max(traceH, 1.0);
                double[] alpha;
                try {
                    alpha = ComplexSparseSolver.solveDenseReal(hmat, bvec);
                } catch (Exception ex) {
                    alpha = null;
                }
                if (alpha == null || !allFinite(alpha)) {
                    yNext = new double[nShoot];
                    for (int k = 0; k < nShoot; k++) yNext[k] = 0.5 * (yL[k] + gL[k]);
                } else {
                    yNext = new double[nShoot];
                    for (int k = 0; k < nShoot; k++) {
                        double acc = 0.0;
                        for (int a = 0; a < m; a++) {
                            double dg = gL[k] - gHist.get(last - 1 - a)[k];
                            acc += alpha[a] * dg;
                        }
                        yNext[k] = gL[k] - acc;
                    }
                    // Safeguard: bound excessive extrapolation
                    double stepNorm = 0.0, refNorm = 0.0;
                    for (int k = 0; k < nShoot; k++) {
                        stepNorm += (yNext[k] - yL[k]) * (yNext[k] - yL[k]);
                        refNorm += fL[k] * fL[k];
                    }
                    if (!allFinite(yNext) || stepNorm > 100.0 * (refNorm + 1e-30)) {
                        for (int k = 0; k < nShoot; k++) yNext[k] = 0.5 * (yL[k] + gL[k]);
                    }
                }
            }
            double[] gNext = advancePeriod(cfg, (it + warmPeriods) * period, nStepsPerPeriod, yNext);
            yHist.add(yNext.clone());
            gHist.add(gNext);
            while (yHist.size() > andersonDepth + 1) {
                yHist.remove(0);
                gHist.remove(0);
            }
        }

        NonlinearPeriodicResult out = new NonlinearPeriodicResult();
        out.converged = relDefect < tolRelDefect;
        out.freqHz = freqHz;
        out.outerIterations = usedOuter;
        out.finalRelDefect = relDefect;
        out.nHarmonics = nHarmonics;

        // Final recorded period from converged state yHist.last
        double[] yStart = yHist.get(yHist.size() - 1).clone();
        final List<double[]> samplesX = new ArrayList<>();
        final List<Double> samplesT = new ArrayList<>();
        double[] xRec = Arrays.copyOfRange(yStart, 0, nX);
        double[] mRec = sliceM(yStart);
        integrateChunk(cfg, maxOuterIter * period, nStepsPerPeriod, xRec, mRec, null, new StepObserver() {
            public void onSample(double t, double[] xv, double[] mv) {
                samplesT.add(t);
                samplesX.add(xv.clone());
            }
        }, 1);
        int n = samplesT.size();
        out.timesS = new double[n];
        for (int i = 0; i < n; i++) out.timesS[i] = samplesT.get(i);
        int np = probeCols == null ? 0 : probeCols.length;
        out.probeSeries = new double[np][n];
        for (int p = 0; p < np; p++) for (int i = 0; i < n; i++) out.probeSeries[p][i] = samplesX.get(i)[probeCols[p]];

        out.probePhasorRe = new double[np][nHarmonics + 1];
        out.probePhasorIm = new double[np][nHarmonics + 1];
        double omega = 2.0 * Math.PI * freqHz;
        for (int h = 0; h <= nHarmonics; h++) {
            for (int p = 0; p < np; p++) {
                double sr = 0.0, si = 0.0;
                for (int i = 0; i < n; i++) {
                    double t = out.timesS[i];
                    double ph = h * omega * t;
                    double w = (h == 0) ? (1.0 / n) : (2.0 / n);
                    sr += w * out.probeSeries[p][i] * Math.cos(ph);
                    si -= w * out.probeSeries[p][i] * Math.sin(ph);
                }
                out.probePhasorRe[p][h] = sr;
                out.probePhasorIm[p][h] = si;
            }
        }
        return out;
    }

    private double[] advancePeriod(TimeConfig cfg, double t0, int nSteps, double[] yIn) {
        double[] x = Arrays.copyOfRange(yIn, 0, nX);
        double[] m = Arrays.copyOfRange(yIn, nX, yIn.length);
        integrateChunk(cfg, t0, nSteps, x, m, null, null, 0);
        double[] out = new double[yIn.length];
        System.arraycopy(x, 0, out, 0, nX);
        System.arraycopy(m, 0, out, nX, m.length);
        return out;
    }

    private static boolean allFinite(double[] a) {
        for (double v : a) if (!Double.isFinite(v)) return false;
        return true;
    }

    private double[] sliceM(double[] y) {
        return Arrays.copyOfRange(y, nX, nX + 3 * nFer);
    }

    private void putM(double[] y, double[] m) {
        System.arraycopy(m, 0, y, nX, m.length);
    }

    private double[] defaultInitialMag(boolean linearized) {
        double[] m = new double[3 * nFer];
        for (int r = 0; r < nFer; r++) {
            if (!linearized) {
                m[3 * r] = regions.get(r).m0[0];
                m[3 * r + 1] = regions.get(r).m0[1];
                m[3 * r + 2] = regions.get(r).m0[2];
            }
        }
        return m;
    }

    public double[] initialDefaultState(boolean linearized) {
        build();
        double[] y = new double[nX + 3 * nFer];
        double[] m = defaultInitialMag(linearized);
        System.arraycopy(m, 0, y, nX, m.length);
        return y;
    }

    private static double[] diffF(double[] yPrev, double[] gPrev, double[] yL, double[] gL) {
        int n = yL.length;
        double[] out = new double[n];
        for (int i = 0; i < n; i++) out[i] = (gL[i] - yL[i]) - (gPrev[i] - yPrev[i]);
        return out;
    }

    private static double dotFull(double[] a, double[] b) {
        double s = 0.0;
        for (int i = 0; i < a.length; i++) s += a[i] * b[i];
        return s;
    }
}
