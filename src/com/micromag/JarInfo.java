package com.micromag;

import java.io.InputStream;
import java.net.URL;
import java.util.jar.JarFile;
import java.util.jar.Manifest;

/**
 * Package self-description and integrity metadata for MicroMag.
 */
public final class JarInfo {

    public static final String BUNDLE_SYMBOLIC_NAME = "MicroMag";
    private static final String FALLBACK_VERSION = "1.2.0";

    private JarInfo() {
    }

    public static String version() {
        try {
            URL loc = JarInfo.class.getProtectionDomain().getCodeSource().getLocation();
            String u = loc.toExternalForm();
            if (u.startsWith("jar:")) u = u.substring(4, u.indexOf('!'));
            if (u.endsWith(".jar") || u.contains(".jar?")) {
                if (u.contains("?")) u = u.substring(0, u.indexOf('?'));
                java.net.URI uri = new java.net.URI(u);
                java.io.File f = uri.getScheme() != null ? new java.io.File(uri) : new java.io.File(u);
                if (f.isFile()) {
                    try (JarFile jf = new JarFile(f)) {
                        Manifest mf = jf.getManifest();
                        if (mf != null) {
                            String v = mf.getMainAttributes().getValue("Bundle-Version");
                            if (v != null && !v.trim().isEmpty()) return v.trim();
                        }
                    }
                }
            }
        } catch (Throwable ignored) {
        }
        try (InputStream in = JarInfo.class.getResourceAsStream("/META-INF/MANIFEST.MF")) {
            if (in != null) {
                Manifest mf = new Manifest(in);
                String v = mf.getMainAttributes().getValue("Bundle-Version");
                if (v != null && !v.trim().isEmpty()) return v.trim();
            }
        } catch (Throwable ignored) {
        }
        return FALLBACK_VERSION;
    }

    public static String[] physicsInterfaceIds() {
        return new String[]{
            "MicroMagFreqLinearLLG",
            "MicroMagFreqNonlinearLLG",
            "MicroMagTimeLinearLLG",
            "MicroMagTimeNonlinearLLG",
            "MicroMagFrequencyDomain",
            "MicroMagSpinDiffusion",
            "MicroMagTimeDomain"
        };
    }

    public static String[] engineClassNames() {
        return new String[]{
            "MicroMagNetwork", "ComplexSparseSolver", "MicroMagFerrite", "FerritePolder",
            "Fft", "HarmonicBalanceSolver", "JarInfo", "JarSelfTest", "MicroMagCoupling",
            "LlgNonlinear", "MultiportSynthesis", "RlgcTransmissionLine", "SemiconductorMagneticCoupling", "SpinWaveDispersion"
        };
    }

    public static String selfTest() {
        return JarSelfTest.runAll();
    }

    public static String versionInfoJson() {
        StringBuilder sb = new StringBuilder();
        sb.append("{\"bundle_symbolic_name\":\"").append(BUNDLE_SYMBOLIC_NAME).append("\",");
        sb.append("\"bundle_version\":\"").append(version()).append("\",");
        sb.append("\"java_version\":\"").append(escape(System.getProperty("java.version"))).append("\",");
        sb.append("\"physics_interfaces\":[");
        String[] ids = physicsInterfaceIds();
        for (int i = 0; i < ids.length; i++) {
            if (i > 0) sb.append(',');
            sb.append('\"').append(ids[i]).append('\"');
        }
        sb.append("],\"engine_classes\":[");
        String[] cls = engineClassNames();
        for (int i = 0; i < cls.length; i++) {
            if (i > 0) sb.append(',');
            sb.append('\"').append(cls[i]).append('\"');
        }
        sb.append("]}");
        return sb.toString();
    }

    private static String escape(String s) {
        if (s == null) return "";
        return s.replace("\\", "\\\\").replace("\"", "\\\"");
    }
}
