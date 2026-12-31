import java.io.InputStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;
import java.util.jar.JarFile;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;
import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;
import org.w3c.dom.NodeList;

public class AuditPluginJar {
    static final Set<String> EXPECTED_IDS = new TreeSet<>(Arrays.asList(
        "MicroMagFreqLinearLLG",
        "MicroMagFreqNonlinearLLG",
        "MicroMagTimeLinearLLG",
        "MicroMagTimeNonlinearLLG",
        "MicroMagTimeDomain",
        "MicroMagFrequencyDomain",
        "MicroMagSpinDiffusion"
    ));

    public static void main(String[] args) throws Exception {
        if (args.length < 1 || args.length > 2) {
            System.err.println("Usage: AuditPluginJar pathToJar [expectedBundleVersion]");
            System.exit(1);
        }
        Path jarPath = Path.of(args[0]);
        String expectedVersion = args.length == 2 ? args[1] : "1.2.0";
        List<String> names = new ArrayList<>();
        Set<String> uniqueNames = new HashSet<>();
        int classCount = 0;
        int publicTopCount = 0;

        try (ZipFile zf = new ZipFile(jarPath.toFile())) {
            var entries = zf.entries();
            while (entries.hasMoreElements()) {
                ZipEntry e = entries.nextElement();
                if (!uniqueNames.add(e.getName())) throw new IllegalStateException("Duplicate zip entry: " + e.getName());
                names.add(e.getName());
                try (InputStream in = zf.getInputStream(e)) {
                    byte[] buf = new byte[8192];
                    int n;
                    long total = 0;
                    while ((n = in.read(buf)) != -1) total += n;
                }
                if (e.getName().endsWith(".class")) {
                    classCount++;
                    if (!e.getName().contains("$")) publicTopCount++;
                }
            }

            String[] required = {
                "plugin.xml",
                "mphdev/MicroMag.mphgen",
                "META-INF/MANIFEST.MF",
                "com/micromag/JarSelfTest.class",
                "com/micromag/JarInfo.class",
                "com/micromag/HarmonicBalanceSolver.class",
                "com/micromag/MultiportSynthesis.class",
                "com/micromag/SemiconductorMagneticCoupling.class"
            };
            for (String r : required) {
                if (!uniqueNames.contains(r)) throw new IllegalStateException("Missing entry: " + r);
            }

            ZipEntry mph = zf.getEntry("mphdev/MicroMag.mphgen");
            if (mph.getSize() < 1000) throw new IllegalStateException("mphgen too small: " + mph.getSize());

            try (JarFile jf = new JarFile(jarPath.toFile())) {
                var mf = jf.getManifest();
                if (mf == null) throw new IllegalStateException("Missing manifest");
                var a = mf.getMainAttributes();
                String ver = a.getValue("Bundle-Version");
                String bre = a.getValue("Bundle-RequiredExecutionEnvironment");
                String exp = a.getValue("Export-Package");
                String sym = a.getValue("Bundle-SymbolicName");
                String req = a.getValue("Require-Bundle");
                if (!expectedVersion.equals(ver)) throw new IllegalStateException("Unexpected Bundle-Version: " + ver);
                if (!"JavaSE-21".equals(bre)) throw new IllegalStateException("Unexpected BREE: " + bre);
                if (exp == null || !exp.contains("com.micromag")) throw new IllegalStateException("Bad Export-Package: " + exp);
                if (sym == null || !sym.startsWith("MicroMag")) throw new IllegalStateException("Bad Bundle-SymbolicName: " + sym);
                if (req == null || !req.contains("com.comsol.model")) throw new IllegalStateException("Missing Require-Bundle");

                for (String nm : names) {
                    if (nm.endsWith(".class")) {
                        byte[] bytes = jf.getInputStream(jf.getEntry(nm)).readAllBytes();
                        int major = ((bytes[6] & 0xFF) << 8) | (bytes[7] & 0xFF);
                        if (major != 65) throw new IllegalStateException("Class not major 65: " + nm + " major=" + major);
                    }
                }
            }

            var dbf = DocumentBuilderFactory.newInstance();
            dbf.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
            try (ZipFile zf2 = new ZipFile(jarPath.toFile())) {
                try (InputStream px = zf2.getInputStream(zf2.getEntry("plugin.xml"))) {
                    var doc = dbf.newDocumentBuilder().parse(px);
                    NodeList nodes = doc.getElementsByTagName("physicsid");
                    Set<String> got = new TreeSet<>();
                    for (int i = 0; i < nodes.getLength(); i++) {
                        Element el = (Element) nodes.item(i);
                        got.add(el.getAttribute("id"));
                        if (el.getElementsByTagName("featureid").getLength() == 0) {
                            throw new IllegalStateException("Interface has zero features: " + el.getAttribute("id"));
                        }
                    }
                    if (!got.equals(EXPECTED_IDS)) throw new IllegalStateException("Physics IDs mismatch: " + got);
                }
            }
        }
        System.out.println("AUDIT_PLUGIN_JAR_PASS entries=" + names.size() + " classes=" + classCount
                + " topLevelClassFiles=" + publicTopCount + " interfaces=7 version=" + expectedVersion + " bytecodeMajor=65");
    }
}
