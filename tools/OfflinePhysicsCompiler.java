import java.io.StringWriter;
import java.lang.reflect.Constructor;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Comparator;
import java.util.stream.Stream;

public class OfflinePhysicsCompiler {
    static Method findByArity(Class<?> cls, String name, int arity) {
        for (Method m : cls.getMethods()) {
            if (m.getName().equals(name) && m.getParameterTypes().length == arity) return m;
        }
        throw new IllegalStateException("Method not found: " + name + "/" + arity);
    }

    static Method findCompatible(Class<?> cls, String name, Object... args) {
        for (Method m : cls.getMethods()) {
            Class<?>[] pts = m.getParameterTypes();
            if (!m.getName().equals(name) || pts.length != args.length) continue;
            boolean ok = true;
            for (int i = 0; i < pts.length; i++) {
                Object a = args[i];
                Class<?> p = pts[i];
                boolean pass = (a == null && !p.isPrimitive()) || (a != null && p.isInstance(a))
                        || (p == boolean.class && a instanceof Boolean);
                if (!pass) { ok = false; break; }
            }
            if (ok) return m;
        }
        throw new IllegalStateException("No compatible method " + name + " for given arguments");
    }

    static Constructor<?> findMonitorCtor(Class<?> cls) throws Exception {
        for (Constructor<?> c : cls.getConstructors()) {
            Class<?>[] p = c.getParameterTypes();
            if (p.length == 3 && p[0] == String.class && p[1].isAssignableFrom(StringWriter.class) && p[2] == boolean.class) {
                return c;
            }
        }
        throw new IllegalStateException("Progress monitor constructor not found");
    }

    static void deleteTree(Path dir) throws Exception {
        if (!Files.exists(dir)) return;
        try (Stream<Path> s = Files.walk(dir)) {
            for (Path p : s.sorted(Comparator.reverseOrder()).toList()) {
                Files.deleteIfExists(p);
            }
        }
    }

    public static void main(String[] args) {
        try {
            String outInfo = run(args);
            System.out.println(outInfo);
            System.out.flush();
            System.exit(0);
        } catch (Throwable t) {
            t.printStackTrace(System.err);
            System.err.flush();
            System.exit(2);
        }
    }

    public static String run(String[] args) throws Exception {
        if (args.length != 5) {
            throw new IllegalArgumentException("Usage: OfflinePhysicsCompiler srcMphphb archDir outJar homeDir resourceTag");
        }
        Path src = Path.of(args[0]);
        Path archDir = Path.of(args[1]);
        Path outJar = Path.of(args[2]);
        Path homeDir = Path.of(args[3]);
        String resourceTag = args[4];

        Path prefs = homeDir.resolve(".comsol").resolve("v2027").resolve("comsol.prefs");
        Files.createDirectories(prefs.getParent());
        Files.createDirectories(homeDir.resolve("tmp"));
        Files.writeString(prefs, "physicsbuilder.settings.usebuilder=on\nupdates.update.check=off\n", StandardCharsets.US_ASCII);

        System.setProperty("cs.locale", "en_US");
        System.setProperty("java.awt.headless", "true");
        System.setProperty("user.home", homeDir.toString());

        Class<?> modelUtilCls = Class.forName("com.comsol.model.util.ModelUtil");
        modelUtilCls.getMethod("initStandalone", boolean.class).invoke(null, false);
        modelUtilCls.getMethod("loadPreferences").invoke(null);

        Class<?> areaMgrCls = Class.forName("com.comsol.model.physicsbuilder.BuilderAreaManager");
        Class<?> builderUtilCls = Class.forName("com.comsol.model.physicsbuilder.BuilderUtil");
        Class<?> deployCls = Class.forName("com.comsol.design.util.DeploymentFactory");
        Class<?> monitorImplCls = Class.forName("com.comsol.nativeutil.runnable.f");
        Object monitor = findMonitorCtor(monitorImplCls).newInstance("offlinePluginBuild", new StringWriter(), true);

        Object areaMgr = areaMgrCls.getMethod("getInstance").invoke(null);
        findByArity(areaMgrCls, "clearBuilderArchives", 0).invoke(areaMgr);
        findByArity(areaMgrCls, "clearDevelopmentFiles", 0).invoke(areaMgr);

        Method loadDesign = findCompatible(builderUtilCls, "loadDesign", src.toString(), monitor, true, true);
        Object design = loadDesign.invoke(null, src.toString(), monitor, true, true);
        if (design == null) throw new IllegalStateException("loadDesign returned null");

        design.getClass().getMethod("setReadOnly", boolean.class).invoke(design, false);
        design.getClass().getMethod("setResourceTag", String.class).invoke(design, resourceTag);

        Path tmpNorm = src.resolveSibling("normalized_design_tmp.mphphb");
        findCompatible(builderUtilCls, "saveDesign", design, tmpNorm.toString()).invoke(null, design, tmpNorm.toString());
        String normText = Files.readString(tmpNorm, StandardCharsets.UTF_8);
        if (!normText.contains(resourceTag)) {
            throw new IllegalStateException("Normalized design lost resourceTag: " + resourceTag);
        }
        Files.move(tmpNorm, src, StandardCopyOption.REPLACE_EXISTING);

        findByArity(areaMgrCls, "clearBuilderArchives", 0).invoke(areaMgr);
        findByArity(areaMgrCls, "clearDevelopmentFiles", 0).invoke(areaMgr);
        findByArity(areaMgrCls, "addDevelopmentFile", 1).invoke(areaMgr, src.toString());
        findByArity(areaMgrCls, "addImportedDevelopmentFile", 2).invoke(areaMgr, src.toString(), design);

        deleteTree(archDir);
        Files.createDirectories(outJar.getParent());
        Files.deleteIfExists(outJar);

        Object deploy = deployCls.getMethod("a").invoke(null);
        Method compile = null;
        for (Method m : deployCls.getMethods()) {
            if (m.getName().equals("a") && m.getParameterTypes().length == 3 && m.getParameterTypes()[2].isArray()) {
                compile = m;
                break;
            }
        }
        if (compile == null) throw new IllegalStateException("Deployment compile method not found");
        compile.invoke(deploy, archDir.toString(), monitor, new String[]{src.toString()});

        String baseName = src.getFileName().toString().replaceFirst("\\.mphphb$", "");
        Path mphgen = archDir.resolve("mphdev").resolve(baseName + ".mphgen");
        if (!Files.exists(mphgen) || Files.size(mphgen) < 1000) {
            throw new IllegalStateException("Compiled mphgen missing or too small: " + mphgen);
        }

        deployCls.getMethod("a", String.class, String.class).invoke(deploy, outJar.toString(), archDir.toString());
        if (!Files.exists(outJar) || Files.size(outJar) < 100000) {
            throw new IllegalStateException("Exported base JAR invalid: " + outJar);
        }
        return "BASE_PLUGIN_JAR_BUILD_OK " + outJar.toAbsolutePath() + " mphgenBytes=" + Files.size(mphgen);
    }
}
