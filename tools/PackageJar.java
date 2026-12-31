import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Comparator;
import java.util.List;
import java.util.jar.Attributes;
import java.util.jar.JarEntry;
import java.util.jar.JarFile;
import java.util.jar.JarOutputStream;
import java.util.jar.Manifest;
import java.util.stream.Stream;
import java.util.zip.ZipEntry;

public class PackageJar {
  public static void main(String[] args) throws Exception {
    if (args.length != 4) {
      throw new IllegalArgumentException(
        "args: basePluginJar classesDir outJarPath bundleVersion");
    }
    Path baseJar = Path.of(args[0]);
    Path classesDir = Path.of(args[1]);
    Path outJar = Path.of(args[2]);
    String version = args[3];

    Manifest mf = new Manifest();
    Attributes a = mf.getMainAttributes();
    a.put(Attributes.Name.MANIFEST_VERSION, "1.0");
    a.putValue("Bundle-ManifestVersion", "2");
    a.putValue("Bundle-Name", "MicroMag");
    a.putValue("Bundle-SymbolicName", "MicroMag;singleton:=true");
    a.putValue("Bundle-Version", version);
    a.putValue("Bundle-RequiredExecutionEnvironment", "JavaSE-21");
    a.putValue("Export-Package", "com.micromag");

    try (JarFile jf = new JarFile(baseJar.toFile())) {
      Manifest oldMf = jf.getManifest();
      if (oldMf != null) {
        String req = oldMf.getMainAttributes().getValue("Require-Bundle");
        if (req != null) a.putValue("Require-Bundle", req);
      }
    }

    Path tmpOut = outJar.resolveSibling(outJar.getFileName() + ".tmp");
    Files.createDirectories(outJar.getParent());

    try (JarFile jf = new JarFile(baseJar.toFile());
       OutputStream fos = Files.newOutputStream(tmpOut);
       JarOutputStream jos = new JarOutputStream(fos, mf)) {
      List<? extends ZipEntry> entries = jf.stream()
          .sorted(Comparator.comparing(ZipEntry::getName))
          .toList();
      for (ZipEntry e : entries) {
        String name = e.getName();
        if (name.equals("META-INF/MANIFEST.MF") || e.isDirectory()) continue;
        if ((name.startsWith("com/micromag/") || name.startsWith("com/micromagnetic/circuit/")) && name.endsWith(".class")) continue;
        JarEntry je = new JarEntry(name);
        jos.putNextEntry(je);
        try (InputStream in = jf.getInputStream(e)) {
          in.transferTo(jos);
        }
        jos.closeEntry();
      }

      List<Path> classFiles;
      try (Stream<Path> walk = Files.walk(classesDir)) {
        classFiles = walk.filter(p -> p.toString().endsWith(".class"))
            .sorted(Comparator.comparing(p -> classesDir.relativize(p).toString()))
            .toList();
      }
      for (Path cf : classFiles) {
        String rel = classesDir.relativize(cf).toString().replace('\\', '/');
        JarEntry ce = new JarEntry(rel);
        jos.putNextEntry(ce);
        Files.copy(cf, jos);
        jos.closeEntry();
      }
    }

    try {
      Files.move(tmpOut, outJar, StandardCopyOption.REPLACE_EXISTING,
          StandardCopyOption.ATOMIC_MOVE);
    } catch (Exception atomicFail) {
      Files.move(tmpOut, outJar, StandardCopyOption.REPLACE_EXISTING);
    }
    System.out.println("PACKAGE_JAR_OK " + outJar.toAbsolutePath());
  }
}
