# 从源码构建 MicroMag.jar

本文说明如何只用仓库内的源文件、COMSOL v2027 自带的 Java 编译器与 Physics Builder 官方编译器，从零重建 `MicroMag.jar`。全部构建辅助程序都是 Java 源码（位于 `tools/`），一键脚本 `scripts/build-all.bat` 为 Windows 批处理，不依赖 Python 或第三方构建框架。

## 1. 前置条件

- Windows 10/11 64 位。
- COMSOL Multiphysics v2027，安装目录例如 `D:\COMSOLv2027\Multiphysics`（下用环境变量 `CSROOT` 指代）。
- 许可证包含 **Physics Builder**（物理构建器）。`RF 模块`不是构建插件本身的必需条件，但做 RF 电磁耦合扩展时需要。
- COMSOL 自带 Java 工具位于 `%CSROOT%\java\win64\jre\bin\`：含 `javac.exe` 与 `java.exe`（**没有** `jar.exe` 与 `javap.exe`，因此本仓库用 Java 程序完成 JAR 打包与字节码审计）。

## 2. 一键离线构建（纯命令行）

1. 关闭所有正在运行的 COMSOL 进程（离线编译本身不连接 GUI，保持环境干净即可）。
2. 如果 `plugins` 目录中存在其它含有相同 7 个接口 ID（如 `MicroMagFreqLinearLLG`）的旧自研 JAR，请临时移出到外部目录，保证类路径干净（官方 `com.comsol.*.jar` 保持不动）。
3. 在仓库根目录打开 `cmd.exe` 执行：

```bat
set CSROOT=D:\COMSOLv2027\Multiphysics
scripts\build-all.bat
```

脚本流程：
1. 清理并重建 `build/` 目录，用 `%CSROOT%\java\win64\jre\bin\javac.exe` 以 `-encoding UTF-8 --release 21` 编译 `tools/` 下三个辅助 Java 程序。
2. 将 `design/MicroMag.mphphb` 复制到 `build/design-work/`（保护源母本不被规范化回写），在隔离 `user.home`（自动写入 `physicsbuilder.settings.usebuilder=on` 与 `updates.update.check=off` 到 `.comsol/v2027/comsol.prefs`）下启动无界面独立 JVM 运行 `OfflinePhysicsCompiler`。
3. 编译输出必须打印 `BASE_PLUGIN_JAR_BUILD_OK` 且生成非空 `.mphgen` 与基础 JAR。
4. 编译 `src/com/micromag/*.java` 到干净的 `build/engine-classes`，产出 **52 个 `.class` 文件**（14 个公共顶层类 + 38 个嵌套/匿名类）。
5. 运行 `PackageJar` 合并类文件并写入 OSGi 清单（版本 `1.2.0`、符号名 `MicroMag;singleton:=true`、`JavaSE-21`、`Export-Package: com.micromag`，同时继承基础 JAR 的 `Require-Bundle`）。
6. 运行 `AuditPluginJar` 静态审计（期望输出 `AUDIT_PLUGIN_JAR_PASS entries=68 classes=52 topLevelClassFiles=14 interfaces=7 version=1.2.0 bytecodeMajor=65`）。
7. 独立运行 `JarSelfTest` 并用 `findstr` 确认输出含 `JAR_SELF_TEST_PASS`。

构建成功结尾打印：

```text
BUILD_ALL_OK Final JAR: ...\release\MicroMag.jar
```

随后可运行示例与自检：

```bat
scripts\run-example.bat
scripts\selftest.bat
```

## 3. 图形界面构建方式

1. 打开 COMSOL GUI，确认首选项启用 Physics Builder（`physicsbuilder.settings.usebuilder=on`）。
2. 在“开发工具 → Physics Builder”中打开 `design/MicroMag.mphphb`。
3. 先另存为自己的工作副本再编辑。关键检查项：
   - 物理区名称 `MicroMag`；7 个接口的类型 ID 与短名与 `BUILDING` 表一致。
   - 每个接口的默认域特征按空间维度分别建有节点（3D/2D/1D，`magnetizationTime` 另含 0D `ZEROD`），默认域特征勾选“添加为默认特征”。
   - 矢量弱形式分别写在 3 个独立的 Weak Equation 子节点中；钉扎写在 Constraint 子节点中；普通周期特征不加自定义约束子节点；Floquet 约束需设置自定义约束反力。
4. 点击编译并导出插件得到基础 JAR（默认清单的 `Bundle-SymbolicName` 会带 `_arch` 后缀，需要下一步覆盖）。
5. 编译引擎类并调用 `PackageJar` 合并：

```bat
"%JAVAC%" -encoding UTF-8 --release 21 -Xlint:-options -d "build/engine-classes" src/com/micromag/*.java
"%JAVA%" -cp "build\helper-classes" PackageJar "path\to\base_plugin.jar" "build\engine-classes" "release\MicroMag.jar" "1.2.0"
"%JAVA%" -cp "build\helper-classes" AuditPluginJar "release\MicroMag.jar" "1.2.0"
"%JAVA%" -cp "release\MicroMag.jar" com.micromag.JarSelfTest
```

## 4. 离线编译的已知注意事项（实跑经验）

- **必须显式退出 JVM**：`ModelUtil.initStandalone` 会启动非守护线程，`main` 自然返回不会关闭 JVM。`OfflinePhysicsCompiler` 已在成功/失败分支显式调用 `System.exit(0)` / `System.exit(2)`，修改源码时不要删去。
- **升级 COMSOL 大版本**：离线程序通过反射按方法参数签名查找 `DeploymentFactory` 内部编译方法；跨大版本升级时若内部签名变化，可改用 GUI 编译导出方式。
- **部署纪律**：安装新版本前完全退出所有 COMSOL 进程，将旧包备份到 `plugins` 目录以外并移走重复接口 ID 的旧包，再用临时文件复制后重命名，核对 SHA-256（Windows 可用 `certutil -hashfile <路径> SHA256`）后重启软件。
