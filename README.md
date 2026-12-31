# MicroMag

**COMSOL Multiphysics 微磁学多物理场耦合插件模块**（安装包：`MicroMag.jar`，版本 `1.2.0`，JavaSE-21）

> English summary: **MicroMag** is a COMSOL Multiphysics Physics Builder plugin (`MicroMag.jar`) that provides seven finite-element physics interfaces for Landau–Lifshitz–Gilbert (LLG) magnetization dynamics and spin accumulation diffusion, together with a built-in pure-Java computational engine (`com.micromag`, 14 public classes) for Polder gyrotropic tensors, microwave networks, MNA circuit–LLG coupling, harmonic-balance periodic steady states, and spin transport. Requires COMSOL Multiphysics v2027 (Physics Builder module for rebuilding) on 64-bit Windows and Java 21 (bundled with COMSOL v2027). Developed with participation from Kimi (Moonshot AI); accuracy is not guaranteed.

---

## 功能概览

### 1. 七个物理接口（模型向导分组：`MicroMag`）

| 接口短名 | 因变量 | 研究类型 | 空间维度 | 定位 |
| --- | --- | --- | --- | --- |
| `freqLinearLLG` | `dm`（`dmX, dmY, dmZ`） | Frequency | 3D/2D/1D | 频域线性化小信号旋磁响应，可与微波电路耦合 |
| `freqNonlinearLLG` | `dm`（`dmX, dmY, dmZ`） | Frequency | 3D/2D/1D | 线性化频域基础上增加非线性阻尼开关与系数 |
| `timeLinearLLG` | `dm`（`dmX, dmY, dmZ`） | Transient | 3D/2D/1D | 时域线性化微扰进动与弛豫 |
| `timeNonlinearLLG` | `m`（`m1, m2, m3`） | Transient | 3D/2D/1D | 时域非线性全磁化进动，含热噪声、自旋转矩与半导体电流耦合 |
| `magnetizationTime` | `m`（`m1, m2, m3`） | Transient | 3D/2D/1D/0D | 空间微磁学与自旋波仿真（含交换、DMI、Floquet、0D 宏自旋） |
| `magnetizationFreq` | `dm`（`dmX, dmY, dmZ`） | Frequency / Eigenfrequency | 3D/2D/1D | 空间微磁频响、Floquet 色散与本征模求解 |
| `spinDiffusion` | 标量 `muS` | Transient | 3D/2D/1D | 自旋积累扩散、自旋翻转弛豫与自旋流注入边界 |

内置耦合与边界机制包括：交换梯度、体/界面 DMI 及边界通量、立方/单轴各向异性、STT、SOT、自旋泵浦与 Rashba 自旋轨道边界、热噪声、磁弹耦合与非线性磁致伸缩反馈、半导体电流自旋转矩、自旋流注入边界、钉扎、周期与 Floquet 周期边界。

### 2. 内置 Java 计算引擎（`com.micromag`，14 个公共类）

- 微波电路与铁磁回路：`MicroMagCoupling`、`MicroMagFerrite`、`FerritePolder`
- 传输线与网络综合：`RlgcTransmissionLine`、`MicroMagNetwork`、`MultiportSynthesis`
- 数值求解与变换：`ComplexSparseSolver`（BiCGSTAB / GMRES / ILU(0) / LU）、`Fft`
- LLG 非线性与自旋波：`LlgNonlinear`、`HarmonicBalanceSolver`（AFT 谐波平衡牛顿迭代）、`SpinWaveDispersion`
- 半导体与自旋输运：`SemiconductorMagneticCoupling`（SHE/ISHE、GMR/TMR/AMR、自旋扩散解析对账、磁阻–LLG 闭环 RK4）
- 元信息与自检：`JarInfo`、`JarSelfTest`（内置 19 项断言自检，独立 JVM 直接运行）

---

## 仓库目录结构

```text
MicroMag/
├── README.md                                  # 项目说明与快速上手
├── BUILDING.md                                # 从源码完整重建手册（纯 Java 构建工具）
├── .gitignore
├── design/
│   └── MicroMag.mphphb            # Physics Builder 物理设计源工程（7 个接口的可编辑母本）
├── release/
│   └── MicroMag.jar                           # 已构建并自检通过的安装包（也可放在 GitHub Release 附件）
├── docs/
│   ├── Manual.pdf                             # 完整彩色中文手册《COMSOL Multiphysics 微磁学多物理场耦合》
│   └── images/                                # README 与说明用实测/数值验证曲线图
├── src/com/micromag/                          # 14 个 Java 公共引擎类源码（纯 JDK 标准库实现）
├── examples/
│   └── QuickStartExample.java                 # Java 引擎调用与自检示例
├── tools/
│   ├── OfflinePhysicsCompiler.java            # 无界面离线编译 .mphphb 为 Physics Builder 基础 JAR
│   ├── PackageJar.java                        # 合并引擎类并写入最终 OSGi 清单
│   └── AuditPluginJar.java                    # 打包后静态审计（条目、清单、字节码 major 65、physicsid）
└── scripts/
    ├── build-all.bat                          # 一键离线构建 + 打包 + 静态审计 + 19 项自检（无需 Python）
    ├── selftest.bat                           # 对 release 中 JAR 运行自检
    └── run-example.bat                        # 编译并运行 QuickStartExample
```

---

## 快速安装（使用已构建 JAR）

1. 环境要求：Windows 64 位，COMSOL Multiphysics v2027（软件自带 Java 21 运行环境；若要重新编译插件物理部分，需具备 Physics Builder 模块许可）。
2. 获取安装包：从本仓库 `release/MicroMag.jar` 或对应 GitHub Release 页面下载 `MicroMag.jar`。
3. 安装前**完全退出 COMSOL**（确认任务管理器中无 `comsol.exe`、`comsolmphserver.exe` 残留进程）。
4. 将 `MicroMag.jar` 复制到 COMSOL 安装目录的 `plugins` 文件夹下（例如 `D:\COMSOLv2027\Multiphysics\plugins\MicroMag.jar`）。
   - 若 `plugins` 目录中已存在包含相同接口 ID 的旧自研插件 JAR，请先移出到外部备份目录，避免重复注册。
   - 安装后 `plugins` 目录中本插件只保留这一个 JAR 文件。
5. 重新启动 COMSOL，新建模型进入“模型向导 → 添加物理场”，在 `MicroMag` 分组下即可看到全部 7 个接口。

自检命令（在仓库根目录的 `cmd` 中运行）：

```bat
scripts\selftest.bat
```

预期输出包含 `JAR_SELF_TEST_PASS` 与 `checks=19`。

---

## 快速使用

### 在 COMSOL 模型中用 Java API 创建接口

```java
// geom1 为包含三维域的几何标签；接口 ID 与短名见 docs/Manual.pdf
model.physics().create("mmag1", "MicroMagFreqLinearLLG", "geom1");
// 将扰动驱动磁场绑定到官方 RF 接口 emw 的磁场分量（域默认特征上设置 dhX/dhY/dhZ）
for (String ft : model.physics("mmag1").feature().tags()) {
    String[] ps = model.physics("mmag1").feature(ft).properties();
    boolean hasMs = false;
    for (String p : ps) if (p.equals("Ms")) hasMs = true;
    if (hasMs) {
        model.physics("mmag1").feature(ft).set("dhX", "emw.Hx");
        model.physics("mmag1").feature(ft).set("dhY", "emw.Hy");
        model.physics("mmag1").feature(ft).set("dhZ", "emw.Hz");
    }
}
```

> 天线或空间电磁场的三维波动场与远场方向图由官方 RF 模块（`ElectromagneticWaves`）求解；本模块 LLG 接口在磁性介质域上求解磁化动力学微分方程并与 RF 双向耦合。只使用宏观解析旋磁本构时，仅用 RF 内置旋磁本构也可独立完成常规磁性介质天线仿真（选用边界详见 `docs/Manual.pdf` 中“什么时候只用宏观磁学，什么时候使用微磁学模块”一节；联立路线与 Java 绑定详见“RF 模块与磁化接口联合建模的四条路线、GUI 配置与 Java 绑定”一节）。

### 在独立 Java 程序中调用计算引擎

先运行仓库自带示例：

```bat
scripts\run-example.bat
```

或自行编译运行：把 `release/MicroMag.jar` 加入 `javac` 与 `java` 的 `-cp` 即可 `import com.micromag.*;`。引擎源码只依赖 JDK 标准库，无需任何第三方 Java 依赖库。

---

## 从源码从零构建

本仓库提供两种构建方式（详见 [`BUILDING.md`](BUILDING.md) 与 [`docs/Manual.pdf`](docs/Manual.pdf) 中《如何用 COMSOL 从零开发这个模块（Physics Builder 界面详细过程）》一章）：

- **方式 A：一键离线自动构建（推荐，纯 Java 工具）**
  在 64 位 Windows 的 `cmd` 中运行：
  ```bat
  set CSROOT=D:\COMSOLv2027\Multiphysics
  scripts\build-all.bat
  scripts\run-example.bat
  ```
  脚本自动完成：编译辅助工具 → 在隔离 `user.home` 的独立无界面 JVM 中调用 Physics Builder 官方接口离线编译 `design/MicroMag.mphphb` → 用 `javac --release 21` 编译 14 个引擎源码（生成 52 个 `.class`）→ 合并并写入 OSGi 清单 → 静态审计 → 独立运行 `JarSelfTest` 19 项自检。
  注意：离线编译只编译物理设计文件，不打开 GUI 窗口、不建立或求解仿真模型、也不修改 `plugins` 目录。
- **方式 B：Physics Builder 图形界面构建**
  在启用 Physics Builder 的 COMSOL 中打开 `design/MicroMag.mphphb`，检查设计树后点击编译与导出得到基础 JAR，再用 `tools/PackageJar.java` 合并编译好的 Java 引擎类。

---

## 部分实测与数值验证曲线

| 频域阻尼对旋磁响应的影响 | 与官方 RF 模块双向耦合实机验证 |
| --- | --- |
| ![阻尼对频响的影响](docs/images/fig_freq_damping.png) | ![RF 双向耦合验证](docs/images/fig_rf_coupling_verify.png) |

| Java 谐波平衡与瞬态稳态对账 | 自旋积累解析对账 |
| --- | --- |
| ![谐波平衡对账](docs/images/fig_hb_engine_waveforms.png) | ![自旋扩散解析对账](docs/images/fig_java_spin_diffusion.png) |

更完整的接口、参数默认值、有限元与磁化动力学理论、天线与超表面计算原理以及全部验证数据见 [`docs/Manual.pdf`](docs/Manual.pdf)。

---

## 外部相关项目与参考

- COMSOL Physics Builder 官方文档与 COMSOL Multiphysics v2027 编程参考手册。
- Landau L. D., Lifshitz E. M., *Phys. Z. Sowjetunion* 8: 153 (1935)；Gilbert T. L., *Phys. Rev.* 100: 1243 (1955)；Polder D., *Phil. Mag.* 40: 99 (1949)；Kittel C., *Phys. Rev.* 73: 155 (1948)。
- ARTEMIS（开源并行 FDTD Maxwell–LLG 求解器）：https://github.com/AMReX-Microelectronics/artemis ；Yao Z. et al., *Int. J. High Performance Computing Applications* 36(2): 167–181, 2022。
- 复旦大学余伟超、肖江课题组基于 COMSOL Physics Builder 的微磁学模块（公开分发于 COMSOL Application Exchange #883）：https://www.comsol.com/community/exchange/883/ ；相关论文 Lan J., Yu W., Xiao J., *Nature Communications* 8: 178 (2017)，Wang Z. et al., *Nature* 650: 340–345 (2026)，Zhang J., Yu W. et al., *AIP Advances* 13: 055108 (2023)。
  注：上述第三方项目与模块仅作学术对标与参考链接，本仓库**不捆绑分发任何第三方 JAR 二进制文件**。

---

## 参与研发与声明

本项目由 **Kimi**（月之暗面 Moonshot AI 开发的人工智能助手）参与研发，**不保证准确性**。使用前请结合理论基准与实验数据独立核对。

## 许可证说明

仓库发布时由作者选择并添加开源许可证（可直接在 GitHub 网页新建仓库时选择 MIT、Apache-2.0 等模板，GitHub 会自动生成 `LICENSE` 文件；或在仓库 Settings / 添加文件菜单中选择 License 模板）。在未添加明确许可证前，默认保留所有权利。
