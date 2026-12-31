@echo off
setlocal EnableExtensions EnableDelayedExpansion
set "VER=1.2.0"
if not "%CSROOT%"=="" goto :have_cs
set "CSROOT=D:\COMSOLv2027\Multiphysics"
:have_cs
if not exist "%CSROOT%\java\win64\jre\bin\javac.exe" (
  echo [ERROR] javac.exe not found under CSROOT=%CSROOT%
  echo Set CSROOT to your COMSOL installation directory, e.g. set CSROOT=D:\COMSOLv2027\Multiphysics
  exit /b 1
)

for %%i in ("%~dp0..") do set "ROOT=%%~fi"
set "JB=%CSROOT%\java\win64\jre\bin"
set "JAVAC=%JB%\javac.exe"
set "JAVA=%JB%\java.exe"
set "PATH=%JB%;%CSROOT%\bin\win64;%PATH%"
set "JAVA_TOOL_OPTIONS="

set "BDIR=%ROOT%\build"
if exist "%BDIR%" rmdir /s /q "%BDIR%"
if not exist "%BDIR%\helper-classes" mkdir "%BDIR%\helper-classes"
if not exist "%BDIR%\engine-classes" mkdir "%BDIR%\engine-classes"
if not exist "%BDIR%\isolated-home\tmp" mkdir "%BDIR%\isolated-home\tmp"
if not exist "%BDIR%\design-work" mkdir "%BDIR%\design-work"
if not exist "%BDIR%\example-classes" mkdir "%BDIR%\example-classes"
if not exist "%ROOT%\release" mkdir "%ROOT%\release"

echo [1/6] Compiling build tools...
"%JAVAC%" -encoding UTF-8 --release 21 -d "%BDIR%\helper-classes" "%ROOT%\tools\OfflinePhysicsCompiler.java" "%ROOT%\tools\PackageJar.java" "%ROOT%\tools\AuditPluginJar.java"
if errorlevel 1 goto :fail

copy /Y "%ROOT%\design\MicroMag.mphphb" "%BDIR%\design-work\MicroMag.mphphb" >nul
echo [2/6] Offline compiling Physics Builder design to base JAR...
"%JAVA%" -Djava.awt.headless=true -Dcs.locale=en_US -Duser.home="%BDIR%\isolated-home" -Djava.io.tmpdir="%BDIR%\isolated-home\tmp" -cp "%CSROOT%\plugins\*;%BDIR%\helper-classes" OfflinePhysicsCompiler "%BDIR%\design-work\MicroMag.mphphb" "%BDIR%\out\MicroMag_arch" "%BDIR%\out\base\base_plugin.jar" "%BDIR%\isolated-home" "micromag" > "%BDIR%\offline-build.log" 2>&1
if errorlevel 1 goto :show_offline_fail
findstr /C:"BASE_PLUGIN_JAR_BUILD_OK" "%BDIR%\offline-build.log" >nul
if errorlevel 1 goto :show_offline_fail
type "%BDIR%\offline-build.log"

echo [3/6] Compiling Java engine sources with Java 21 target...
set "SRC_LIST=%BDIR%\engine-sources.txt"
if exist "%SRC_LIST%" del /q "%SRC_LIST%"
for /f "delims=" %%f in ('dir /b /s "%ROOT%\src\com\micromag\*.java"') do (
  set "jp=%%f"
  >> "%SRC_LIST%" echo "!jp:\=/!"
)
"%JAVAC%" -encoding UTF-8 --release 21 -Xlint:-options -d "%BDIR%\engine-classes" "@%SRC_LIST%"
if errorlevel 1 goto :fail

echo [4/6] Merging engine classes and OSGi manifest into final JAR...
"%JAVA%" -cp "%BDIR%\helper-classes" PackageJar "%BDIR%\out\base\base_plugin.jar" "%BDIR%\engine-classes" "%ROOT%\release\MicroMag.jar" "%VER%"
if errorlevel 1 goto :fail

echo [5/6] Running static audit on final JAR...
"%JAVA%" -cp "%BDIR%\helper-classes" AuditPluginJar "%ROOT%\release\MicroMag.jar" "%VER%"
if errorlevel 1 goto :fail

echo [6/6] Running standalone JarSelfTest...
"%JAVA%" -cp "%ROOT%\release\MicroMag.jar" com.micromag.JarSelfTest > "%BDIR%\selftest.log" 2>&1
type "%BDIR%\selftest.log"
findstr /C:"JAR_SELF_TEST_PASS" "%BDIR%\selftest.log" >nul
if errorlevel 1 goto :fail

echo BUILD_ALL_OK Final JAR: %ROOT%\release\MicroMag.jar
exit /b 0

:show_offline_fail
type "%BDIR%\offline-build.log"
:fail
echo [FAILED] Build aborted. See logs in %BDIR%
exit /b 1
