@echo off
setlocal EnableExtensions
for %%i in ("%~dp0..") do set "ROOT=%%~fi"
if not "%CSROOT%"=="" goto :have_cs
set "CSROOT=D:\COMSOLv2027\Multiphysics"
:have_cs
set "JAVA=%CSROOT%\java\win64\jre\bin\java.exe"
if not exist "%JAVA%" (
  echo [ERROR] java.exe not found under CSROOT=%CSROOT%
  exit /b 1
)
"%JAVA%" -cp "%ROOT%\release\MicroMag.jar" com.micromag.JarSelfTest
if errorlevel 1 exit /b 1
