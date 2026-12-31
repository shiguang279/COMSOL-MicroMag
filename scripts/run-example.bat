@echo off
setlocal EnableExtensions
for %%i in ("%~dp0..") do set "ROOT=%%~fi"
if not "%CSROOT%"=="" goto :have_cs
set "CSROOT=D:\COMSOLv2027\Multiphysics"
:have_cs
set "JB=%CSROOT%\java\win64\jre\bin"
if not exist "%ROOT%\release\MicroMag.jar" (
  echo [ERROR] release\MicroMag.jar missing. Run scripts\build-all.bat first.
  exit /b 1
)
if exist "%ROOT%\build\example-classes" rmdir /s /q "%ROOT%\build\example-classes"
mkdir "%ROOT%\build\example-classes"
"%JB%\javac.exe" -encoding UTF-8 --release 21 -cp "%ROOT%\release\MicroMag.jar" -d "%ROOT%\build\example-classes" "%ROOT%\examples\QuickStartExample.java"
if errorlevel 1 exit /b 1
"%JB%\java.exe" -cp "%ROOT%\release\MicroMag.jar;%ROOT%\build\example-classes" QuickStartExample
if errorlevel 1 exit /b 1
