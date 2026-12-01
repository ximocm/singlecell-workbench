@echo off
setlocal
cd /d "%~dp0"

where java >nul 2>nul
if errorlevel 1 (
  echo java not found. Install a JRE/JDK to run SingleCell Workbench.
  exit /b 127
)

if exist "target\singlecell-workbench.jar" (
  java -jar "target\singlecell-workbench.jar"
) else if exist "singlecell-workbench.jar" (
  java -jar "singlecell-workbench.jar"
) else (
  where mvn >nul 2>nul
  if errorlevel 1 (
    echo mvn not found and no runnable jar exists. Run compile.bat first.
    exit /b 127
  )
  mvn exec:java
)
