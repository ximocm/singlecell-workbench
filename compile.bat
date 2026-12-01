@echo off
setlocal
cd /d "%~dp0"

where mvn >nul 2>nul
if errorlevel 1 (
  echo mvn not found. Install Maven to compile SingleCell Workbench.
  exit /b 127
)

call mvn test package
if errorlevel 1 exit /b %errorlevel%

if "%APP_VERSION%"=="" (
  if not "%CI_COMMIT_TAG%"=="" (
    set APP_VERSION=%CI_COMMIT_TAG%
    if "%CI_COMMIT_TAG:~0,1%"=="v" set APP_VERSION=%CI_COMMIT_TAG:~1%
  ) else (
    set APP_VERSION=0.1.0
  )
)

if not exist dist\windows mkdir dist\windows
copy /Y target\singlecell-workbench.jar dist\windows\singlecell-workbench.jar
copy /Y run.bat dist\windows\run.bat
xcopy /E /I /Y scripts dist\windows\scripts
xcopy /E /I /Y config dist\windows\config

where jpackage >nul 2>nul
if errorlevel 1 (
  echo jpackage not found. Windows exe skipped; runnable jar created.
  exit /b 0
)

del /Q "dist\windows\SingleCellWorkbench*.exe" >nul 2>nul

jpackage ^
  --type exe ^
  --name SingleCellWorkbench ^
  --input target ^
  --main-jar singlecell-workbench.jar ^
  --dest dist\windows ^
  --app-version %APP_VERSION% ^
  --win-upgrade-uuid 5f8f1ed2-2e73-4ed4-8e1d-6b945c7d3f63 ^
  --win-menu ^
  --win-shortcut
if errorlevel 1 (
  echo jpackage failed. Windows exe skipped; runnable jar created.
  exit /b 0
)
