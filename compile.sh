#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

if ! command -v mvn >/dev/null 2>&1; then
  echo "mvn not found. Install Maven to compile SingleCell Workbench." >&2
  exit 127
fi

if [[ -z "${APP_VERSION:-}" && -n "${CI_COMMIT_TAG:-}" ]]; then
  APP_VERSION="${CI_COMMIT_TAG#v}"
fi
APP_VERSION="${APP_VERSION:-0.1.0}"

mvn test package

mkdir -p dist/linux dist/windows
cp target/singlecell-workbench.jar dist/linux/singlecell-workbench.jar
cp target/singlecell-workbench.jar dist/windows/singlecell-workbench.jar
cp run.sh dist/linux/run.sh
cp run.bat dist/windows/run.bat
cp -R scripts dist/linux/
cp -R scripts dist/windows/
cp -R config dist/linux/
cp -R config dist/windows/

if command -v jpackage >/dev/null 2>&1; then
  rm -rf dist/linux/SingleCellWorkbench
  if ! jpackage \
    --type app-image \
    --name SingleCellWorkbench \
    --input target \
    --main-jar singlecell-workbench.jar \
    --dest dist/linux \
    --app-version "$APP_VERSION"; then
    echo "jpackage failed. Linux app image skipped; runnable jar created." >&2
  fi
else
  echo "jpackage not found. Linux app image skipped; runnable jar created." >&2
fi
