#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

if ! command -v java >/dev/null 2>&1; then
  echo "java not found. Install a JRE/JDK to run SingleCell Workbench." >&2
  exit 127
fi

if [[ -f target/singlecell-workbench.jar ]]; then
  java -jar target/singlecell-workbench.jar
elif [[ -f singlecell-workbench.jar ]]; then
  java -jar singlecell-workbench.jar
else
  if ! command -v mvn >/dev/null 2>&1; then
    echo "mvn not found and no runnable jar exists. Run ./compile.sh first." >&2
    exit 127
  fi
  mvn exec:java
fi
