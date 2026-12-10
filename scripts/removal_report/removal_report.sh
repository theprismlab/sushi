#!/bin/bash

echo Starting removal_report...

if [ -z "$BUILD_DIR" ]
then
	echo BUILD_DIR not specified
    exit -1
fi
echo Build dir is: $BUILD_DIR

args=(
--out "$BUILD_DIR"
)

echo Rscript removal_report/removal_report.R "${args[@]}"
Rscript removal_report/removal_report.R "${args[@]}"
