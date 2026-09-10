#!/usr/bin/env bash

SAGE_TAG=v0.14.7
SAGE_COMMIT=99407db6e3754b31a9b88b7316a0aee67293c93f
SAGE_VERSION=0.14.6
SAGE_SOURCE=https://api.github.com/repos/lazear/sage/tarball/$SAGE_COMMIT
SAGE_TIME_VERSION=0.3.36

OPENMS_TAG=release/3.5.0
OPENMS_COMMIT=c49149d47d6fcc76d1271d87d3a7fad15d2219de
OPENMS_VERSION=3.6.0
OPENMS_SOURCE=https://api.github.com/repos/OpenMS/OpenMS/tarball/$OPENMS_COMMIT

OPENMS_RPMS=(
    qt6-qtbase-devel-6.11.2-2.fc44.x86_64
    qt6-qtbase-6.11.2-2.fc44.x86_64
    boost-devel-1.90.0-7.fc44.x86_64
    boost-iostreams-1.90.0-7.fc44.x86_64
    boost-date-time-1.90.0-7.fc44.x86_64
    boost-regex-1.90.0-7.fc44.x86_64
    boost-random-1.90.0-7.fc44.x86_64
    eigen3-devel-5.0.1-3.fc44.noarch
    xerces-c-devel-3.3.0-9.fc44.x86_64
    xerces-c-3.3.0-9.fc44.x86_64
    libsvm-devel-3.37-4.fc44.x86_64
    libsvm-3.37-4.fc44.x86_64
    glpk-devel-5.0-16.fc44.x86_64
    glpk-5.0-16.fc44.x86_64
    suitesparse-7.11.0-2.fc44.x86_64
    bzip2-devel-1.0.8-23.fc44.x86_64
    bzip2-libs-1.0.8-23.fc44.x86_64
    zlib-ng-compat-devel-2.3.3-3.fc44.x86_64
    zlib-ng-compat-2.3.3-3.fc44.x86_64
    zlib-ng-2.3.3-3.fc44.x86_64
)
