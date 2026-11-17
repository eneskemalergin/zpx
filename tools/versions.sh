#!/usr/bin/env bash

SAGE_TAG=v0.15.0-beta.2
SAGE_COMMIT=df9219951cc9a54cf4cd55d76541af24b687bd3d
SAGE_VERSION=0.15.0-beta.2
SAGE_DIR=sage-0.15.0-beta.2
SAGE_SOURCE=https://github.com/lazear/sage/archive/$SAGE_COMMIT.tar.gz
SAGE_SHA256=f7382fbe048741aa948a02ea964a7663d2c0bfcb01ba3c31fb7be35edfc0aa64

OPENMS_TAG=v3.6.0
OPENMS_COMMIT=5d5cbff4053b281763a1a79bf69e81c27967cfdf
OPENMS_VERSION=3.6.0
OPENMS_DIR=openms-3.6.0
OPENMS_SOURCE=https://github.com/OpenMS/OpenMS/archive/$OPENMS_COMMIT.tar.gz
OPENMS_SHA256=5683031529b5b6c6f4160e8c601156109f96a2e0e2777f17fd8d5e7e5605e8c0

CRUX_VERSION=4.3.2
CRUX_URL=https://github.com/crux-toolkit/crux-toolkit/releases/download/crux-4.3.2/crux-4.3.2.Linux.x86_64.zip
CRUX_SHA256=d40735e7314ca6c1c0382e53869a1663e77d44191628d2c2909f1f814d9bbb15

SEQKIT_VERSION=2.14.0
SEQKIT_URL=https://github.com/shenwei356/seqkit/releases/download/v2.14.0/seqkit_linux_amd64.tar.gz
SEQKIT_SHA256=3d664ffb48438d1fbd3f3cfc060c71d00368a26435f1c876944aea7fcdff86b5

DECOYPYRAT_VERSION=1.0.1
DECOYPYRAT_COMMIT=3c184c35d2dbf0c8fa26d7ee82af546eb11e250c
DECOYPYRAT_URL=https://github.com/wtsi-proteomics/DecoyPYrat/archive/$DECOYPYRAT_COMMIT.tar.gz
DECOYPYRAT_SHA256=9407f54e695fb1c7405b3cf021a65f256b6483aa6db9e2bbfb610400dc13dc8a

CLEAVER_VERSION=1.50.0
CLEAVER_COMMIT=cdc76db
CLEAVER_URL=https://bioconductor.org/packages/3.23/bioc/src/contrib/cleaver_1.50.0.tar.gz
CLEAVER_SHA256=a34d8d004a2ecb20337a2ef44af7567fd69012862e5909f1c2690c22850bac9e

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
    libzip-devel-1.11.4-3.fc44.x86_64
    libzip-1.11.4-3.fc44.x86_64
    libarrow-devel-23.0.1-1.fc44.x86_64
    libarrow-23.0.1-1.fc44.x86_64
    libarrow-compute-devel-23.0.1-1.fc44.x86_64
    libarrow-compute-libs-23.0.1-1.fc44.x86_64
    parquet-libs-devel-23.0.1-1.fc44.x86_64
    parquet-libs-23.0.1-1.fc44.x86_64
    liborc2-2.2.2-2.fc44.x86_64
    thrift-0.20.0-9.fc44.x86_64
    lz4-devel-1.10.0-4.fc44.x86_64
    rapidjson-devel-1.1.0^20241222git24b5e7a-4.fc44.x86_64
    re2-devel-20251105-4.fc44.x86_64
    snappy-devel-1.2.2-4.fc44.x86_64
    utf8proc-devel-2.11.3-2.fc44.x86_64
    utf8proc-2.11.3-2.fc44.x86_64
    protobuf-3.19.6-20.fc44.x86_64
)
