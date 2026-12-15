ARG UBUNTU_VER=26.04

############################
# Build stage: htslib, bcftools, plink, gcloud and python venv
############################
FROM ubuntu:${UBUNTU_VER} AS builder

ARG HTSLIB_VER=1.25
ARG BCFTOOLS_VER=1.25

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential autoconf ca-certificates curl unzip bzip2 \
        zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev libdeflate-dev \
        python3 python3-venv python3-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build

# htslib (with GCS support) + bgzip/tabix, then bcftools against it
RUN curl -fsSL https://github.com/samtools/htslib/releases/download/${HTSLIB_VER}/htslib-${HTSLIB_VER}.tar.bz2 | tar -xj && \
    cd htslib-${HTSLIB_VER} && \
    ./configure --prefix=/usr/local --enable-libcurl --enable-gcs && \
    make -j"$(nproc)" && make install
RUN curl -fsSL https://github.com/samtools/bcftools/releases/download/${BCFTOOLS_VER}/bcftools-${BCFTOOLS_VER}.tar.bz2 | tar -xj && \
    cd bcftools-${BCFTOOLS_VER} && \
    ./configure --prefix=/usr/local --with-htslib=/usr/local && \
    make -j"$(nproc)" && make install
RUN strip /usr/local/bin/bgzip /usr/local/bin/tabix /usr/local/bin/htsfile /usr/local/bin/bcftools /usr/local/lib/libhts.so.*

# plink 1.9
RUN curl -fsSLO https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_latest.zip && \
    unzip plink_linux_x86_64_latest.zip plink && install -m 755 plink /usr/local/bin/plink

# google cloud sdk; uses system python3 instead of bundled one to save space
RUN curl -fsSL https://dl.google.com/dl/cloudsdk/channels/rapid/downloads/google-cloud-cli-linux-x86_64.tar.gz | tar -xz -C /opt && \
    rm -rf /opt/google-cloud-sdk/platform/bundledpythonunix && \
    CLOUDSDK_PYTHON=/usr/bin/python3 /opt/google-cloud-sdk/install.sh --quiet \
        --usage-reporting=false --path-update=false --command-completion=false && \
    rm -rf /opt/google-cloud-sdk/.install/.backup && \
    find /opt/google-cloud-sdk -name '__pycache__' -type d -prune -exec rm -rf {} +

# python dependencies in a venv (Ubuntu blocks system-wide pip installs)
COPY requirements.txt /build/requirements.txt
RUN python3 -m venv /opt/venv && \
    /opt/venv/bin/pip install --no-cache-dir -r /build/requirements.txt && \
    find /opt/venv -name '__pycache__' -type d -prune -exec rm -rf {} +

############################
# Runtime stage
############################
FROM ubuntu:${UBUNTU_VER}

ENV LC_ALL=C.UTF-8
ENV LANG=C.UTF-8
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
        python3 ca-certificates zlib1g libbz2-1.0 liblzma5 libcurl4t64 libdeflate0 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /usr/local/bin/ /usr/local/bin/
COPY --from=builder /usr/local/lib/libhts.so* /usr/local/lib/
COPY --from=builder /usr/local/libexec/ /usr/local/libexec/
COPY --from=builder /opt/venv /opt/venv
COPY --from=builder /opt/google-cloud-sdk /opt/google-cloud-sdk
RUN ldconfig

ENV CLOUDSDK_PYTHON=/usr/bin/python3
ENV PATH=/opt/venv/bin:/opt/google-cloud-sdk/bin:$PATH

COPY Scripts /usr/local/bin
COPY Scripts/wdl_processing_scripts/process_serial.py /usr/local/bin/
RUN chmod +x /usr/local/bin/main.py /usr/local/bin/process_serial.py \
        /usr/local/bin/meta_filter_top.py /usr/local/bin/post_process_hits.py
