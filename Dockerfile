FROM ubuntu:22.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential g++ git ca-certificates \
    libbz2-dev libdivsufsort-dev libjsoncpp-dev libssl-dev \
    libmpfr-dev libgmp-dev zlib1g-dev \
    python3 python3-pip python3-numpy python3-scipy python3-mpmath python3-matplotlib \
    && rm -rf /var/lib/apt/lists/*

RUN git clone --branch v1.1.8 --depth 1 \
    https://github.com/usnistgov/SP800-90B_EntropyAssessment.git /SP800-90B_EntropyAssessment \
    && cd /SP800-90B_EntropyAssessment/cpp \
    && make -j"$(nproc)"

WORKDIR /work
