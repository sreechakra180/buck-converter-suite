# SPICE toolchain
FROM debian:trixie-slim
RUN apt-get update && apt-get install -y --no-install-recommends \
      ngspice libngspice0-dev xschem xvfb xauth python3 python3-numpy python3-scipy python3-matplotlib python3-pytest python3-pip \
 && rm -rf /var/lib/apt/lists/*
RUN pip3 install --break-system-packages --no-cache-dir PySpice==1.5
WORKDIR /work
