# syntax=docker/dockerfile:1.2

# Copyright 2020 Bio-Rad Laboratories, Inc.

# Set up image version arg and cont dir arg
ARG IMAGE_VERSION
ARG CONT_DIR
# Base image stage suffix: "-dev" for branch builds, "" or "-test" on deploy tags
ARG STAGE="-dev"

FROM rust:1.74 as dead-build

# Build DEAD dependencies to cache them
WORKDIR /
RUN USER=root cargo new --bin debarcoder

# Install DEAD
WORKDIR /dead
RUN --mount=type=secret,id=GITHUB_TOKEN \
    git -c "http.extraHeader=Authorization: Basic $(printf 'x-access-token:%s' "$(cat /run/secrets/GITHUB_TOKEN)" | base64 -w0)" \
    clone https://github.com/digitalbiology/debarcoder.git \
    && cd ./debarcoder \
    && git checkout 71c1ea2 \
    && cargo build --release \
    && rm src/*.rs \
    && rm -rf .git

# Copyright 2020 Bio-Rad Laboratories, Inc.
FROM rust:1.88 as omnition-build
# Build DEAD dependencies to cache them
RUN apt-get update \
    && apt-get install -y gcc-multilib \
    && apt-get install -y g++ cmake libsasl2-dev build-essential \
    && apt-get install -y linux-libc-dev zlib1g zlib1g-dev

RUN --mount=type=secret,id=GITHUB_TOKEN \
    git -c "http.extraHeader=Authorization: Basic $(printf 'x-access-token:%s' "$(cat /run/secrets/GITHUB_TOKEN)" | base64 -w0)" \
    clone https://github.com/digitalbiology/omnition-rs.git \
    && cd ./omnition-rs \
    && git checkout v0.0.3 \
    && cargo build --release \
    && rm src/*.rs \
    && rm -rf .git

# Starting with image already containing mamba
FROM bioraddbg/omnition-base${STAGE}:${IMAGE_VERSION}

# Building image using bash shell
SHELL ["/bin/bash", "-c"]

# Name of mamba environment being created (must match env.yaml filename)
ARG MAMBA_ENV="omnition-dbg"

# Installing image dependencies
USER root
RUN apt-get --allow-releaseinfo-change update \
    && apt-get install -y openssh-client \
    && apt-get clean -y

# Building the mamba environment
COPY $CONT_DIR/$MAMBA_ENV.yaml /opt/biorad/env/
RUN micromamba create -f /opt/biorad/env/$MAMBA_ENV.yaml \
    && micromamba clean -afy

RUN rm /root/.bashrc
RUN echo "source /etc/container.bashrc" >> /etc/bash.bashrc \
    && echo "set +u" > /etc/container.bashrc \
    && echo 'eval "$(micromamba shell hook --shell=bash)"' >> /etc/container.bashrc \
    && echo "micromamba activate $MAMBA_ENV" >> /etc/container.bashrc

# Activating environment when using non-login, non-interactive shell
ENV BASH_ENV /etc/container.bashrc
ENV ENV /etc/container.bashrc

# Creating bin directory structure
RUN mkdir -p /opt/biorad/bin \
    && mkdir -p /opt/biorad/assets/dead \
    && mkdir -p /usr/local/src/dead/bin \
    && mkdir -p /usr/local/src/dead/debarcoder/configs \
    && mkdir -p /usr/local/src/omnition-rs/bin

# Copying binaries from previous stages of the build
COPY --from=dead-build /dead/debarcoder/target/release/dead /usr/local/src/dead/bin/
COPY --from=dead-build /dead/debarcoder/configs/* /usr/local/src/dead/debarcoder/configs/
COPY --from=omnition-build /omnition-rs/target/release/omnition /usr/local/src/omnition-rs/bin/

# Adding symbolic links to Bio-Rad bin
RUN ln -s /usr/local/src/dead/bin/dead /opt/biorad/bin/ \
    && ln -s /usr/local/src/omnition-rs/bin/omnition /opt/biorad/bin/ \
    && ln -s /usr/local/src/dead/debarcoder/configs/* /opt/biorad/assets/dead/

# Adding Bio-Rad bin to path
ENV PATH /opt/biorad/bin/:$PATH

# Setting default working directory
# WARNING: This is not preserved by Singularity
WORKDIR /opt/biorad/
