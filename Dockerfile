# SPDX-License-Identifier: GPL-2.0-or-later
# strangecalc calculator: RPR-2007/2011 and VR-2014 kaon and pion production models.
# ROOT-free, fully static: the final image holds one 4 MB binary plus the model/data files.
#
#   docker build -t strangecalc .
#   docker run --rm strangecalc type=photo iso=1 model=rpr-2011 obs=totcs \
#       ang-diff=Omega elec-norm=0 energy-var=wlab,1.5,2.0,steps:3
#
# (fitting/Dockerfile.root builds the same code against ROOT for the fitting tools; it is ~4 GB.)

FROM ubuntu:24.04 AS build
RUN apt-get update \
 && apt-get install -y --no-install-recommends cmake ninja-build g++ libgsl-dev python3 ca-certificates \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY CMakeLists.txt ./
COPY strangecalc-wrapper strangecalc-wrapper
COPY website/strangecalc-site website/strangecalc-site
COPY reference reference
RUN cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/strangecalc \
        -DSTRANGECALC_WITH_ROOT=OFF -DSTRANGECALC_WITH_FITTING=OFF -DSTRANGECALC_STATIC=ON \
 && cmake --build build \
 && ctest --test-dir build -j4 --output-on-failure \
 && cmake --install build

FROM scratch
COPY --from=build /opt/strangecalc/bin/strangeCalculator /usr/local/bin/strangeCalculator
COPY --from=build /opt/strangecalc/share/strangecalc-wrapper /usr/local/share/strangecalc-wrapper
ENV STRANGECALC_DATA=/usr/local/share/strangecalc-wrapper
USER 10001:10001
ENTRYPOINT ["/usr/local/bin/strangeCalculator"]
